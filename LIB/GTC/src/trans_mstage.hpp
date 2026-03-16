#include "internal.h"
#include <vector>
#include <cassert>
#include <algorithm>

#define MSTAGE_DEBUG 0

/* ------------------------------------------------------------------ */
/*  mstage: create / set_peer_chain                                    */
/* ------------------------------------------------------------------ */

gtc_trans_mstage *gtc_trans_mstage_create() {
    auto *sm = new gtc_trans_mstage();
    sm->num_stages = 0;
    return sm;
}

void gtc_trans_mstage_set_peer_chain(gtc_trans *t, const int *chain, int chain_len) {
    gtc_trans_mstage *sm = t->sm;
    gtc_grid *g = t->grid;
    int world_rank = g->my_rank;
    DLOG(0, "HAHAHAHAH");

    if (chain_len < 2 || chain_len > GTC_MSTAGE_MAX_CHAIN_LEN) {
        fprintf(stdout, "rank %d: mstage set_peer_chain: chain_len=%d out of range [2, %d]\n",
                world_rank, chain_len, GTC_MSTAGE_MAX_CHAIN_LEN);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (chain[0] != world_rank) {
        fprintf(stdout, "rank %d: mstage set_peer_chain: chain[0]=%d != my_rank (only sender calls this)\n",
                world_rank, chain[0]);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int dst_rank = chain[chain_len - 1];
    int peer_idx = -1;
    for (int i = 0; i < g->num_peers; i++) {
        if (g->peers[i].peer_rank == dst_rank) {
            peer_idx = i;
            break;
        }
    }
    if (peer_idx < 0) {
        fprintf(stdout, "rank %d: mstage set_peer_chain: dst_rank=%d not found in peers\n",
                world_rank, dst_rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    gtc_mstage_chain c;
    c.len = chain_len;
    memcpy(c.ranks, chain, chain_len * sizeof(int));
    memset(&c.ranks[chain_len], 0, (GTC_MSTAGE_MAX_CHAIN_LEN - chain_len) * sizeof(int));
    c.payload_count = peer_payload_count(&g->peers[peer_idx]);
    c.peer_idx = peer_idx;
    sm->chains.push_back(c);
#if MSTAGE_DEBUG
    fprintf(stdout, "[MSTAGE] rank %d: set_peer_chain: chain[", world_rank);
    for (int k = 0; k < chain_len; k++) fprintf(stdout, "%s%d", k?",":"", chain[k]);
    fprintf(stdout, "] payload=%d peer_idx=%d\n", c.payload_count, c.peer_idx);
#endif
}

/* ------------------------------------------------------------------ */
/*  mstage: setup                                                      */
/* ------------------------------------------------------------------ */

void gtc_trans_mstage_setup(gtc_trans *t) {
    MPI_Comm comm = t->grid->comm;
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);
    gtc_trans_mstage *sm = t->sm;
    gtc_grid *g = t->grid;
    bool is_sender = (g->my_color == t->sender_color);

    /* ============================================================ */
    /* Phase 1: Sender distributes descriptors to hops & receiver   */
    /* ============================================================ */
    std::vector<int> n_descs_per_rank(world_size, 0);
    if (is_sender) {
        for (const auto &chain : sm->chains) {
            for (int pos = 1; pos < chain.len; pos++)
                n_descs_per_rank[chain.ranks[pos]]++;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, n_descs_per_rank.data(), world_size,
                  MPI_INT, MPI_SUM, comm);
    int my_n_descs = n_descs_per_rank[world_rank];

    std::vector<MPI_Request> setup_reqs;
    std::vector<int> setup_send_buf;
    if (is_sender) {
        int total_out = 0;
        for (const auto &chain : sm->chains)
            total_out += chain.len - 1;
        setup_send_buf.resize(total_out * GTC_MSTAGE_DESC_SIZE);
        setup_reqs.resize(total_out);
        int di = 0;
        for (const auto &chain : sm->chains) {
            for (int pos = 1; pos < chain.len; pos++) {
                int *d = &setup_send_buf[di * GTC_MSTAGE_DESC_SIZE];
                d[0] = chain.payload_count;
                d[1] = chain.len;
                d[2] = pos;
                memcpy(&d[3], chain.ranks, GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
                MPI_Isend(d, GTC_MSTAGE_DESC_SIZE, MPI_INT,
                          chain.ranks[pos], 8301, comm, &setup_reqs[di]);
                di++;
            }
        }
    }

    sm->intermediate_descs.resize(my_n_descs * GTC_MSTAGE_DESC_SIZE);
    for (int i = 0; i < my_n_descs; i++) {
        MPI_Recv(&sm->intermediate_descs[i * GTC_MSTAGE_DESC_SIZE],
                 GTC_MSTAGE_DESC_SIZE, MPI_INT,
                 MPI_ANY_SOURCE, 8301, comm, MPI_STATUS_IGNORE);
    }
    if (!setup_reqs.empty())
        MPI_Waitall((int)setup_reqs.size(), setup_reqs.data(), MPI_STATUSES_IGNORE);

#if MSTAGE_DEBUG
    fprintf(stdout, "[MSTAGE] rank %d: Phase1 done. is_sender=%d n_chains=%d my_n_descs=%d\n",
            world_rank, (int)is_sender, (int)sm->chains.size(), my_n_descs);
    for (int i = 0; i < my_n_descs; i++) {
        int *descs = sm->intermediate_descs.data();
        int *ranks = MSDESC_RANKS(descs, i);
        int clen   = MSDESC_CHAINLEN(descs, i);
        fprintf(stdout, "[MSTAGE] rank %d:   desc[%d]: payload=%d chain_len=%d my_pos=%d ranks=[",
                world_rank, i, MSDESC_PAYLOAD(descs, i), clen, MSDESC_POSITION(descs, i));
        for (int k = 0; k < clen; k++) fprintf(stdout, "%s%d", k?",":"", ranks[k]);
        fprintf(stdout, "]\n");
    }
#endif

    /* ============================================================ */
    /* Phase 2: Sync global num_stages                              */
    /* ============================================================ */
    int local_max = 0;
    if (is_sender) {
        for (const auto &chain : sm->chains) {
            int ns = chain.len - 1;
            if (ns > local_max) local_max = ns;
        }
    }
    for (int i = 0; i < my_n_descs; i++) {
        int *descs    = sm->intermediate_descs.data();
        int clen      = MSDESC_CHAINLEN(descs, i);
        int ns = clen - 1;
        if (ns > local_max) local_max = ns;
    }
    MPI_Allreduce(MPI_IN_PLACE, &local_max, 1, MPI_INT, MPI_MAX, comm);
    sm->num_stages = local_max;

#if MSTAGE_DEBUG
    fprintf(stdout, "[MSTAGE] rank %d: Phase2 done. num_stages=%d\n", world_rank, sm->num_stages);
#endif

    if (sm->num_stages > GTC_MSTAGE_MAX_STAGES) {
        fprintf(stdout, "gtc_trans_mstage_setup: num_stages=%d exceeds max %d\n",
                sm->num_stages, GTC_MSTAGE_MAX_STAGES);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    /* ============================================================ */
    /* Phase 3: Build per-stage action tables                       */
    /* ============================================================ */
    sm->stages.resize(sm->num_stages);
    for (auto &st : sm->stages) {
        st.total_send_size = 0;
        st.total_recv_size = 0;
    }

    /* Sender: stage 0 sends (pack from data) */
    if (is_sender) {
        for (int ci = 0; ci < (int)sm->chains.size(); ci++) {
            const auto &chain = sm->chains[ci];
            gtc_mstage_action act = {};
            act.peer_rank     = chain.ranks[1];
            act.payload_count = chain.payload_count;
            act.chain_idx     = ci;
            act.is_pack       = 1;
            act.is_unpack     = 0;
            act.peer_grid_idx = chain.peer_idx;
            act.fwd_buf_idx   = -1;
            act.src_rank      = chain.ranks[0];
            act.dst_rank      = chain.ranks[chain.len - 1];
            sm->stages[0].sends.push_back(act);
        }
    }

    /* Intermediate / receiver actions derived from full-chain descriptors */
    int next_fwd_idx = 0;
    for (int i = 0; i < my_n_descs; i++) {
        int *descs    = sm->intermediate_descs.data();
        int payload   = MSDESC_PAYLOAD(descs, i);
        int clen      = MSDESC_CHAINLEN(descs, i);
        int pos       = MSDESC_POSITION(descs, i);
        int *ranks    = MSDESC_RANKS(descs, i);

        int prev_rank  = ranks[pos - 1];
        int next_rank  = (pos < clen - 1) ? ranks[pos + 1] : -1;
        int recv_stage = pos - 1;
        int src_rank   = ranks[0];
        int dst_rank   = ranks[clen - 1];

        bool is_intermediate = (next_rank >= 0);
        int fwd_idx = is_intermediate ? next_fwd_idx : -1;

        /* Recv action */
        {
            gtc_mstage_action act = {};
            act.peer_rank     = prev_rank;
            act.payload_count = payload;
            act.chain_idx     = i;
            act.is_pack       = 0;
            act.fwd_buf_idx   = fwd_idx;
            act.src_rank      = src_rank;
            act.dst_rank      = dst_rank;

            if (is_intermediate) {
                act.is_unpack     = 0;
                act.peer_grid_idx = -1;
            } else {
                act.is_unpack     = 1;
                act.peer_grid_idx = -1;
                for (int j = 0; j < g->num_peers; j++) {
                    if (g->peers[j].peer_rank == src_rank) {
                        act.peer_grid_idx = j;
                        break;
                    }
                }
                if (act.peer_grid_idx < 0) {
                    fprintf(stdout, "rank %d: mstage receiver cannot find peer for src_rank %d\n",
                            world_rank, src_rank);
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
            }
            sm->stages[recv_stage].recvs.push_back(act);
        }

        /* Send action (intermediate only, at recv_stage + 1) */
        if (is_intermediate) {
            gtc_mstage_action act = {};
            act.peer_rank     = next_rank;
            act.payload_count = payload;
            act.chain_idx     = i;
            act.is_pack       = 0;
            act.is_unpack     = 0;
            act.peer_grid_idx = -1;
            act.fwd_buf_idx   = fwd_idx;
            act.src_rank      = src_rank;
            act.dst_rank      = dst_rank;
            sm->stages[recv_stage + 1].sends.push_back(act);

            sm->fwd_sizes.push_back(payload);
            next_fwd_idx++;
        }
    }

    /* Sort actions by (peer_rank, src_rank, dst_rank) so that both sides of
       a communication pair process messages in the same deterministic order.
       (peer_rank, src_rank) alone is insufficient when a sender has multiple
       chains routed through the same forwarder to different destinations. */
    auto action_cmp = [](const gtc_mstage_action &a, const gtc_mstage_action &b) {
        if (a.peer_rank != b.peer_rank) return a.peer_rank < b.peer_rank;
        if (a.src_rank != b.src_rank) return a.src_rank < b.src_rank;
        return a.dst_rank < b.dst_rank;
    };
    for (int s = 0; s < sm->num_stages; s++) {
        std::sort(sm->stages[s].sends.begin(), sm->stages[s].sends.end(), action_cmp);
        std::sort(sm->stages[s].recvs.begin(), sm->stages[s].recvs.end(), action_cmp);
    }

    /* Compute buffer offsets */
    for (int s = 0; s < sm->num_stages; s++) {
        auto &st = sm->stages[s];
        st.send_buf_offsets.resize(st.sends.size());
        st.total_send_size = 0;
        for (int i = 0; i < (int)st.sends.size(); i++) {
            st.send_buf_offsets[i] = st.total_send_size;
            st.total_send_size += st.sends[i].payload_count;
        }
        st.recv_buf_offsets.resize(st.recvs.size());
        st.total_recv_size = 0;
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            st.recv_buf_offsets[i] = st.total_recv_size;
            st.total_recv_size += st.recvs[i].payload_count;
        }
    }

#if MSTAGE_DEBUG
    for (int s = 0; s < sm->num_stages; s++) {
        auto &st = sm->stages[s];
        fprintf(stdout, "[MSTAGE] rank %d: Stage %d: %d sends (total_size=%d), %d recvs (total_size=%d)\n",
                world_rank, s, (int)st.sends.size(), st.total_send_size,
                (int)st.recvs.size(), st.total_recv_size);
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto &a = st.sends[i];
            fprintf(stdout, "[MSTAGE] rank %d:   send[%d]: to=%d payload=%d is_pack=%d fwd_buf_idx=%d peer_grid_idx=%d offset=%d src_rank=%d dst_rank=%d\n",
                    world_rank, i, a.peer_rank, a.payload_count, a.is_pack, a.fwd_buf_idx, a.peer_grid_idx, st.send_buf_offsets[i], a.src_rank, a.dst_rank);
        }
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto &a = st.recvs[i];
            fprintf(stdout, "[MSTAGE] rank %d:   recv[%d]: from=%d payload=%d is_unpack=%d fwd_buf_idx=%d peer_grid_idx=%d offset=%d src_rank=%d dst_rank=%d\n",
                    world_rank, i, a.peer_rank, a.payload_count, a.is_unpack, a.fwd_buf_idx, a.peer_grid_idx, st.recv_buf_offsets[i], a.src_rank, a.dst_rank);
        }
    }
    fprintf(stdout, "[MSTAGE] rank %d: fwd_bufs count=%d\n", world_rank, (int)sm->fwd_sizes.size());
    for (int i = 0; i < (int)sm->fwd_sizes.size(); i++)
        fprintf(stdout, "[MSTAGE] rank %d:   fwd_buf[%d]: size=%d\n", world_rank, i, sm->fwd_sizes[i]);
#endif

    /* ============================================================ */
    /* Phase 4: Pre-allocate buffers (sized for double = max type)  */
    /* ============================================================ */
    sm->send_bufs.resize(sm->num_stages, nullptr);
    sm->recv_bufs.resize(sm->num_stages, nullptr);
    for (int s = 0; s < sm->num_stages; s++) {
        if (sm->stages[s].total_send_size > 0)
            sm->send_bufs[s] = malloc(sm->stages[s].total_send_size * sizeof(double));
        if (sm->stages[s].total_recv_size > 0)
            sm->recv_bufs[s] = malloc(sm->stages[s].total_recv_size * sizeof(double));
    }
    sm->fwd_bufs.resize(sm->fwd_sizes.size(), nullptr);
    for (int i = 0; i < (int)sm->fwd_sizes.size(); i++)
        sm->fwd_bufs[i] = malloc(sm->fwd_sizes[i] * sizeof(double));

    int max_reqs = 0;
    for (int s = 0; s < sm->num_stages; s++) {
        int n = (int)sm->stages[s].sends.size() + (int)sm->stages[s].recvs.size();
        if (n > max_reqs) max_reqs = n;
    }
    sm->reqs_buf.resize(max_reqs);

    /* ============================================================ */
    /* Phase 5: Verify all peers have chains (sender only)          */
    /* ============================================================ */
    if (is_sender) {
        for (int i = 0; i < g->num_peers; i++) {
            bool found = false;
            for (const auto &chain : sm->chains) {
                if (chain.peer_idx == i) { found = true; break; }
            }
            if (!found) {
                fprintf(stdout, "rank %d: mstage peer %d (rank %d) has no chain assigned\n",
                        world_rank, i, g->peers[i].peer_rank);
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
    }
}

/* ------------------------------------------------------------------ */
/*  mstage: destroy                                                    */
/* ------------------------------------------------------------------ */

void gtc_trans_mstage_destroy(gtc_trans_mstage *sm) {
    if (!sm) return;
    for (auto p : sm->send_bufs) free(p);
    for (auto p : sm->recv_bufs) free(p);
    for (auto p : sm->fwd_bufs)  free(p);
    delete sm;
}

/* ------------------------------------------------------------------ */
/*  mstage: run                                                        */
/* ------------------------------------------------------------------ */

template <typename T>
void gtc_trans_mstage_run(gtc_trans *t, MPI_Comm comm, T *data,
                          const int strides[4]) {
    gtc_grid *g = t->grid;
    gtc_trans_mstage *sm = t->sm;
    static int run_call_count = 0;
    int run_id = run_call_count++;
    int world_rank = g->my_rank;

    for (int s = 0; s < sm->num_stages; s++) {
        auto &st = sm->stages[s];
        T *sbuf = (T *)sm->send_bufs[s];
        T *rbuf = (T *)sm->recv_bufs[s];
        int nreqs = 0;

        /* Prepare send buffer */
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto &a = st.sends[i];
            if (a.is_pack) {
                pack_overlap<T>(data,
                    g->xst, g->yst, g->zst, g->wst,
                    strides,
                    &g->peers[a.peer_grid_idx],
                    &sbuf[st.send_buf_offsets[i]]);
#if MSTAGE_DEBUG
                if (run_id == 0) {
                    T first_val = sbuf[st.send_buf_offsets[i]];
                    fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d send[%d] PACK to=%d count=%d first_val=%.4f\n",
                            world_rank, s, i, a.peer_rank, a.payload_count, (double)first_val);
                }
#endif
            } else {
                memcpy(&sbuf[st.send_buf_offsets[i]],
                       (T *)sm->fwd_bufs[a.fwd_buf_idx],
                       a.payload_count * sizeof(T));
#if MSTAGE_DEBUG
                if (run_id == 0) {
                    T first_val = sbuf[st.send_buf_offsets[i]];
                    fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d send[%d] FWD to=%d count=%d fwd_buf=%d first_val=%.4f\n",
                            world_rank, s, i, a.peer_rank, a.payload_count, a.fwd_buf_idx, (double)first_val);
                }
#endif
            }
        }

        /* Post Irecv */
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto &a = st.recvs[i];
            MPI_Irecv(&rbuf[st.recv_buf_offsets[i]],
                      a.payload_count * (int)sizeof(T), MPI_BYTE,
                      a.peer_rank, 8310 + s, comm,
                      &sm->reqs_buf[nreqs++]);
#if MSTAGE_DEBUG
            if (run_id == 0) {
                fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d recv[%d] Irecv from=%d count=%d tag=%d src_rank=%d\n",
                        world_rank, s, i, a.peer_rank, a.payload_count, 8310 + s, a.src_rank);
            }
#endif
        }

        /* Post Isend */
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto &a = st.sends[i];
            MPI_Isend(&sbuf[st.send_buf_offsets[i]],
                      a.payload_count * (int)sizeof(T), MPI_BYTE,
                      a.peer_rank, 8310 + s, comm,
                      &sm->reqs_buf[nreqs++]);
#if MSTAGE_DEBUG
            if (run_id == 0) {
                fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d send[%d] Isend to=%d count=%d bytes=%d tag=%d src_rank=%d\n",
                        world_rank, s, i, a.peer_rank, a.payload_count,
                        a.payload_count * (int)sizeof(T), 8310 + s, a.src_rank);
            }
#endif
        }

        /* Waitall */
        if (nreqs > 0)
            MPI_Waitall(nreqs, sm->reqs_buf.data(), MPI_STATUSES_IGNORE);

#if MSTAGE_DEBUG
        if (run_id == 0) {
            fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d Waitall done (nreqs=%d)\n",
                    world_rank, s, nreqs);
        }
#endif

        /* Process received data */
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto &a = st.recvs[i];
            if (a.is_unpack) {
#if MSTAGE_DEBUG
                if (run_id == 0) {
                    T first_val = rbuf[st.recv_buf_offsets[i]];
                    fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d recv[%d] UNPACK from=%d count=%d peer_grid_idx=%d first_val=%.4f\n",
                            world_rank, s, i, a.peer_rank, a.payload_count, a.peer_grid_idx, (double)first_val);
                }
#endif
                unpack_overlap<T>(&rbuf[st.recv_buf_offsets[i]], data,
                    g->xst, g->yst, g->zst, g->wst,
                    strides,
                    &g->peers[a.peer_grid_idx]);
            } else {
                memcpy((T *)sm->fwd_bufs[a.fwd_buf_idx],
                       &rbuf[st.recv_buf_offsets[i]],
                       a.payload_count * sizeof(T));
#if MSTAGE_DEBUG
                if (run_id == 0) {
                    T first_val = rbuf[st.recv_buf_offsets[i]];
                    fprintf(stdout, "[MSTAGE RUN] rank %d: stage %d recv[%d] STORE->fwd_buf[%d] from=%d count=%d first_val=%.4f\n",
                            world_rank, s, i, a.fwd_buf_idx, a.peer_rank, a.payload_count, (double)first_val);
                }
#endif
            }
        }
    }
}
