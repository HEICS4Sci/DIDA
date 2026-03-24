#include "internal.h"
#include <vector>
#include <cassert>
#include <algorithm>
#include <cmath>

#define MSTAGE_DEBUG 0

#ifndef GTC_INIT_TIMING
#define GTC_INIT_TIMING 1
#endif

/* ------------------------------------------------------------------ */
/*  mstage: create / set_peer_chain                                    */
/* ------------------------------------------------------------------ */

gtc_trans_mstage *gtc_trans_mstage_create() {
    auto *sm = new gtc_trans_mstage();
    sm->style = -1;
    sm->num_stages = 0;
    return sm;
}

void calc_mstage_chains_naive(gtc_trans_mstage *sm, gtc_grid *g) {
    for (int i = 0; i < g->num_peers; i++) {
        gtc_mstage_chain c;
        c.peer_idx = i;
        c.payload_count = peer_payload_count(&g->peers[i]);
        c.len = 2;
        c.ranks[0] = g->my_rank;
        c.ranks[1] = g->peers[i].peer_rank;
        memset(&c.ranks[2], 0, (GTC_MSTAGE_MAX_CHAIN_LEN - 2) * sizeof(int));
        sm->chains.push_back(c);
    }
}

void calc_mstage_chains_2stage_xiting(gtc_trans_mstage *sm, gtc_grid *g,
                                              int sender_color, int recv_color) {
    int world_size = g->world_size;
    int *all_colors = g->all_colors;

    int sender_size = 0, recv_size = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) sender_size++;
        if (all_colors[i] == recv_color)   recv_size++;
    }

    std::vector<int> sender_ranks(sender_size), recv_ranks(recv_size);
    int si = 0, ri = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) sender_ranks[si++] = i;
        if (all_colors[i] == recv_color)   recv_ranks[ri++]   = i;
    }

    auto calc_fwd = [&](int sender_local_idx_1, int recv_idx_1) -> int {
        int group_size = recv_size;
        int grp = (sender_local_idx_1 - 1) / group_size;
        int fwd  = grp * group_size + recv_idx_1;
        if (fwd > sender_size)
            fwd = ((fwd - 1) % sender_size) + 1;
        return sender_ranks[fwd - 1];
    };

    int my_idx_1 = -1;
    for (int i = 0; i < sender_size; i++)
        if (sender_ranks[i] == g->my_rank) { my_idx_1 = i + 1; break; }

    for (int i = 0; i < g->num_peers; i++) {
        int recv_idx_1 = -1;
        for (int j = 0; j < recv_size; j++)
            if (recv_ranks[j] == g->peers[i].peer_rank) { recv_idx_1 = j + 1; break; }
        int fwd_rank = calc_fwd(my_idx_1, recv_idx_1);

        gtc_mstage_chain c;
        c.peer_idx = i;
        c.payload_count = peer_payload_count(&g->peers[i]);
        c.len = 3;
        c.ranks[0] = g->my_rank;
        c.ranks[1] = fwd_rank;
        c.ranks[2] = g->peers[i].peer_rank;
        memset(&c.ranks[3], 0, (GTC_MSTAGE_MAX_CHAIN_LEN - 3) * sizeof(int));
        sm->chains.push_back(c);
    }
}

void calc_mstage_chains_2stage_grouping(gtc_trans_mstage *sm, gtc_grid *g,
                                                int sender_color, int recv_color) {
#if GTC_INIT_TIMING
    double t_chain_start = MPI_Wtime();
#endif
    int world_size = g->world_size;
    int *all_colors = g->all_colors;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs = (int)ceil(sqrt((double)S));
    int Gr = (int)ceil(sqrt((double)R));
    int sgrp_size = (S + Gs - 1) / Gs;
    int rgrp_size = (R + Gr - 1) / Gr;
    int total_fwd_slots = Gs * Gr;

    std::vector<int> fwd_ranks(total_fwd_slots);
    for (int k = 0; k < total_fwd_slots; k++)
        fwd_ranks[k] = (int)((long long)k * world_size / total_fwd_slots);

    int my_sidx = -1;
    for (int i = 0; i < S; i++)
        if (senders[i] == g->my_rank) { my_sidx = i; break; }
    int my_sg = my_sidx / sgrp_size;

    for (int i = 0; i < g->num_peers; i++) {
        int ridx = -1;
        for (int j = 0; j < R; j++)
            if (recvers[j] == g->peers[i].peer_rank) { ridx = j; break; }
        int rg = ridx / rgrp_size;
        int slot = my_sg * Gr + rg;
        assert(slot >= 0 && slot < total_fwd_slots);
        int fwd_rank = fwd_ranks[slot];

        gtc_mstage_chain c;
        c.peer_idx = i;
        c.payload_count = peer_payload_count(&g->peers[i]);
        c.len = 3;
        c.ranks[0] = g->my_rank;
        c.ranks[1] = fwd_rank;
        c.ranks[2] = g->peers[i].peer_rank;
        memset(&c.ranks[3], 0, (GTC_MSTAGE_MAX_CHAIN_LEN - 3) * sizeof(int));
        sm->chains.push_back(c);
    }
#if GTC_INIT_TIMING
    double t_chain_end = MPI_Wtime();
    if (g->my_rank == 0)
        fprintf(stdout, "[GTC INIT] calc_chains_grouping: %.3fs n_chains=%d S=%d R=%d Gs=%d Gr=%d\n",
                t_chain_end - t_chain_start, (int)sm->chains.size(), S, R, Gs, Gr);
#endif
}

void gtc_trans_mstage_set_style(gtc_trans *t, int style) {
    t->sm->style = style;
    gtc_grid *g = t->grid;
    bool is_sender = (g->my_color == t->sender_color);
    if (!is_sender) return;

    if (style == 97 || style == 98 || style == 99) {
        calc_mstage_chains_2stage_grouping(t->sm, g, t->sender_color, t->recv_color);
    } else {
        fprintf(stderr, "gtc_trans_mstage_set_style: unknown style %d\n", style);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void gtc_trans_mstage_set_peer_chain(gtc_trans *t, const int *chain, int chain_len) {
    gtc_trans_mstage *sm = t->sm;
    gtc_grid *g = t->grid;
    int world_rank = g->my_rank;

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
#if GTC_INIT_TIMING
    double t_setup_start = MPI_Wtime();
#endif
    MPI_Comm comm = t->grid->comm;
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);
    gtc_trans_mstage *sm = t->sm;
    gtc_grid *g = t->grid;
    bool is_sender = (g->my_color == t->sender_color);

    /* ============================================================ */
    /* Phase 0: Sync global num_stages (before relay)               */
    /* ============================================================ */
#if GTC_INIT_TIMING
    double t_p0_start = MPI_Wtime();
#endif
    {
        int local_max = 0;
        if (is_sender) {
            for (const auto &chain : sm->chains)
                if (chain.len - 1 > local_max) local_max = chain.len - 1;
        }
        MPI_Allreduce(MPI_IN_PLACE, &local_max, 1, MPI_INT, MPI_MAX, comm); // FIXME in future: Allreduce is really slow in large scale parallel
        sm->num_stages = local_max;
    }
#if GTC_INIT_TIMING
    double t_p0_end = MPI_Wtime();
    if (world_rank == 0)
        fprintf(stdout, "[GTC INIT] mstage_setup: Phase0(allreduce)=%.3fs num_stages=%d\n",
                t_p0_end - t_p0_start, sm->num_stages);
#endif

#if MSTAGE_DEBUG
    fprintf(stderr, "[MSTAGE] rank %d: Phase0 done. num_stages=%d\n", world_rank, sm->num_stages);
#endif

    if (sm->num_stages > GTC_MSTAGE_MAX_STAGES) {
        fprintf(stderr, "gtc_trans_mstage_setup: num_stages=%d exceeds max %d\n",
                sm->num_stages, GTC_MSTAGE_MAX_STAGES);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    /* ============================================================ */
    /* Phase 1: Hop-by-hop descriptor relay                         */
    /*   Like 2-stage: each hop does Allreduce + Isend/Recv.        */
    /*   Sender only sends to ranks[1]; fwd1 forwards to ranks[2];  */
    /*   etc. Each rank accumulates descs in intermediate_descs.     */
    /* ============================================================ */
    int my_n_descs = 0;

    /* Descs queued for forwarding at the next hop.
       At hop 0 the sender populates this from sm->chains.
       At hop h>=1 this is filled from the previous hop's received descs. */
    std::vector<int> fwd_queue;

#if GTC_INIT_TIMING
    double t_p1_start = MPI_Wtime();
#endif
    for (int h = 0; h < sm->num_stages; h++) {
#if GTC_INIT_TIMING
        double t_hop_start = MPI_Wtime();
#endif

        /* --- Build fwd_queue for this hop --- */
        if (h == 0) {
            /* Sender creates descs with pos=1, targeting ranks[1] */
            if (is_sender) {
                fwd_queue.resize(sm->chains.size() * GTC_MSTAGE_DESC_SIZE);
                for (int ci = 0; ci < (int)sm->chains.size(); ci++) {
                    const auto &chain = sm->chains[ci];
                    int *d = &fwd_queue[ci * GTC_MSTAGE_DESC_SIZE];
                    d[0] = chain.payload_count;
                    d[1] = chain.len;
                    d[2] = 1;
                    memcpy(&d[3], chain.ranks, GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
                }
            }
        }
        /* For h>=1, fwd_queue was already populated at end of previous hop */

        int n_to_send = (int)fwd_queue.size() / GTC_MSTAGE_DESC_SIZE;

        /* --- Allreduce: how many descs each rank will receive at this hop --- */
        std::vector<int> hop_counts(world_size, 0);
        for (int i = 0; i < n_to_send; i++) {
            int *d = &fwd_queue[i * GTC_MSTAGE_DESC_SIZE];
            int pos       = d[2];        /* receiver's position */
            int *ranks    = &d[3];
            hop_counts[ranks[pos]]++;
        }
        MPI_Allreduce(MPI_IN_PLACE, hop_counts.data(), world_size,
                      MPI_INT, MPI_SUM, comm);
        int n_to_recv = hop_counts[world_rank];

        /* --- Isend descriptors to next hop --- */
        std::vector<MPI_Request> hop_reqs(n_to_send);
        for (int i = 0; i < n_to_send; i++) {
            int *d = &fwd_queue[i * GTC_MSTAGE_DESC_SIZE];
            int pos    = d[2];
            int *ranks = &d[3];
            MPI_Isend(d, GTC_MSTAGE_DESC_SIZE, MPI_INT,
                      ranks[pos], 8301 + h, comm, &hop_reqs[i]);
        }

        /* --- Recv descriptors at this hop --- */
        int old_n = my_n_descs;
        my_n_descs += n_to_recv;
        sm->intermediate_descs.resize(my_n_descs * GTC_MSTAGE_DESC_SIZE);
        for (int i = 0; i < n_to_recv; i++) {
            MPI_Recv(&sm->intermediate_descs[(old_n + i) * GTC_MSTAGE_DESC_SIZE],
                     GTC_MSTAGE_DESC_SIZE, MPI_INT,
                     MPI_ANY_SOURCE, 8301 + h, comm, MPI_STATUS_IGNORE);
        }

        if (n_to_send > 0)
            MPI_Waitall(n_to_send, hop_reqs.data(), MPI_STATUSES_IGNORE);

        /* --- Prepare fwd_queue for next hop: descs that need further relay --- */
        fwd_queue.clear();
        for (int i = 0; i < n_to_recv; i++) {
            int *d = &sm->intermediate_descs[(old_n + i) * GTC_MSTAGE_DESC_SIZE];
            int pos   = d[2];
            int clen  = d[1];
            if (pos < clen - 1) {
                /* This rank is intermediate; relay to next hop with pos+1 */
                int buf[GTC_MSTAGE_DESC_SIZE];
                memcpy(buf, d, GTC_MSTAGE_DESC_SIZE * sizeof(int));
                buf[2] = pos + 1;
                fwd_queue.insert(fwd_queue.end(), buf, buf + GTC_MSTAGE_DESC_SIZE);
            }
        }
#if GTC_INIT_TIMING
        double t_hop_end = MPI_Wtime();
        if (world_rank == 0)
            fprintf(stdout, "[GTC INIT] mstage_setup: Phase1 hop %d/%d = %.3fs (n_send=%d n_recv=%d)\n",
                    h, sm->num_stages, t_hop_end - t_hop_start, n_to_send, n_to_recv);
#endif
    }
#if GTC_INIT_TIMING
    double t_p1_end = MPI_Wtime();
    if (world_rank == 0)
        fprintf(stdout, "[GTC INIT] mstage_setup: Phase1(relay) total=%.3fs\n", t_p1_end - t_p1_start);
#endif

#if MSTAGE_DEBUG
    fprintf(stderr, "[MSTAGE] rank %d: Phase1 done. is_sender=%d n_chains=%d my_n_descs=%d\n",
            world_rank, (int)is_sender, (int)sm->chains.size(), my_n_descs);
    for (int i = 0; i < my_n_descs; i++) {
        int *descs = sm->intermediate_descs.data();
        int *ranks = MSDESC_RANKS(descs, i);
        int clen   = MSDESC_CHAINLEN(descs, i);
        fprintf(stderr, "[MSTAGE] rank %d:   desc[%d]: payload=%d chain_len=%d my_pos=%d ranks=[",
                world_rank, i, MSDESC_PAYLOAD(descs, i), clen, MSDESC_POSITION(descs, i));
        for (int k = 0; k < clen; k++) fprintf(stderr, "%s%d", k?",":"", ranks[k]);
        fprintf(stderr, "]\n");
    }
#endif

    /* ============================================================ */
    /* Phase 3: Build per-stage action tables                       */
    /* ============================================================ */
#if GTC_INIT_TIMING
    double t_p3_start = MPI_Wtime();
#endif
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
#if GTC_INIT_TIMING
    double t_p3_end = MPI_Wtime();
#endif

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
#if GTC_INIT_TIMING
    double t_p4_start = MPI_Wtime();
#endif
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
#if GTC_INIT_TIMING
    double t_p4_end = MPI_Wtime();
#endif

    /* ============================================================ */
    /* Phase 5: Verify all peers have chains (sender only)          */
    /* ============================================================ */
#if GTC_INIT_TIMING
    double t_p5_start = MPI_Wtime();
#endif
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
#if GTC_INIT_TIMING
    double t_p5_end = MPI_Wtime();
    if (world_rank == 0) {
        fprintf(stdout, "[GTC INIT] mstage_setup: P0(sync)=%.3fs P1(relay)=%.3fs P3(actions)=%.3fs P4(alloc)=%.3fs P5(verify)=%.3fs total=%.3fs\n",
                t_p0_end - t_p0_start, t_p1_end - t_p1_start, t_p3_end - t_p3_start,
                t_p4_end - t_p4_start, t_p5_end - t_p5_start, t_p5_end - t_setup_start);
        fflush(stdout);
    }
#endif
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
    int run_id __attribute__((unused)) = run_call_count++;
    int world_rank __attribute__((unused)) = g->my_rank;

    double t_pack_total = 0, t_mpi_total = 0, t_unpack_total = 0;

    for (int s = 0; s < sm->num_stages; s++) {
        auto &st = sm->stages[s];
        T *sbuf = (T *)sm->send_bufs[s];
        T *rbuf = (T *)sm->recv_bufs[s];
        int nreqs = 0;

        double t0 = MPI_Wtime();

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

        double t1 = MPI_Wtime();
        t_pack_total += (t1 - t0);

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

        double t2 = MPI_Wtime();
        t_mpi_total += (t2 - t1);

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

        double t3 = MPI_Wtime();
        t_unpack_total += (t3 - t2);
    }

    // bool is_sender = (g->my_color == t->sender_color);
    // fprintf(stdout, "[GTC PERF] rank %d run#%d %s: pack=%.3fs mpi=%.3fs unpack=%.3fs total=%.3fs strides=[%d,%d,%d,%d] n_peers=%d\n",
    //         world_rank, run_id, is_sender ? "SEND" : "RECV",
    //         t_pack_total, t_mpi_total, t_unpack_total,
    //         t_pack_total + t_mpi_total + t_unpack_total,
    //         strides[0], strides[1], strides[2], strides[3],
    //         g->num_peers);
    // fflush(stdout);
}
