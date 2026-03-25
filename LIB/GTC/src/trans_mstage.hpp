#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>

#include "internal.h"

void calc_mstage_chains_naive(gtc_trans_mstage* sm, gtc_grid* g);
void calc_mstage_chains_2stage_xiting(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void calc_mstage_chains_2stage_grouping(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);

gtc_trans_mstage* gtc_trans_mstage_create()
{
    auto* sm       = new gtc_trans_mstage();
    sm->style      = -1;
    sm->num_stages = 0;
    DLOG(0, "HAHAHA 1.0");
    return sm;
}

void gtc_trans_mstage_destroy(gtc_trans_mstage* sm)
{
    if (!sm)
        return;
    for (auto p : sm->send_bufs) free(p);
    for (auto p : sm->recv_bufs) free(p);
    for (auto p : sm->fwd_bufs) free(p);
    delete sm;
}

void gtc_trans_mstage_set_style(gtc_trans* t, int style)
{
    t->sm->style   = style;
    gtc_grid* g    = t->grid;
    bool is_sender = (g->my_color == t->sender_color);
    if (!is_sender)
        return;

    if (style == 97 || style == 98 || style == 99) {
        // calc_mstage_chains_naive(t->sm, g);
        // calc_mstage_chains_2stage_xiting(t->sm, g, t->sender_color, t->recv_color);
        calc_mstage_chains_2stage_grouping(t->sm, g, t->sender_color, t->recv_color);
    } else {
        fprintf(stderr, "gtc_trans_mstage_set_style: unknown style %d\n", style);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void gtc_trans_mstage_set_peer_chain(gtc_trans* t, const int* chain, int chain_len)
{
    gtc_trans_mstage* sm = t->sm;
    gtc_grid* g          = t->grid;
    int world_rank       = g->my_rank;

    if (chain_len < 2 || chain_len > GTC_MSTAGE_MAX_CHAIN_LEN) {
        fprintf(
            stdout, "rank %d: mstage set_peer_chain: chain_len=%d out of range [2, %d]\n", world_rank, chain_len,
            GTC_MSTAGE_MAX_CHAIN_LEN
        );
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (chain[0] != world_rank) {
        fprintf(
            stdout, "rank %d: mstage set_peer_chain: chain[0]=%d != my_rank (only sender calls this)\n", world_rank,
            chain[0]
        );
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int dst_rank = chain[chain_len - 1];
    gtc_peer *peer = nullptr;
    for (int i = 0; i < g->num_peers; i++) {
        if (g->peers[i].peer_rank == dst_rank) {
            peer = &g->peers[i];
            break;
        }
    }
    if (!peer) {
        fprintf(stdout, "rank %d: mstage set_peer_chain: dst_rank=%d not found in peers\n", world_rank, dst_rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    gtc_mstage_desc c = {};
    c.peer            = peer;
    c.payload_count   = peer->payload_count;
    c.chain_len       = chain_len;
    memcpy(c.chain, chain, chain_len * sizeof(int));
    sm->setup_descs.push_back(c);
}

/* ------------------------------------------------------------------ */
/*  mstage: setup                                                      */
/* ------------------------------------------------------------------ */

void gtc_trans_mstage_setup(gtc_trans* t)
{
    MPI_Comm comm = t->grid->comm;
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);
    gtc_trans_mstage* sm = t->sm;
    gtc_grid* g          = t->grid;
    bool is_sender       = (g->my_color == t->sender_color);

    double t0 = MPI_Wtime();

    /* ============================================================ */
    /* Phase 0: Sync global num_stages (before relay)               */
    /* ============================================================ */
    int local_max_stage = 0;
    if (is_sender) {
        for (const auto& c : sm->setup_descs)
            if (c.chain_len - 1 > local_max_stage)
                local_max_stage = c.chain_len - 1;
    }
    MPI_Allreduce(MPI_IN_PLACE, &local_max_stage, 1, MPI_INT, MPI_MAX, comm);
    sm->num_stages = local_max_stage;
    assert(sm->num_stages <= GTC_MSTAGE_MAX_STAGES);
    {
        double dt = MPI_Wtime() - t0;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase0 | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | num_stages=%d",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, sm->num_stages);
    }

    /* ============================================================ */
    /* Phase 1: Hop-by-hop descriptor relay                         */
    /*   Each hop does Allreduce + Isend/Recv.                      */
    /*   Sender sends to chain[1]; fwd1 forwards to chain[2]; etc.  */
    /*   Each rank accumulates descs in intermediate_descs[h].       */
    /* ============================================================ */
    /* Descs queued for forwarding at the next hop.
    At hop 0 the sender populates this from sm->setup_descs.
    At hop h>=1 this is filled from the previous hop's received descs. */
    sm->intermediate_descs.resize(sm->num_stages);

    for (int h = 0; h < sm->num_stages; h++) {
        double th0 = MPI_Wtime();

        /* --- Build fwd_queue for this hop --- */
        std::vector<gtc_mstage_desc> fwd_queue;
        if (h == 0) {
            if (is_sender)
                fwd_queue.assign(sm->setup_descs.begin(), sm->setup_descs.end());
        } else {
            for (const auto &d : sm->intermediate_descs[h - 1]) {
                if (d.hop(h + 1) >= 0)
                    fwd_queue.push_back(d);
            }
        }
        int n_to_send = (int)fwd_queue.size();
        {
            double dt = MPI_Wtime() - th0;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d build_fwd | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | n_to_send=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_to_send);
        }

        /* --- Pass 1: count descriptors per target rank --- */
        double th1 = MPI_Wtime();
        std::vector<int> target_count(world_size, 0);
        for (int i = 0; i < n_to_send; i++) target_count[fwd_queue[i].hop(h + 1)]++;

        /* --- Compute per-target offsets into a flat send buffer --- */
        constexpr int DS = gtc_mstage_desc::SERIALIZED_SIZE;
        std::vector<int> target_offset(world_size);
        int n_unique_targets = 0;
        int total_grouped    = 0;
        for (int r = 0; r < world_size; r++) {
            target_offset[r] = total_grouped * DS;
            if (target_count[r] > 0)
                n_unique_targets++;
            total_grouped += target_count[r];
        }

        /* --- Pass 2: fill flat send buffer (single contiguous allocation) --- */
        std::vector<int> send_flat(total_grouped * DS);
        std::vector<int> fill_cursor(world_size, 0);
        for (int i = 0; i < n_to_send; i++) {
            int target = fwd_queue[i].hop(h + 1);
            fwd_queue[i].serialize(&send_flat[target_offset[target] + fill_cursor[target] * DS]);
            fill_cursor[target]++;
        }
        {
            double dt = MPI_Wtime() - th1;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d serialize | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | targets=%d grouped=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_unique_targets, total_grouped);
        }

        /* --- Allreduce: how many unique senders each rank will hear from --- */
        double th2 = MPI_Wtime();
        std::vector<int> hop_counts(world_size, 0);
        for (int r = 0; r < world_size; r++)
            if (target_count[r] > 0)
                hop_counts[r] = 1;
        MPI_Allreduce(MPI_IN_PLACE, hop_counts.data(), world_size, MPI_INT, MPI_SUM, comm);
        int n_unique_senders = hop_counts[world_rank];
        {
            double dt = MPI_Wtime() - th2;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d allreduce | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | senders=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_unique_senders);
        }

        /* --- Aggregated Isend: one message per unique target --- */
        double th3 = MPI_Wtime();
        std::vector<MPI_Request> hop_reqs(n_unique_targets);
        int ri = 0;
        for (int r = 0; r < world_size; r++) {
            if (target_count[r] == 0)
                continue;
            MPI_Isend(&send_flat[target_offset[r]], target_count[r] * DS, MPI_INT, r, 8301 + h, comm, &hop_reqs[ri++]);
        }

        /* --- Probe + Recv: receive into intermediate_descs[h] --- */
        for (int i = 0; i < n_unique_senders; i++) {
            MPI_Status status;
            int msg_ints;
            MPI_Probe(MPI_ANY_SOURCE, 8301 + h, comm, &status);
            MPI_Get_count(&status, MPI_INT, &msg_ints);
            int n_descs_in_msg = msg_ints / DS;
            std::vector<int> recv_buf(msg_ints);
            MPI_Recv(recv_buf.data(), msg_ints, MPI_INT, status.MPI_SOURCE, 8301 + h, comm, MPI_STATUS_IGNORE);
            for (int j = 0; j < n_descs_in_msg; j++)
                sm->intermediate_descs[h].push_back(gtc_mstage_desc::deserialize(&recv_buf[j * DS]));
        }

        if (n_unique_targets > 0)
            MPI_Waitall(n_unique_targets, hop_reqs.data(), MPI_STATUSES_IGNORE);
        {
            double dt = MPI_Wtime() - th3;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d send_recv | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | recv_descs=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, (int)sm->intermediate_descs[h].size());
        }
        {
            double dt = MPI_Wtime() - th0;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d hop_total | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
        }

    }

    /* ============================================================ */
    /* Phase 3: Build per-stage action tables                       */
    /* ============================================================ */
    double t3 = MPI_Wtime();
    sm->stages.resize(sm->num_stages);
    for (auto& st : sm->stages) {
        st.total_send_size = 0;
        st.total_recv_size = 0;
    }

    /* Sender: stage 0 sends (pack from data) */
    if (is_sender) {
        for (int ci = 0; ci < (int)sm->setup_descs.size(); ci++) {
            const auto& c         = sm->setup_descs[ci];
            gtc_mstage_action act = {};
            act.peer_rank         = c.hop(1);
            act.payload_count     = c.payload_count;
            act.is_pack           = 1;
            act.is_unpack         = 0;
            act.peer              = c.peer;
            act.fwd_buf_idx       = -1;
            act.src_rank          = c.hop(0);
            act.dst_rank          = c.hop(c.chain_len - 1);
            sm->stages[0].sends.push_back(act);
        }
    }

    /* Intermediate / receiver actions derived from full-chain descriptors */
    int next_fwd_idx = 0;
    for (int h = 0; h < sm->num_stages; h++) {
        for (const auto &desc : sm->intermediate_descs[h]) {
            int payload   = desc.payload_count;
            int prev_rank = desc.hop(h);
            int next_rank = desc.hop(h + 2);
            int src_rank  = desc.hop(0);
            int dst_rank  = desc.hop(desc.chain_len - 1);

            bool is_intermediate = (next_rank >= 0);
            int fwd_idx          = is_intermediate ? next_fwd_idx : -1;

            /* Recv action (received at stage h) */
            {
                gtc_mstage_action act = {};
                act.peer_rank         = prev_rank;
                act.payload_count     = payload;
                act.is_pack           = 0;
                act.fwd_buf_idx       = fwd_idx;
                act.src_rank          = src_rank;
                act.dst_rank          = dst_rank;

                if (is_intermediate) {
                    act.is_unpack = 0;
                    act.peer      = nullptr;
                } else {
                    act.is_unpack = 1;
                    act.peer      = nullptr;
                    for (int j = 0; j < g->num_peers; j++) {
                        if (g->peers[j].peer_rank == src_rank) {
                            act.peer = &g->peers[j];
                            break;
                        }
                    }
                    if (!act.peer) {
                        fprintf(
                            stdout, "rank %d: mstage receiver cannot find peer for src_rank %d\n", world_rank, src_rank
                        );
                        MPI_Abort(MPI_COMM_WORLD, 1);
                    }
                }
                sm->stages[h].recvs.push_back(act);
            }

            /* Send action (intermediate only, at stage h + 1) */
            if (is_intermediate) {
                gtc_mstage_action act = {};
                act.peer_rank         = next_rank;
                act.payload_count     = payload;
                act.is_pack           = 0;
                act.is_unpack         = 0;
                act.peer              = nullptr;
                act.fwd_buf_idx       = fwd_idx;
                act.src_rank          = src_rank;
                act.dst_rank          = dst_rank;
                sm->stages[h + 1].sends.push_back(act);

                sm->fwd_sizes.push_back(payload);
                next_fwd_idx++;
            }
        }
    }

    {
        double dt = MPI_Wtime() - t3;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase3 build_act | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }

    /* Sort actions by (peer_rank, src_rank, dst_rank) so that both sides of
       a communication pair process messages in the same deterministic order.
       (peer_rank, src_rank) alone is insufficient when a sender has multiple
       chains routed through the same forwarder to different destinations. */
    double t3sort = MPI_Wtime();
    auto action_cmp = [](const gtc_mstage_action& a, const gtc_mstage_action& b) {
        if (a.peer_rank != b.peer_rank)
            return a.peer_rank < b.peer_rank;
        if (a.src_rank != b.src_rank)
            return a.src_rank < b.src_rank;
        return a.dst_rank < b.dst_rank;
    };
    for (int s = 0; s < sm->num_stages; s++) {
        std::sort(sm->stages[s].sends.begin(), sm->stages[s].sends.end(), action_cmp);
        std::sort(sm->stages[s].recvs.begin(), sm->stages[s].recvs.end(), action_cmp);
    }

    /* Compute buffer offsets */
    for (int s = 0; s < sm->num_stages; s++) {
        auto& st = sm->stages[s];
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
    {
        double dt = MPI_Wtime() - t3sort;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase3 sort+offs | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }

    /* ============================================================ */
    /* Phase 4: Pre-allocate buffers (sized for double = max type)  */
    /* ============================================================ */
    double t4 = MPI_Wtime();
    sm->send_bufs.resize(sm->num_stages, nullptr);
    sm->recv_bufs.resize(sm->num_stages, nullptr);
    for (int s = 0; s < sm->num_stages; s++) {
        if (sm->stages[s].total_send_size > 0)
            sm->send_bufs[s] = malloc(sm->stages[s].total_send_size * sizeof(double));
        if (sm->stages[s].total_recv_size > 0)
            sm->recv_bufs[s] = malloc(sm->stages[s].total_recv_size * sizeof(double));
    }
    sm->fwd_bufs.resize(sm->fwd_sizes.size(), nullptr);
    for (int i = 0; i < (int)sm->fwd_sizes.size(); i++) sm->fwd_bufs[i] = malloc(sm->fwd_sizes[i] * sizeof(double));

    int max_reqs = 0;
    for (int s = 0; s < sm->num_stages; s++) {
        int n = (int)sm->stages[s].sends.size() + (int)sm->stages[s].recvs.size();
        if (n > max_reqs)
            max_reqs = n;
    }
    sm->reqs_buf.resize(max_reqs);
    {
        double dt = MPI_Wtime() - t4;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase4 alloc     | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }

    /* ============================================================ */
    /* Phase 5: Verify all peers have chains (sender only)          */
    /* ============================================================ */
    double t5 = MPI_Wtime();
    if (is_sender) {
        for (int i = 0; i < g->num_peers; i++) {
            bool found = false;
            for (const auto& chain : sm->setup_descs) {
                if (chain.peer == &g->peers[i]) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                fprintf(
                    stdout, "rank %d: mstage peer %d (rank %d) has no chain assigned\n", world_rank, i,
                    g->peers[i].peer_rank
                );
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
    }
    {
        double dt = MPI_Wtime() - t5;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase5 verify    | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
    {
        double dt = MPI_Wtime() - t0;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage setup total      | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
}

/* ------------------------------------------------------------------ */
/*  mstage: run                                                        */
/* ------------------------------------------------------------------ */

template<typename T> void gtc_trans_mstage_run(gtc_trans* t, MPI_Comm comm, T* data, const int strides[4])
{
    gtc_grid* g          = t->grid;
    gtc_trans_mstage* sm = t->sm;

    for (int s = 0; s < sm->num_stages; s++) {
        auto& st  = sm->stages[s];
        T* sbuf   = (T*)sm->send_bufs[s];
        T* rbuf   = (T*)sm->recv_bufs[s];
        int nreqs = 0;

        /* Prepare send buffer */
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto& a = st.sends[i];
            if (a.is_pack) {
                pack_overlap<T>(
                    data, g->xst, g->yst, g->zst, g->wst, strides, a.peer,
                    &sbuf[st.send_buf_offsets[i]]
                );
            } else {
                memcpy(&sbuf[st.send_buf_offsets[i]], (T*)sm->fwd_bufs[a.fwd_buf_idx], a.payload_count * sizeof(T));
            }
        }

        /* Post Irecv */
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto& a = st.recvs[i];
            MPI_Irecv(
                &rbuf[st.recv_buf_offsets[i]], a.payload_count * (int)sizeof(T), MPI_BYTE, a.peer_rank, 8310 + s, comm,
                &sm->reqs_buf[nreqs++]
            );
        }

        /* Post Isend */
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto& a = st.sends[i];
            MPI_Isend(
                &sbuf[st.send_buf_offsets[i]], a.payload_count * (int)sizeof(T), MPI_BYTE, a.peer_rank, 8310 + s, comm,
                &sm->reqs_buf[nreqs++]
            );
        }

        /* Waitall */
        if (nreqs > 0)
            MPI_Waitall(nreqs, sm->reqs_buf.data(), MPI_STATUSES_IGNORE);

        /* Process received data */
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto& a = st.recvs[i];
            if (a.is_unpack) {
                unpack_overlap<T>(
                    &rbuf[st.recv_buf_offsets[i]], data, g->xst, g->yst, g->zst, g->wst, strides,
                    a.peer
                );
            } else {
                memcpy((T*)sm->fwd_bufs[a.fwd_buf_idx], &rbuf[st.recv_buf_offsets[i]], a.payload_count * sizeof(T));
            }
        }
    }
}


void calc_mstage_chains_naive(gtc_trans_mstage* sm, gtc_grid* g)
{
    for (int i = 0; i < g->num_peers; i++) {
        gtc_mstage_desc c = {};
        c.peer            = &g->peers[i];
        c.payload_count   = c.peer->payload_count;
        c.chain_len       = 2;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = c.peer->peer_rank;
        sm->setup_descs.push_back(c);
    }
}

void calc_mstage_chains_2stage_xiting(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    int world_size  = g->world_size;
    int* all_colors = g->all_colors;

    int sender_size = 0, recv_size = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color)
            sender_size++;
        if (all_colors[i] == recv_color)
            recv_size++;
    }

    std::vector<int> sender_ranks(sender_size), recv_ranks(recv_size);
    int si = 0, ri = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color)
            sender_ranks[si++] = i;
        if (all_colors[i] == recv_color)
            recv_ranks[ri++] = i;
    }

    auto calc_fwd = [&](int sender_local_idx_1, int recv_idx_1) -> int {
        int group_size = recv_size;
        int grp        = (sender_local_idx_1 - 1) / group_size;
        int fwd        = grp * group_size + recv_idx_1;
        if (fwd > sender_size)
            fwd = ((fwd - 1) % sender_size) + 1;
        return sender_ranks[fwd - 1];
    };

    int my_idx_1 = -1;
    for (int i = 0; i < sender_size; i++)
        if (sender_ranks[i] == g->my_rank) {
            my_idx_1 = i + 1;
            break;
        }

    for (int i = 0; i < g->num_peers; i++) {
        int recv_idx_1 = -1;
        for (int j = 0; j < recv_size; j++)
            if (recv_ranks[j] == g->peers[i].peer_rank) {
                recv_idx_1 = j + 1;
                break;
            }
        int fwd_rank = calc_fwd(my_idx_1, recv_idx_1);

        gtc_mstage_desc c = {};
        c.peer            = &g->peers[i];
        c.payload_count   = c.peer->payload_count;
        c.chain_len       = 3;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = fwd_rank;
        c.chain[2]        = c.peer->peer_rank;
        sm->setup_descs.push_back(c);
    }
}

void calc_mstage_chains_2stage_grouping(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    int world_size  = g->world_size;
    int* all_colors = g->all_colors;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color)
            senders.push_back(i);
        if (all_colors[i] == recv_color)
            recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs              = (int)ceil(sqrt((double)S));
    int Gr              = (int)ceil(sqrt((double)R));
    int sgrp_size       = (S + Gs - 1) / Gs;
    int rgrp_size       = (R + Gr - 1) / Gr;
    int total_fwd_slots = Gs * Gr;

    std::vector<int> fwd_ranks(total_fwd_slots);
    for (int k = 0; k < total_fwd_slots; k++) fwd_ranks[k] = (int)((long long)k * world_size / total_fwd_slots);

    int my_sidx = -1;
    for (int i = 0; i < S; i++)
        if (senders[i] == g->my_rank) {
            my_sidx = i;
            break;
        }
    int my_sg = my_sidx / sgrp_size;

    for (int i = 0; i < g->num_peers; i++) {
        int ridx = -1;
        for (int j = 0; j < R; j++)
            if (recvers[j] == g->peers[i].peer_rank) {
                ridx = j;
                break;
            }
        int rg   = ridx / rgrp_size;
        int slot = my_sg * Gr + rg;
        assert(slot >= 0 && slot < total_fwd_slots);
        int fwd_rank = fwd_ranks[slot];

        gtc_mstage_desc c = {};
        c.peer            = &g->peers[i];
        c.payload_count   = c.peer->payload_count;
        c.chain_len       = 3;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = fwd_rank;
        c.chain[2]        = c.peer->peer_rank;
        sm->setup_descs.push_back(c);
    }
}
