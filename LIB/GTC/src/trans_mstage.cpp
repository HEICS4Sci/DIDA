#include <algorithm>
#include <cassert>
#include <cmath>
#include <string>
#include <vector>

#include "trans.h"

#define GTC_DEBUG 1

#define GTC_MSTAGE_MAX_STAGES    8
#define GTC_MSTAGE_MAX_CHAIN_LEN (GTC_MSTAGE_MAX_STAGES + 1)

struct gtc_mstage_desc {
    static constexpr int SERIALIZED_SIZE = 2 + GTC_MSTAGE_MAX_CHAIN_LEN;

    int payload_count;                      /* overlap 区域的数据元素数量 */
    int chain_len;                          /* chain 中 rank 的总数（含 src 和 dst） */
    int chain[GTC_MSTAGE_MAX_CHAIN_LEN];   /* 完整路由路径 [src, hop1, ..., hopN, dst] */
    gtc_grid_overlap *ovlp;                 /* 对应的 grid overlap；
                                               仅 sender 的 sm->setup_descs 有意义，其余为 nullptr */

    int hop(int i) const { return (i >= 0 && i < chain_len) ? chain[i] : -1; }

    void serialize(int *buf) const {
        buf[0] = payload_count;
        buf[1] = chain_len;
        memcpy(&buf[2], chain, GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
    }

    static gtc_mstage_desc deserialize(const int *buf) {
        gtc_mstage_desc d;
        d.payload_count = buf[0];
        d.chain_len = buf[1];
        memcpy(d.chain, &buf[2], GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
        d.ovlp = nullptr;
        return d;
    }
};

enum gtc_mstage_action_type { PACK_SEND, FWD_SEND, FWD_RECV, RECV_UNPACK };

struct gtc_mstage_action {
    int peer_rank;
    int payload_count;
    int src_rank, dst_rank;
    gtc_mstage_action_type type;
    union {
        struct { gtc_grid_overlap *ovlp; } pack_send;
        struct { int fwd_buf_idx; }        fwd_send;
        struct { int fwd_buf_idx; }        fwd_recv;
        struct { gtc_grid_overlap *ovlp; } recv_unpack;
    };
};

struct gtc_mstage_peer_group {
    int peer_rank;
    int buf_offset;
    int total_count;
};

struct gtc_mstage_stage_info {
    std::vector<gtc_mstage_action> sends;
    std::vector<int> send_buf_offsets;
    int total_send_size;

    std::vector<gtc_mstage_action> recvs;
    std::vector<int> recv_buf_offsets;
    int total_recv_size;

    std::vector<gtc_mstage_peer_group> send_peers;
    std::vector<gtc_mstage_peer_group> recv_peers;
};

struct gtc_trans_mstage {
    std::string style_name;

    /* set_peer_chain storage (sender only) */
    std::vector<gtc_mstage_desc> setup_descs;

    /* computed during setup */
    int num_stages;
    std::vector<gtc_mstage_stage_info> stages;

    /* descriptors received by intermediates / receiver during setup, grouped by stage */
    std::vector<std::vector<gtc_mstage_desc>> intermediate_descs;

    /* pre-allocated buffers (setup-time allocation, reused across runs) */
    std::vector<void *> send_bufs;  /* [num_stages] */
    std::vector<void *> recv_bufs;  /* [num_stages] */
    std::vector<void *> fwd_bufs;   /* per intermediate chain passing through this rank */
    std::vector<int>    fwd_sizes;  /* payload_count for each fwd_buf entry */

    /* pre-allocated MPI request buffer (sized to max sends+recvs across stages) */
    std::vector<MPI_Request> reqs_buf;

    bool ondemand_buffer = false;
};

void calc_naive_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void calc_mstage_chains_2stage_xiting(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void calc_2stage_grouping_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void calc_3stage_grouping_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void distribute_chain_descriptors(gtc_trans* t);
void distribute_chain_descriptors_2stage_grouping_fast(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void distribute_chain_descriptors_3stage_grouping_fast(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color);
void build_chain_actions(gtc_trans* t);
void allocate_buffers(gtc_trans_mstage* sm);
void deallocate_buffers(gtc_trans_mstage* sm);

gtc_trans_mstage* gtc_trans_mstage_create()
{
    auto* sm       = new gtc_trans_mstage();
    sm->num_stages = 0;
    return sm;
}

void gtc_trans_mstage_destroy(gtc_trans_mstage* sm)
{
    if (!sm) return;
    deallocate_buffers(sm);
    delete sm;
}

void gtc_trans_mstage_set_style(gtc_trans* t, const char *style)
{
    t->sm->style_name = std::string(style);
}

void gtc_trans_mstage_set_style_int(gtc_trans* t, int style)
{
    if (style == 97) {
        gtc_trans_mstage_set_style(t, "naive");
    } else if (style == 98) {
        gtc_trans_mstage_set_style(t, "3stage+fastsetup+ondemandbuffer");
    } else if (style == 99) {
        gtc_trans_mstage_set_style(t, "3stage+fastsetup+ondemandbuffer");
    } else {
        fprintf(stderr, "gtc_trans_mstage_set_style_int: unknown style int %d\n", style);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void gtc_trans_mstage_setup(gtc_trans* t)
{
    double t0 = MPI_Wtime();
    gtc_trans_mstage* sm = t->sm;
    gtc_grid* g          = t->grid;

    auto has = [&](std::string &sn, const char* f) { return sn.find(f) != std::string::npos; };

    if (has(sm->style_name, "naive")) {
        calc_naive_chains(sm, g, t->sender_color, t->recv_color);
    } else if (has(sm->style_name, "3stage")) {
        calc_3stage_grouping_chains(sm, g, t->sender_color, t->recv_color);
    } else if (has(sm->style_name, "2stage")) {
        calc_2stage_grouping_chains(sm, g, t->sender_color, t->recv_color);
    } else {
        fprintf(stderr, "gtc_trans_mstage_setup: unknown style \"%s\"\n", sm->style_name.c_str());
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (!has(sm->style_name, "fastsetup")) {
        distribute_chain_descriptors(t);
    } else {
        if (has(sm->style_name, "3stage"))
            distribute_chain_descriptors_3stage_grouping_fast(sm, g, t->sender_color, t->recv_color);
        else if (has(sm->style_name, "2stage"))
            distribute_chain_descriptors_2stage_grouping_fast(sm, g, t->sender_color, t->recv_color);
        else {
            fprintf(stderr, "gtc_trans_mstage_setup: unknown fast setup \"%s\"\n", sm->style_name.c_str());
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    build_chain_actions(t);

    if (!has(sm->style_name, "ondemandbuffer")) {
        sm->ondemand_buffer = false;
        allocate_buffers(sm);
    } else {
        sm->ondemand_buffer = true;
    }

#if GTC_DEBUG
    {
        double dt = MPI_Wtime() - t0;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage setup (%s) total | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             sm->style_name.c_str(), agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
#endif
}

template<typename T> void gtc_trans_mstage_run(gtc_trans* t, MPI_Comm comm, T* data, const int strides[4])
{
    gtc_grid* g          = t->grid;
    gtc_trans_mstage* sm = t->sm;

    if (sm->ondemand_buffer) allocate_buffers(sm);

    for (int s = 0; s < sm->num_stages; s++) {
        auto& st  = sm->stages[s];
        T* sbuf   = (T*)sm->send_bufs[s];
        T* rbuf   = (T*)sm->recv_bufs[s];
        int nreqs = 0;

        /* Prepare send buffer */
        for (int i = 0; i < (int)st.sends.size(); i++) {
            const auto& act = st.sends[i];
            if (act.type == PACK_SEND) {
                pack_overlap<T>(
                    data, g->xst, g->yst, g->zst, g->wst, strides, act.pack_send.ovlp,
                    &sbuf[st.send_buf_offsets[i]]
                );
            } else {
                memcpy(&sbuf[st.send_buf_offsets[i]], (T*)sm->fwd_bufs[act.fwd_send.fwd_buf_idx], act.payload_count * sizeof(T));
            }
        }

        /* Post Irecv (aggregated per peer) */
        for (const auto& pg : st.recv_peers) {
            MPI_Irecv(&rbuf[pg.buf_offset], pg.total_count * (int)sizeof(T), MPI_BYTE, pg.peer_rank, 8310 + s, comm, &sm->reqs_buf[nreqs++]);
        }

        /* Post Isend (aggregated per peer) */
        for (const auto& pg : st.send_peers) {
            MPI_Isend(&sbuf[pg.buf_offset], pg.total_count * (int)sizeof(T), MPI_BYTE, pg.peer_rank, 8310 + s, comm, &sm->reqs_buf[nreqs++]);
        }

        /* Waitall */
        if (nreqs > 0)
            MPI_Waitall(nreqs, sm->reqs_buf.data(), MPI_STATUSES_IGNORE);

        /* Process received data */
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            const auto& act = st.recvs[i];
            if (act.type == RECV_UNPACK) {
                unpack_overlap<T>(
                    &rbuf[st.recv_buf_offsets[i]], data, g->xst, g->yst, g->zst, g->wst, strides,
                    act.recv_unpack.ovlp
                );
            } else {
                memcpy((T*)sm->fwd_bufs[act.fwd_recv.fwd_buf_idx], &rbuf[st.recv_buf_offsets[i]], act.payload_count * sizeof(T));
            }
        }
    }

    if (sm->ondemand_buffer) deallocate_buffers(sm);
}

template void gtc_trans_mstage_run<float>(gtc_trans*, MPI_Comm, float*, const int[4]);
template void gtc_trans_mstage_run<double>(gtc_trans*, MPI_Comm, double*, const int[4]);
template void gtc_trans_mstage_run<int8_t>(gtc_trans*, MPI_Comm, int8_t*, const int[4]);
template void gtc_trans_mstage_run<int16_t>(gtc_trans*, MPI_Comm, int16_t*, const int[4]);
template void gtc_trans_mstage_run<int32_t>(gtc_trans*, MPI_Comm, int32_t*, const int[4]);
template void gtc_trans_mstage_run<int64_t>(gtc_trans*, MPI_Comm, int64_t*, const int[4]);

void calc_naive_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    sm->num_stages = 1;
    if (g->my_color != sender_color) return;
    for (int i = 0; i < g->num_overlaps; i++) {
        gtc_mstage_desc c = {};
        c.ovlp            = &g->overlaps[i];
        c.payload_count   = c.ovlp->count;
        c.chain_len       = 2;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = c.ovlp->rank;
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

    for (int i = 0; i < g->num_overlaps; i++) {
        int recv_idx_1 = -1;
        for (int j = 0; j < recv_size; j++)
            if (recv_ranks[j] == g->overlaps[i].rank) {
                recv_idx_1 = j + 1;
                break;
            }
        int fwd_rank = calc_fwd(my_idx_1, recv_idx_1);

        gtc_mstage_desc c = {};
        c.ovlp            = &g->overlaps[i];
        c.payload_count   = c.ovlp->count;
        c.chain_len       = 3;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = fwd_rank;
        c.chain[2]        = c.ovlp->rank;
        sm->setup_descs.push_back(c);
    }
}

void calc_2stage_grouping_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    sm->num_stages = 2;
    if (g->my_color != sender_color) return;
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

    for (int i = 0; i < g->num_overlaps; i++) {
        int ridx = -1;
        for (int j = 0; j < R; j++)
            if (recvers[j] == g->overlaps[i].rank) {
                ridx = j;
                break;
            }
        int rg   = ridx / rgrp_size;
        int slot = my_sg * Gr + rg;
        assert(slot >= 0 && slot < total_fwd_slots);
        int fwd_rank = fwd_ranks[slot];

        gtc_mstage_desc c = {};
        c.ovlp            = &g->overlaps[i];
        c.payload_count   = c.ovlp->count;
        c.chain_len       = 3;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = fwd_rank;
        c.chain[2]        = c.ovlp->rank;
        sm->setup_descs.push_back(c);
    }
}

/*
 * 3-stage grouping: sender → fwd1 → fwd2 → receiver  (chain_len = 4)
 *
 * Uses cbrt-based decomposition so every stage has fan-in/fan-out ≈ cbrt(N):
 *   - Senders:   Gs1 super-groups × Gs2 sub-groups, each sub-group ≈ cbrt(S) members
 *   - Receivers: Gr1 super-groups × Gr2 sub-groups, each sub-group ≈ cbrt(R) members
 *   - fwd1 indexed by (sender_sub_group, receiver_super_group)
 *       fan-in  from senders  ≈ cbrt(S)   (one sub-group)
 *       fan-out to fwd2       ≈ cbrt(R)   (Gr2 sub-groups inside one receiver super-group)
 *   - fwd2 indexed by (sender_super_group, receiver_sub_group)
 *       fan-in  from fwd1     ≈ cbrt(S)   (Gs2 sub-groups inside one sender super-group)
 *       fan-out to receivers  ≈ cbrt(R)   (one sub-group)
 */
void calc_3stage_grouping_chains(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    sm->num_stages = 3;
    if (g->my_color != sender_color) return;
    int world_size  = g->world_size;
    int* all_colors = g->all_colors;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs1 = std::max(1, (int)ceil(cbrt((double)S)));
    int Gs2 = std::max(1, (int)ceil(cbrt((double)S)));
    int total_sender_subgroups   = Gs1 * Gs2;
    int sgrp_size                = (S + total_sender_subgroups - 1) / total_sender_subgroups;

    int Gr1 = std::max(1, (int)ceil(cbrt((double)R)));
    int Gr2 = std::max(1, (int)ceil(cbrt((double)R)));
    int total_receiver_subgroups = Gr1 * Gr2;
    int rgrp_size                = (R + total_receiver_subgroups - 1) / total_receiver_subgroups;

    int total_fwd1_slots = total_sender_subgroups * Gr1;
    int total_fwd2_slots = Gs1 * total_receiver_subgroups;

    std::vector<int> fwd1_ranks(total_fwd1_slots);
    std::vector<int> fwd2_ranks(total_fwd2_slots);
    for (int k = 0; k < total_fwd1_slots; k++)
        fwd1_ranks[k] = (int)((long long)k * world_size / total_fwd1_slots);
    for (int k = 0; k < total_fwd2_slots; k++)
        fwd2_ranks[k] = (int)((long long)k * world_size / total_fwd2_slots);

    int my_sidx = -1;
    for (int i = 0; i < S; i++)
        if (senders[i] == g->my_rank) { my_sidx = i; break; }
    int my_gssl = my_sidx / sgrp_size;   // global sender sub-group index
    int my_ssg  = my_gssl / Gs2;          // sender super-group index

    DLOG(0, "mstage 3stage_grouping: S=%d R=%d Gs1=%d Gs2=%d sgrp_size=%d Gr1=%d Gr2=%d rgrp_size=%d fwd1_slots=%d fwd2_slots=%d",
         S, R, Gs1, Gs2, sgrp_size, Gr1, Gr2, rgrp_size, total_fwd1_slots, total_fwd2_slots);

    for (int i = 0; i < g->num_overlaps; i++) {
        int ridx = -1;
        for (int j = 0; j < R; j++)
            if (recvers[j] == g->overlaps[i].rank) { ridx = j; break; }
        int grsl = ridx / rgrp_size;     // global receiver sub-group index
        int rsg  = grsl / Gr2;            // receiver super-group index

        int fwd1_slot = my_gssl * Gr1 + rsg;
        int fwd2_slot = my_ssg * total_receiver_subgroups + grsl;
        assert(fwd1_slot >= 0 && fwd1_slot < total_fwd1_slots);
        assert(fwd2_slot >= 0 && fwd2_slot < total_fwd2_slots);

        gtc_mstage_desc c = {};
        c.ovlp            = &g->overlaps[i];
        c.payload_count   = c.ovlp->count;
        c.chain_len       = 4;
        c.chain[0]        = g->my_rank;
        c.chain[1]        = fwd1_ranks[fwd1_slot];
        c.chain[2]        = fwd2_ranks[fwd2_slot];
        c.chain[3]        = c.ovlp->rank;
        sm->setup_descs.push_back(c);
    }
}

void distribute_chain_descriptors(gtc_trans* t)
{
    MPI_Comm comm = t->grid->comm;
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);
    gtc_trans_mstage* sm = t->sm;
    gtc_grid* g          = t->grid;
    bool is_sender       = (g->my_color == t->sender_color);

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
#if GTC_DEBUG
        {
            double dt = MPI_Wtime() - th0;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d build_fwd | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | n_to_send=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_to_send);
        }
#endif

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
#if GTC_DEBUG
        {
            double dt = MPI_Wtime() - th1;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d serialize | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | targets=%d grouped=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_unique_targets, total_grouped);
        }
#endif
        /* --- Allreduce: how many unique senders each rank will hear from --- */
        double th2 = MPI_Wtime();
        std::vector<int> hop_counts(world_size, 0);
        for (int r = 0; r < world_size; r++)
            if (target_count[r] > 0)
                hop_counts[r] = 1;
        MPI_Allreduce(MPI_IN_PLACE, hop_counts.data(), world_size, MPI_INT, MPI_SUM, comm);
        int n_unique_senders = hop_counts[world_rank];
#if GTC_DEBUG
        {
            double dt = MPI_Wtime() - th2;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d allreduce | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d) | senders=%d",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max, n_unique_senders);
        }
#endif
        /* --- Step A+B: Irecv then Isend size notifications, Waitall --- */
        double th3 = MPI_Wtime();
        int tag_notify = 8400 + h;
        int tag_data   = 8500 + h;

        std::vector<int> sender_ranks(n_unique_senders);
        std::vector<int> sender_counts(n_unique_senders);
        std::vector<MPI_Request> notify_recv_reqs(n_unique_senders);
        for (int i = 0; i < n_unique_senders; i++)
            MPI_Irecv(&sender_counts[i], 1, MPI_INT, MPI_ANY_SOURCE, tag_notify, comm, &notify_recv_reqs[i]);
        double t_notify_irecv = MPI_Wtime() - th3;

        double t_notify_isend_start = MPI_Wtime();
        std::vector<MPI_Request> notify_send_reqs(n_unique_targets);
        int ri = 0;
        for (int r = 0; r < world_size; r++) {
            if (target_count[r] == 0) continue;
            MPI_Isend(&target_count[r], 1, MPI_INT, r, tag_notify, comm, &notify_send_reqs[ri++]);
        }
        double t_notify_send = MPI_Wtime() - t_notify_isend_start;

        double t_notify_wait_start = MPI_Wtime();
        std::vector<MPI_Status> notify_statuses(n_unique_senders);
        if (n_unique_senders > 0)
            MPI_Waitall(n_unique_senders, notify_recv_reqs.data(), notify_statuses.data());
        for (int i = 0; i < n_unique_senders; i++)
            sender_ranks[i] = notify_statuses[i].MPI_SOURCE;
        if (n_unique_targets > 0)
            MPI_Waitall(n_unique_targets, notify_send_reqs.data(), MPI_STATUSES_IGNORE);
        double t_notify_recv = MPI_Wtime() - t_notify_wait_start;

        /* --- Step C: Pre-post Irecv for data from each known sender --- */
        double t_irecv_start = MPI_Wtime();
        int total_recv_ints = 0;
        for (int i = 0; i < n_unique_senders; i++) total_recv_ints += sender_counts[i] * DS;
        std::vector<int> recv_flat(total_recv_ints);
        std::vector<MPI_Request> data_recv_reqs(n_unique_senders);
        std::vector<int> recv_offsets(n_unique_senders);
        int roff = 0;
        for (int i = 0; i < n_unique_senders; i++) {
            recv_offsets[i] = roff;
            int msg_ints = sender_counts[i] * DS;
            MPI_Irecv(&recv_flat[roff], msg_ints, MPI_INT, sender_ranks[i], tag_data, comm, &data_recv_reqs[i]);
            roff += msg_ints;
        }
        double t_irecv_post = MPI_Wtime() - t_irecv_start;

        /* --- Step D: Isend data (one message per unique target) --- */
        double t_isend_start = MPI_Wtime();
        std::vector<MPI_Request> data_send_reqs(n_unique_targets);
        ri = 0;
        for (int r = 0; r < world_size; r++) {
            if (target_count[r] == 0) continue;
            MPI_Isend(&send_flat[target_offset[r]], target_count[r] * DS, MPI_INT, r, tag_data, comm, &data_send_reqs[ri++]);
        }
        double t_isend_post = MPI_Wtime() - t_isend_start;

        /* --- Step E: Waitall on data Irecv + Isend --- */
        double t_wa0 = MPI_Wtime();
        if (n_unique_senders > 0)
            MPI_Waitall(n_unique_senders, data_recv_reqs.data(), MPI_STATUSES_IGNORE);
        if (n_unique_targets > 0)
            MPI_Waitall(n_unique_targets, data_send_reqs.data(), MPI_STATUSES_IGNORE);
        double t_waitall = MPI_Wtime() - t_wa0;

        /* --- Step F: Deserialize received data --- */
        double t_deser_start = MPI_Wtime();
        for (int i = 0; i < n_unique_senders; i++) {
            int n_descs = sender_counts[i];
            int base = recv_offsets[i];
            for (int j = 0; j < n_descs; j++)
                sm->intermediate_descs[h].push_back(gtc_mstage_desc::deserialize(&recv_flat[base + j * DS]));
        }
        double t_deser = MPI_Wtime() - t_deser_start;

        int total_recv_descs = (int)sm->intermediate_descs[h].size();
#if GTC_DEBUG
        {
            double vals[8] = {
                MPI_Wtime() - th3,          // [0] total
                t_notify_irecv,             // [1] notify Irecv posting
                t_notify_send,              // [2] notify Isend posting
                t_notify_recv,              // [3] notify Waitall (recv + send completion)
                t_irecv_post,               // [4] data Irecv posting
                t_isend_post,               // [5] data Isend posting
                t_waitall,                  // [6] data Waitall
                t_deser,                    // [7] deserialize
            };
            mys_aggregate_t aggs[8];
            mys_aggregate_analysis_array(8, vals, aggs);
            DLOG(0, "mstage Phase1 h=%d send_recv | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[0].self, aggs[0].avg, aggs[0].min, aggs[0].loc_min, aggs[0].max, aggs[0].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d ntf_irecv    | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[1].self, aggs[1].avg, aggs[1].min, aggs[1].loc_min, aggs[1].max, aggs[1].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d ntf_isend    | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[2].self, aggs[2].avg, aggs[2].min, aggs[2].loc_min, aggs[2].max, aggs[2].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d ntf_waitall  | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[3].self, aggs[3].avg, aggs[3].min, aggs[3].loc_min, aggs[3].max, aggs[3].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d irecv_post   | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[4].self, aggs[4].avg, aggs[4].min, aggs[4].loc_min, aggs[4].max, aggs[4].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d isend_post   | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[5].self, aggs[5].avg, aggs[5].min, aggs[5].loc_min, aggs[5].max, aggs[5].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d waitall      | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[6].self, aggs[6].avg, aggs[6].min, aggs[6].loc_min, aggs[6].max, aggs[6].loc_max);
            DLOG(aggs[0].loc_max, "  h=%d deser        | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, aggs[7].self, aggs[7].avg, aggs[7].min, aggs[7].loc_min, aggs[7].max, aggs[7].loc_max);
            if (world_rank == aggs[0].loc_max)
                DLOG_SELF("  h=%d slowest rank | n_to_send=%d n_targets=%d n_senders=%d recv_descs=%d",
                          h, n_to_send, n_unique_targets, n_unique_senders, total_recv_descs);
        }
        {
            double dt = MPI_Wtime() - th0;
            mys_aggregate_t agg = mys_aggregate_analysis(dt);
            DLOG(0, "mstage Phase1 h=%d hop_total | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
                 h, agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
        }
#endif
#if GTC_DEBUG >= 2
        {
            double t_send_recv_total = MPI_Wtime() - th3;
            mys_string_t *tgt_str = mys_string_create();
            for (int r = 0; r < world_size; r++) {
                if (target_count[r] > 0)
                    mys_string_fmt(tgt_str, "%s%d(%d)", tgt_str->size > 0 ? "," : "", r, target_count[r]);
            }
            mys_string_t *src_str = mys_string_create();
            for (int i = 0; i < n_unique_senders; i++) {
                mys_string_fmt(src_str, "%s%d(%d)", src_str->size > 0 ? "," : "", sender_ranks[i], sender_counts[i]);
            }
            const char * hostn = mys_hostname();
            DLOG_SELF("  h=%d | send=%d tgt=%d src=%d recv=%d | total %.3f ntf_isend %.3f ntf_wait %.3f isend %.3f waitall %.3f deser %.3f | targets=[%s] senders=[%s] host=%s",
                h, n_to_send, n_unique_targets, n_unique_senders, total_recv_descs,
                t_send_recv_total, t_notify_send, t_notify_recv, t_isend_post, t_waitall, t_deser,
                tgt_str->text, src_str->text, hostn);
            mys_string_destroy(&tgt_str);
            mys_string_destroy(&src_str);
        }
#endif
    }
}

static int grid_overlap_count(const int* all_grids, int rank_a, int rank_b)
{
    const int* ea = &all_grids[rank_a * 8];
    const int* eb = &all_grids[rank_b * 8];
    int count = 1;
    for (int d = 0; d < 4; d++) {
        int lo = std::max(ea[d * 2], eb[d * 2]);
        int hi = std::min(ea[d * 2 + 1], eb[d * 2 + 1]);
        if (hi < lo) return 0;
        count *= (hi - lo + 1);
    }
    return count;
}

void distribute_chain_descriptors_2stage_grouping_fast(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    int world_size   = g->world_size;
    int my_rank      = g->my_rank;
    int* all_colors  = g->all_colors;
    int* all_grids = g->all_grids;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs              = (int)ceil(sqrt((double)S));
    int Gr              = (int)ceil(sqrt((double)R));
    int sgrp_size       = (S + Gs - 1) / Gs;
    int rgrp_size       = (R + Gr - 1) / Gr;
    int total_fwd_slots = Gs * Gr;

    std::vector<int> fwd_ranks(total_fwd_slots);
    for (int k = 0; k < total_fwd_slots; k++)
        fwd_ranks[k] = (int)((long long)k * world_size / total_fwd_slots);

    sm->intermediate_descs.resize(2);

    /* Pre-count matching slots for reserve() */
    int my_fwd_slots = 0;
    for (int k = 0; k < total_fwd_slots; k++)
        if (fwd_ranks[k] == my_rank) my_fwd_slots++;

    sm->intermediate_descs[0].reserve(my_fwd_slots * sgrp_size * rgrp_size);
    if (g->my_color == recv_color)
        sm->intermediate_descs[1].reserve(S);

    /* --- Fwd role: I appear in fwd_ranks[] --- */
    for (int k = 0; k < total_fwd_slots; k++) {
        if (fwd_ranks[k] != my_rank) continue;
        int sg = k / Gr;   /* sender group */
        int rg = k % Gr;   /* receiver group */

        int s_start = sg * sgrp_size;
        int s_end   = std::min(s_start + sgrp_size, S);
        int r_start = rg * rgrp_size;
        int r_end   = std::min(r_start + rgrp_size, R);

        for (int si = s_start; si < s_end; si++) {
            for (int ri = r_start; ri < r_end; ri++) {
                int pc = grid_overlap_count(all_grids, senders[si], recvers[ri]);
                if (pc == 0) continue;
                gtc_mstage_desc d = {};
                d.payload_count = pc;
                d.chain_len = 3;
                d.chain[0] = senders[si];
                d.chain[1] = my_rank;
                d.chain[2] = recvers[ri];
                d.ovlp = nullptr;
                sm->intermediate_descs[0].push_back(d);
            }
        }
    }

    /* --- Receiver role --- */
    if (g->my_color == recv_color) {
        int my_ridx = -1;
        for (int i = 0; i < R; i++)
            if (recvers[i] == my_rank) { my_ridx = i; break; }
        int my_rg = my_ridx / rgrp_size;

        for (int si = 0; si < S; si++) {
            int pc = grid_overlap_count(all_grids, senders[si], my_rank);
            if (pc == 0) continue;
            int sg   = si / sgrp_size;
            int slot = sg * Gr + my_rg;

            gtc_mstage_desc d = {};
            d.payload_count = pc;
            d.chain_len = 3;
            d.chain[0] = senders[si];
            d.chain[1] = fwd_ranks[slot];
            d.chain[2] = my_rank;
            d.ovlp = nullptr;
            sm->intermediate_descs[1].push_back(d);
        }
    }

    DLOG(0, "fast_calc 2stage: S=%d R=%d Gs=%d Gr=%d fwd_descs=%d recv_descs=%d",
         S, R, Gs, Gr, (int)sm->intermediate_descs[0].size(), (int)sm->intermediate_descs[1].size());
}

void distribute_chain_descriptors_3stage_grouping_fast(gtc_trans_mstage* sm, gtc_grid* g, int sender_color, int recv_color)
{
    int world_size   = g->world_size;
    int my_rank      = g->my_rank;
    int* all_colors  = g->all_colors;
    int* all_grids = g->all_grids;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs1 = std::max(1, (int)ceil(cbrt((double)S)));
    int Gs2 = std::max(1, (int)ceil(cbrt((double)S)));
    int total_sender_subgroups   = Gs1 * Gs2;
    int sgrp_size                = (S + total_sender_subgroups - 1) / total_sender_subgroups;

    int Gr1 = std::max(1, (int)ceil(cbrt((double)R)));
    int Gr2 = std::max(1, (int)ceil(cbrt((double)R)));
    int total_receiver_subgroups = Gr1 * Gr2;
    int rgrp_size                = (R + total_receiver_subgroups - 1) / total_receiver_subgroups;

    int total_fwd1_slots = total_sender_subgroups * Gr1;
    int total_fwd2_slots = Gs1 * total_receiver_subgroups;

    std::vector<int> fwd1_ranks(total_fwd1_slots);
    std::vector<int> fwd2_ranks(total_fwd2_slots);
    for (int k = 0; k < total_fwd1_slots; k++)
        fwd1_ranks[k] = (int)((long long)k * world_size / total_fwd1_slots);
    for (int k = 0; k < total_fwd2_slots; k++)
        fwd2_ranks[k] = (int)((long long)k * world_size / total_fwd2_slots);

    sm->intermediate_descs.resize(3);

    /* Pre-count matching slots for reserve() */
    int my_fwd1_slots = 0, my_fwd2_slots = 0;
    for (int k = 0; k < total_fwd1_slots; k++)
        if (fwd1_ranks[k] == my_rank) my_fwd1_slots++;
    for (int k = 0; k < total_fwd2_slots; k++)
        if (fwd2_ranks[k] == my_rank) my_fwd2_slots++;

    sm->intermediate_descs[0].reserve(my_fwd1_slots * sgrp_size * Gr2 * rgrp_size);
    sm->intermediate_descs[1].reserve(my_fwd2_slots * Gs2 * sgrp_size * rgrp_size);
    if (g->my_color == recv_color)
        sm->intermediate_descs[2].reserve(S);

    /* --- Fwd1 role: I appear in fwd1_ranks[] --- */
    for (int k = 0; k < total_fwd1_slots; k++) {
        if (fwd1_ranks[k] != my_rank) continue;
        int sg  = k / Gr1;   /* sender sub-group */
        int rsg = k % Gr1;   /* receiver super-group */
        int ssg = sg / Gs2;  /* sender super-group (for fwd2 lookup) */

        int s_start = sg * sgrp_size;
        int s_end   = std::min(s_start + sgrp_size, S);
        int rsub_start = rsg * Gr2;
        int rsub_end   = std::min(rsub_start + Gr2, total_receiver_subgroups);

        for (int si = s_start; si < s_end; si++) {
            for (int rsi = rsub_start; rsi < rsub_end; rsi++) {
                int r_start = rsi * rgrp_size;
                int r_end   = std::min(r_start + rgrp_size, R);
                int fwd2_slot = ssg * total_receiver_subgroups + rsi;
                for (int ri = r_start; ri < r_end; ri++) {
                    int pc = grid_overlap_count(all_grids, senders[si], recvers[ri]);
                    if (pc == 0) continue;
                    gtc_mstage_desc d = {};
                    d.payload_count = pc;
                    d.chain_len = 4;
                    d.chain[0] = senders[si];
                    d.chain[1] = my_rank;
                    d.chain[2] = fwd2_ranks[fwd2_slot];
                    d.chain[3] = recvers[ri];
                    d.ovlp = nullptr;
                    sm->intermediate_descs[0].push_back(d);
                }
            }
        }
    }

    /* --- Fwd2 role: I appear in fwd2_ranks[] --- */
    for (int k = 0; k < total_fwd2_slots; k++) {
        if (fwd2_ranks[k] != my_rank) continue;
        int ssg  = k / total_receiver_subgroups;   /* sender super-group */
        int grsl = k % total_receiver_subgroups;   /* receiver sub-group */
        int rsg  = grsl / Gr2;                     /* receiver super-group (for fwd1 lookup) */

        int sg_start = ssg * Gs2;
        int sg_end   = std::min(sg_start + Gs2, total_sender_subgroups);
        int r_start  = grsl * rgrp_size;
        int r_end    = std::min(r_start + rgrp_size, R);

        for (int sg = sg_start; sg < sg_end; sg++) {
            int s_start = sg * sgrp_size;
            int s_end   = std::min(s_start + sgrp_size, S);
            int fwd1_slot = sg * Gr1 + rsg;
            for (int si = s_start; si < s_end; si++) {
                for (int ri = r_start; ri < r_end; ri++) {
                    int pc = grid_overlap_count(all_grids, senders[si], recvers[ri]);
                    if (pc == 0) continue;
                    gtc_mstage_desc d = {};
                    d.payload_count = pc;
                    d.chain_len = 4;
                    d.chain[0] = senders[si];
                    d.chain[1] = fwd1_ranks[fwd1_slot];
                    d.chain[2] = my_rank;
                    d.chain[3] = recvers[ri];
                    d.ovlp = nullptr;
                    sm->intermediate_descs[1].push_back(d);
                }
            }
        }
    }

    /* --- Receiver role --- */
    if (g->my_color == recv_color) {
        int my_ridx = -1;
        for (int i = 0; i < R; i++)
            if (recvers[i] == my_rank) { my_ridx = i; break; }
        int my_grsl = my_ridx / rgrp_size;
        int my_rsg  = my_grsl / Gr2;

        for (int si = 0; si < S; si++) {
            int pc = grid_overlap_count(all_grids, senders[si], my_rank);
            if (pc == 0) continue;
            int gssl = si / sgrp_size;
            int ssg  = gssl / Gs2;
            int fwd1_slot = gssl * Gr1 + my_rsg;
            int fwd2_slot = ssg * total_receiver_subgroups + my_grsl;

            gtc_mstage_desc d = {};
            d.payload_count = pc;
            d.chain_len = 4;
            d.chain[0] = senders[si];
            d.chain[1] = fwd1_ranks[fwd1_slot];
            d.chain[2] = fwd2_ranks[fwd2_slot];
            d.chain[3] = my_rank;
            d.ovlp = nullptr;
            sm->intermediate_descs[2].push_back(d);
        }
    }

    DLOG(0, "fast_calc 3stage: S=%d R=%d fwd1_descs=%d fwd2_descs=%d recv_descs=%d",
         S, R, (int)sm->intermediate_descs[0].size(), (int)sm->intermediate_descs[1].size(),
         (int)sm->intermediate_descs[2].size());
}

void build_chain_actions(gtc_trans* t)
{
    MPI_Comm comm = t->grid->comm;
    int world_rank;
    MPI_Comm_rank(comm, &world_rank);
    gtc_trans_mstage* sm = t->sm;
    gtc_grid* g          = t->grid;
    bool is_sender       = (g->my_color == t->sender_color);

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
            act.src_rank          = c.hop(0);
            act.dst_rank          = c.hop(c.chain_len - 1);
            act.type              = PACK_SEND;
            act.pack_send.ovlp    = c.ovlp;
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
                act.src_rank          = src_rank;
                act.dst_rank          = dst_rank;

                if (is_intermediate) {
                    act.type              = FWD_RECV;
                    act.fwd_recv.fwd_buf_idx = fwd_idx;
                } else {
                    act.type              = RECV_UNPACK;
                    act.recv_unpack.ovlp  = nullptr;
                    for (int j = 0; j < g->num_overlaps; j++) {
                        if (g->overlaps[j].rank == src_rank) {
                            act.recv_unpack.ovlp = &g->overlaps[j];
                            break;
                        }
                    }
                    if (!act.recv_unpack.ovlp) {
                        fprintf(stdout, "rank %d: mstage receiver cannot find overlap for src_rank %d\n", world_rank, src_rank);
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
                act.src_rank          = src_rank;
                act.dst_rank          = dst_rank;
                act.type              = FWD_SEND;
                act.fwd_send.fwd_buf_idx = fwd_idx;
                sm->stages[h + 1].sends.push_back(act);

                sm->fwd_sizes.push_back(payload);
                next_fwd_idx++;
            }
        }
    }

#if GTC_DEBUG
    {
        double dt = MPI_Wtime() - t3;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase3 build_act | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
#endif
    double t3sort = MPI_Wtime();
    auto action_cmp = [](const gtc_mstage_action& a, const gtc_mstage_action& b) {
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

        for (int i = 0; i < (int)st.sends.size(); ) {
            int j = i;
            while (j < (int)st.sends.size() && st.sends[j].peer_rank == st.sends[i].peer_rank) j++;
            gtc_mstage_peer_group pg;
            pg.peer_rank = st.sends[i].peer_rank;
            pg.buf_offset = st.send_buf_offsets[i];
            pg.total_count = 0;
            for (int k = i; k < j; k++) pg.total_count += st.sends[k].payload_count;
            st.send_peers.push_back(pg);
            i = j;
        }

        for (int i = 0; i < (int)st.recvs.size(); ) {
            int j = i;
            while (j < (int)st.recvs.size() && st.recvs[j].peer_rank == st.recvs[i].peer_rank) j++;
            gtc_mstage_peer_group pg;
            pg.peer_rank = st.recvs[i].peer_rank;
            pg.buf_offset = st.recv_buf_offsets[i];
            pg.total_count = 0;
            for (int k = i; k < j; k++) pg.total_count += st.recvs[k].payload_count;
            st.recv_peers.push_back(pg);
            i = j;
        }
    }
#if GTC_DEBUG
    {
        double dt = MPI_Wtime() - t3sort;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase3 sort+offs | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
#endif
#if GTC_DEBUG
    {
        constexpr double TO_MB = 1.0 / (1024.0 * 1024.0);
        size_t send_bytes = 0, recv_bytes = 0, fwd_bytes = 0;
        for (int s = 0; s < sm->num_stages; s++) {
            send_bytes += sm->stages[s].total_send_size * sizeof(double);
            recv_bytes += sm->stages[s].total_recv_size * sizeof(double);
        }
        for (int i = 0; i < (int)sm->fwd_sizes.size(); i++) fwd_bytes += sm->fwd_sizes[i] * sizeof(double);
        double total_mb = (send_bytes + fwd_bytes + recv_bytes) * TO_MB;
        double vals[4] = { total_mb, send_bytes * TO_MB, fwd_bytes * TO_MB, recv_bytes * TO_MB };
        mys_aggregate_t aggs[4];
        mys_aggregate_analysis_array(4, vals, aggs);
        DLOG(0, "mstage buf_sizes        | total    MB | self %6.2f | avg %6.2f | min %6.2f (%6d) | max %6.2f (%6d)",
             aggs[0].self, aggs[0].avg, aggs[0].min, aggs[0].loc_min, aggs[0].max, aggs[0].loc_max);
        DLOG(0, "  send_buf MB           | self %6.2f | avg %6.2f | min %6.2f (%6d) | max %6.2f (%6d)",
             aggs[1].self, aggs[1].avg, aggs[1].min, aggs[1].loc_min, aggs[1].max, aggs[1].loc_max);
        DLOG(0, "  fwd_buf  MB           | self %6.2f | avg %6.2f | min %6.2f (%6d) | max %6.2f (%6d)",
             aggs[2].self, aggs[2].avg, aggs[2].min, aggs[2].loc_min, aggs[2].max, aggs[2].loc_max);
        DLOG(0, "  recv_buf MB           | self %6.2f | avg %6.2f | min %6.2f (%6d) | max %6.2f (%6d)",
             aggs[3].self, aggs[3].avg, aggs[3].min, aggs[3].loc_min, aggs[3].max, aggs[3].loc_max);
        for (int s = 0; s < sm->num_stages; s++) {
            const auto& st = sm->stages[s];
            DLOG(0, "  stage %d: send_actions=%d send_peers=%d recv_actions=%d recv_peers=%d max_reqs=%d",
                 s, (int)st.sends.size(), (int)st.send_peers.size(), (int)st.recvs.size(), (int)st.recv_peers.size(),
                 (int)st.send_peers.size() + (int)st.recv_peers.size());
        }
    }
#endif
    /* ============================================================ */
    /* Phase 5: Verify all peers have chains (sender only)          */
    /* ============================================================ */
    double t5 = MPI_Wtime();
    if (is_sender) {
        for (int i = 0; i < g->num_overlaps; i++) {
            bool found = false;
            for (const auto& chain : sm->setup_descs) {
                if (chain.ovlp == &g->overlaps[i]) { found = true; break; }
            }
            if (!found) {
                fprintf(stdout, "rank %d: mstage overlap %d (rank %d) has no chain assigned\n", world_rank, i, g->overlaps[i].rank);
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
    }
#if GTC_DEBUG
    {
        double dt = MPI_Wtime() - t5;
        mys_aggregate_t agg = mys_aggregate_analysis(dt);
        DLOG(0, "mstage Phase5 verify    | self %6.3f | avg %6.3f | min %6.3f (%6d) | max %6.3f (%6d)",
             agg.self, agg.avg, agg.min, agg.loc_min, agg.max, agg.loc_max);
    }
#endif
}

void allocate_buffers(gtc_trans_mstage* sm)
{
    if (!sm->send_bufs.empty()) return;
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
        int n = (int)sm->stages[s].send_peers.size() + (int)sm->stages[s].recv_peers.size();
        if (n > max_reqs) max_reqs = n;
    }
    sm->reqs_buf.resize(max_reqs);
}

void deallocate_buffers(gtc_trans_mstage* sm)
{
    for (auto p : sm->send_bufs) free(p);
    for (auto p : sm->recv_bufs) free(p);
    for (auto p : sm->fwd_bufs) free(p);
    sm->send_bufs.clear();
    sm->recv_bufs.clear();
    sm->fwd_bufs.clear();
    sm->reqs_buf.clear();
}
