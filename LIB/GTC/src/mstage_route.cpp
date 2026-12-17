/* MPI-independent routing cores of the default 3stage grouping.
 *
 * The bodies were moved here from src/trans_mstage.cpp so that the FusionEngine
 * transport (src/trans_fe.cpp) rebuilds byte-identical chains, descriptors and
 * action tables from the same all_colors / all_grids tables. The MPI transport
 * calls these cores through thin wrappers that only add its DLOG lines and debug
 * collectives; LIB/GTC/tests/fe_route_check.cpp compares both views rank by rank.
 *
 * Rank numbers are whatever the caller put into gtc_grid::my_rank and
 * all_colors; neither this file nor the cores assume MPI_COMM_WORLD. */

#include "trans_mstage.h"

gtc_mstage3_params gtc_mstage3_grouping(const int *all_colors, int world_size,
                                        int sender_color, int recv_color, int fwd_color)
{
    gtc_mstage3_params p = {};
    p.S = 0;
    p.R = 0;
    p.pool_size = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) p.S++;
        if (all_colors[i] == recv_color)   p.R++;
        if (fwd_color < 0 || all_colors[i] == fwd_color) p.pool_size++;
    }
    p.Gs1 = std::max(1, (int)ceil(cbrt((double)p.S)));
    p.Gs2 = std::max(1, (int)ceil(cbrt((double)p.S)));
    p.total_sender_subgroups = p.Gs1 * p.Gs2;
    p.sgrp_size              = (p.S + p.total_sender_subgroups - 1) / p.total_sender_subgroups;

    p.Gr1 = std::max(1, (int)ceil(cbrt((double)p.R)));
    p.Gr2 = std::max(1, (int)ceil(cbrt((double)p.R)));
    p.total_receiver_subgroups = p.Gr1 * p.Gr2;
    p.rgrp_size                = (p.R + p.total_receiver_subgroups - 1) / p.total_receiver_subgroups;

    p.fwd1_slots = p.total_sender_subgroups * p.Gr1;
    p.fwd2_slots = p.Gs1 * p.total_receiver_subgroups;
    return p;
}

std::vector<int> gtc_mstage_fwd_ranks(const int *all_colors, int world_size,
                                      int pool_color, int num_fwds)
{
    std::vector<int> fwd_pool;
    if (pool_color < 0) {
        fwd_pool.resize(world_size);
        for (int i = 0; i < world_size; i++) fwd_pool[i] = i;
    } else {
        for (int i = 0; i < world_size; i++)
            if (all_colors[i] == pool_color) fwd_pool.push_back(i);
    }
    int pool_size = (int)fwd_pool.size();
    assert(pool_size > 0 && "No ranks found with specified pool_color");
    std::vector<int> result(num_fwds);
    for (int k = 0; k < num_fwds; k++)
        result[k] = fwd_pool[(int)((long long)k * pool_size / num_fwds)];
    return result;
}

int gtc_mstage_overlap_count(const int *all_grids, int rank_a, int rank_b)
{
    const int *ea = &all_grids[rank_a * 8];
    const int *eb = &all_grids[rank_b * 8];
    int count = 1;
    for (int d = 0; d < 4; d++) {
        int lo = std::max(ea[d * 2], eb[d * 2]);
        int hi = std::min(ea[d * 2 + 1], eb[d * 2 + 1]);
        if (hi < lo) return 0;
        count *= (hi - lo + 1);
    }
    return count;
}

/*
 * Sender -> fwd1 -> fwd2 -> receiver (chain_len = 4). Sender ranks only.
 *
 * Uses cbrt-based decomposition so every stage has fan-in/fan-out ~ cbrt(N):
 *   - Senders:   Gs1 super-groups x Gs2 sub-groups, each sub-group ~ cbrt(S) members
 *   - Receivers: Gr1 super-groups x Gr2 sub-groups, each sub-group ~ cbrt(R) members
 *   - fwd1 indexed by (sender_sub_group, receiver_super_group)
 *   - fwd2 indexed by (sender_super_group, receiver_sub_group)
 */
void gtc_mstage3_sender_chains(gtc_trans_mstage *sm, const gtc_grid *g,
                               int sender_color, int recv_color)
{
    if (g->my_color != sender_color) return;
    int world_size  = g->world_size;
    const int *all_colors = g->all_colors;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    gtc_mstage3_params p = gtc_mstage3_grouping(all_colors, world_size, sender_color, recv_color,
                                                sm->fwd_color);

    std::vector<int> fwd1_ranks = gtc_mstage_fwd_ranks(all_colors, world_size, sm->fwd_color, p.fwd1_slots);
    std::vector<int> fwd2_ranks = gtc_mstage_fwd_ranks(all_colors, world_size, sm->fwd_color, p.fwd2_slots);

    int my_sidx = -1;
    for (int i = 0; i < p.S; i++)
        if (senders[i] == g->my_rank) { my_sidx = i; break; }
    int my_gssl = my_sidx / p.sgrp_size;   // global sender sub-group index
    int my_ssg  = my_gssl / p.Gs2;          // sender super-group index

    for (int i = 0; i < g->num_overlaps; i++) {
        int ridx = -1;
        for (int j = 0; j < p.R; j++)
            if (recvers[j] == g->overlaps[i].rank) { ridx = j; break; }
        int grsl = ridx / p.rgrp_size;     // global receiver sub-group index
        int rsg  = grsl / p.Gr2;            // receiver super-group index

        int fwd1_slot = my_gssl * p.Gr1 + rsg;
        int fwd2_slot = my_ssg * p.total_receiver_subgroups + grsl;
        assert(fwd1_slot >= 0 && fwd1_slot < p.fwd1_slots);
        assert(fwd2_slot >= 0 && fwd2_slot < p.fwd2_slots);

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

/* Every rank rebuilds the full-chain descriptors it takes part in, without any
 * descriptor communication: one pass per role (fwd1, fwd2, final receiver). */
void gtc_mstage3_local_descs(gtc_trans_mstage *sm, const gtc_grid *g,
                             int sender_color, int recv_color)
{
    int world_size   = g->world_size;
    int my_rank      = g->my_rank;
    const int *all_colors = g->all_colors;
    const int *all_grids = g->all_grids;

    std::vector<int> senders, recvers;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    gtc_mstage3_params p = gtc_mstage3_grouping(all_colors, world_size, sender_color, recv_color,
                                                sm->fwd_color);

    std::vector<int> fwd1_ranks = gtc_mstage_fwd_ranks(all_colors, world_size, sm->fwd_color, p.fwd1_slots);
    std::vector<int> fwd2_ranks = gtc_mstage_fwd_ranks(all_colors, world_size, sm->fwd_color, p.fwd2_slots);

    sm->intermediate_descs.resize(3);

    /* Pre-count matching slots for reserve() */
    int my_fwd1_slots = 0, my_fwd2_slots = 0;
    for (int k = 0; k < p.fwd1_slots; k++)
        if (fwd1_ranks[k] == my_rank) my_fwd1_slots++;
    for (int k = 0; k < p.fwd2_slots; k++)
        if (fwd2_ranks[k] == my_rank) my_fwd2_slots++;

    sm->intermediate_descs[0].reserve(my_fwd1_slots * p.sgrp_size * p.Gr2 * p.rgrp_size);
    sm->intermediate_descs[1].reserve(my_fwd2_slots * p.Gs2 * p.sgrp_size * p.rgrp_size);
    if (g->my_color == recv_color)
        sm->intermediate_descs[2].reserve(p.S);

    /* --- Fwd1 role: I appear in fwd1_ranks[] --- */
    for (int k = 0; k < p.fwd1_slots; k++) {
        if (fwd1_ranks[k] != my_rank) continue;
        int sg  = k / p.Gr1;   /* sender sub-group */
        int rsg = k % p.Gr1;   /* receiver super-group */
        int ssg = sg / p.Gs2;  /* sender super-group (for fwd2 lookup) */

        int s_start = sg * p.sgrp_size;
        int s_end   = std::min(s_start + p.sgrp_size, p.S);
        int rsub_start = rsg * p.Gr2;
        int rsub_end   = std::min(rsub_start + p.Gr2, p.total_receiver_subgroups);

        for (int si = s_start; si < s_end; si++) {
            for (int rsi = rsub_start; rsi < rsub_end; rsi++) {
                int r_start = rsi * p.rgrp_size;
                int r_end   = std::min(r_start + p.rgrp_size, p.R);
                int fwd2_slot = ssg * p.total_receiver_subgroups + rsi;
                for (int ri = r_start; ri < r_end; ri++) {
                    int pc = gtc_mstage_overlap_count(all_grids, senders[si], recvers[ri]);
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
    for (int k = 0; k < p.fwd2_slots; k++) {
        if (fwd2_ranks[k] != my_rank) continue;
        int ssg  = k / p.total_receiver_subgroups;   /* sender super-group */
        int grsl = k % p.total_receiver_subgroups;   /* receiver sub-group */
        int rsg  = grsl / p.Gr2;                     /* receiver super-group (for fwd1 lookup) */

        int sg_start = ssg * p.Gs2;
        int sg_end   = std::min(sg_start + p.Gs2, p.total_sender_subgroups);
        int r_start  = grsl * p.rgrp_size;
        int r_end    = std::min(r_start + p.rgrp_size, p.R);

        for (int sg = sg_start; sg < sg_end; sg++) {
            int s_start = sg * p.sgrp_size;
            int s_end   = std::min(s_start + p.sgrp_size, p.S);
            int fwd1_slot = sg * p.Gr1 + rsg;
            for (int si = s_start; si < s_end; si++) {
                for (int ri = r_start; ri < r_end; ri++) {
                    int pc = gtc_mstage_overlap_count(all_grids, senders[si], recvers[ri]);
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
        for (int i = 0; i < p.R; i++)
            if (recvers[i] == my_rank) { my_ridx = i; break; }
        int my_grsl = my_ridx / p.rgrp_size;
        int my_rsg  = my_grsl / p.Gr2;

        for (int si = 0; si < p.S; si++) {
            int pc = gtc_mstage_overlap_count(all_grids, senders[si], my_rank);
            if (pc == 0) continue;
            int gssl = si / p.sgrp_size;
            int ssg  = gssl / p.Gs2;
            int fwd1_slot = gssl * p.Gr1 + my_rsg;
            int fwd2_slot = ssg * p.total_receiver_subgroups + my_grsl;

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
}

void gtc_mstage_reverse(gtc_trans_mstage *rev, const gtc_trans_mstage *src, const gtc_grid *g,
                        int rev_sender_color, int src_sender_color)
{
    int N = src->num_stages;
    rev->num_stages = N;

    auto reverse_desc = [](const gtc_mstage_desc& d) -> gtc_mstage_desc {
        gtc_mstage_desc rd = {};
        rd.payload_count = d.payload_count;
        rd.chain_len = d.chain_len;
        for (int i = 0; i < d.chain_len; i++)
            rd.chain[i] = d.chain[d.chain_len - 1 - i];
        rd.ovlp = nullptr;
        return rd;
    };

    /* setup_descs: original receiver becomes new sender.
     * Source data: src->intermediate_descs[N-1] on ranks with rev sender color. */
    rev->setup_descs.clear();
    if (g->my_color == rev_sender_color) {
        rev->setup_descs.reserve(src->intermediate_descs[N - 1].size());
        for (const auto& d : src->intermediate_descs[N - 1]) {
            gtc_mstage_desc rd = reverse_desc(d);
            int dst_rank = rd.chain[rd.chain_len - 1];
            for (int j = 0; j < g->num_overlaps; j++) {
                if (g->overlaps[j].rank == dst_rank) { rd.ovlp = &g->overlaps[j]; break; }
            }
            if (!rd.ovlp) {
                fprintf(stderr, "rank %d: revert cannot find overlap for dst_rank %d\n", g->my_rank, dst_rank);
            }
            rev->setup_descs.push_back(rd);
        }
    }

    /* intermediate_descs: reverse and remap hop positions.
     * For h = 0..N-2: rev->intermediate_descs[h] <- reverse(src->intermediate_descs[N-2-h])
     * For h = N-1:     rev->intermediate_descs[N-1] <- reverse(src->setup_descs)  (original sender becomes new receiver) */
    rev->intermediate_descs.assign(N, std::vector<gtc_mstage_desc>());
    for (int h = 0; h < N - 1; h++) {
        const auto& sv = src->intermediate_descs[N - 2 - h];
        rev->intermediate_descs[h].reserve(sv.size());
        for (const auto& d : sv)
            rev->intermediate_descs[h].push_back(reverse_desc(d));
    }
    if (g->my_color == src_sender_color) {
        rev->intermediate_descs[N - 1].reserve(src->setup_descs.size());
        for (const auto& d : src->setup_descs)
            rev->intermediate_descs[N - 1].push_back(reverse_desc(d));
    }
}

void gtc_mstage_actions_build(gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank)
{
    sm->stages.assign(sm->num_stages, gtc_mstage_stage_info());
    for (auto& st : sm->stages) {
        st.total_send_size = 0;
        st.total_recv_size = 0;
    }
    sm->fwd_sizes.clear();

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
}

void gtc_mstage_actions_layout(gtc_trans_mstage *sm)
{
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
        st.send_buf_offsets.assign(st.sends.size(), 0);
        st.total_send_size = 0;
        for (int i = 0; i < (int)st.sends.size(); i++) {
            st.send_buf_offsets[i] = st.total_send_size;
            st.total_send_size += st.sends[i].payload_count;
        }
        st.recv_buf_offsets.assign(st.recvs.size(), 0);
        st.total_recv_size = 0;
        for (int i = 0; i < (int)st.recvs.size(); i++) {
            st.recv_buf_offsets[i] = st.total_recv_size;
            st.total_recv_size += st.recvs[i].payload_count;
        }

        st.send_peers.clear();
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

        st.recv_peers.clear();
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
}

void gtc_mstage_actions_verify(const gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank)
{
    /* Verify all peers have chains (sender only) */
    if (is_sender) {
        for (int i = 0; i < g->num_overlaps; i++) {
            bool found = false;
            for (const auto& chain : sm->setup_descs) {
                if (chain.ovlp == &g->overlaps[i]) { found = true; break; }
            }
            if (!found) {
                fprintf(stdout, "rank %d: mstage overlap %d (rank %d) has no chain assigned\n", world_rank, i, g->overlaps[i].rank);
            }
        }
    }
}

void gtc_mstage_build_actions(gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank)
{
    gtc_mstage_actions_build(sm, g, is_sender, world_rank);
    gtc_mstage_actions_layout(sm);
    gtc_mstage_actions_verify(sm, g, is_sender, world_rank);
}
