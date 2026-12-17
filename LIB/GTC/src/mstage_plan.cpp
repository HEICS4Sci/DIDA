/* One rank's view of both exchange plans, built from a grid table without MPI.
 * The routing itself is the shared core in src/mstage_route.cpp, so the chains,
 * descriptors and action tables are those the MPI transport would build from an
 * Allgather of the same table. */

#include "gtc_plan.h"

#include <cstring>

void gtc_plan_clear(gtc_plan *plan)
{
    if (plan->n2d) {
        if (plan->n2d->buf) deallocate_buffers(plan->n2d);
        gtc_trans_mstage_destroy(plan->n2d);
    }
    if (plan->d2n) {
        if (plan->d2n->buf) deallocate_buffers(plan->d2n);
        gtc_trans_mstage_destroy(plan->d2n);
    }
    if (plan->grid) gtc_grid_destroy(plan->grid);
    *plan = gtc_plan();
}

int gtc_plan_build(gtc_plan *plan, const int *colors, const int *grids, int world_size,
                   int my_rank, int da_procs, int nn_procs, int da_color, int nn_color,
                   int elem_size)
{
    gtc_plan_clear(plan);
    if (world_size < 1 || my_rank < 0 || my_rank >= world_size ||
        da_procs < 1 || nn_procs < 1 || da_procs + nn_procs != world_size ||
        (elem_size != 4 && elem_size != 8) || !colors || !grids)
        return GTC_FE_E_ARG;
    for (int i = 0; i < world_size; i++) {
        if (colors[i] != (i < da_procs ? da_color : nn_color)) return GTC_FE_E_ARG;
    }

    std::vector<int> table((size_t)world_size * 9, 0);
    for (int i = 0; i < world_size; i++) {
        table[(size_t)i * 9] = colors[i];
        for (int d = 0; d < 8; d++) table[(size_t)i * 9 + 1 + d] = grids[(size_t)i * 8 + d];
    }

    plan->world_size = world_size;
    plan->my_rank   = my_rank;
    plan->da_procs  = da_procs;
    plan->nn_procs  = nn_procs;
    plan->da_color  = da_color;
    plan->nn_color  = nn_color;
    plan->elem_size = elem_size;

    gtc_grid *grid = (gtc_grid *)calloc(1, sizeof(gtc_grid));
    if (!grid) return GTC_FE_E_MEMORY;
    const int *box = &grids[(size_t)my_rank * 8];
    grid->my_color = colors[my_rank];
    grid->my_rank  = my_rank;
    grid->xst = box[0]; grid->xed = box[1];
    grid->yst = box[2]; grid->yed = box[3];
    grid->zst = box[4]; grid->zed = box[5];
    grid->wst = box[6]; grid->wed = box[7];
    grid->nx = grid->xed - grid->xst + 1;
    grid->ny = grid->yed - grid->yst + 1;
    grid->nz = grid->zed - grid->zst + 1;
    grid->nw = grid->wed - grid->wst + 1;
    gtc_grid_finish(grid, table.data(), world_size);
    plan->grid = grid;

    /* Same parameters as the MPI transport's "3stage+fastsetup+color:<da>" style. */
    plan->n2d = gtc_trans_mstage_create();
    plan->n2d->style_name       = "3stage+fastsetup+fe";
    plan->n2d->fwd_color        = da_color;
    plan->n2d->num_comm_windows = 1;
    plan->n2d->num_stages       = 3;
    gtc_mstage3_sender_chains(plan->n2d, grid, nn_color, da_color);
    gtc_mstage3_local_descs(plan->n2d, grid, nn_color, da_color);
    gtc_mstage_build_actions(plan->n2d, grid, grid->my_color == nn_color, my_rank);

    plan->d2n = gtc_trans_mstage_create();
    plan->d2n->style_name       = "3stage+fastsetup+fe";
    plan->d2n->fwd_color        = da_color;
    plan->d2n->num_comm_windows = 1;
    gtc_mstage_reverse(plan->d2n, plan->n2d, grid, da_color, nn_color);
    gtc_mstage_build_actions(plan->d2n, grid, grid->my_color == da_color, my_rank);
    return GTC_FE_OK;
}

void gtc_plan_edges(const gtc_plan &plan, std::vector<gtc_plan_edge> *rows)
{
    rows->clear();
    for (int p = 0; p < 2; p++) {
        const gtc_trans_mstage *sm = p == GTC_FE_PLAN_N2D ? plan.n2d : plan.d2n;
        for (int s = 0; s < sm->num_stages; s++) {
            const gtc_mstage_stage_info &st = sm->stages[s];
            for (const auto &act : st.sends)
                rows->push_back({p, s, 1, plan.my_rank, act.peer_rank, act.src_rank, act.dst_rank,
                                 act.payload_count});
            for (const auto &act : st.recvs)
                rows->push_back({p, s, 2, plan.my_rank, act.peer_rank, act.src_rank, act.dst_rank,
                                 act.payload_count});
        }
    }
}

void gtc_plan_volume(const gtc_plan &plan, int plan_id, long long *send_elems, long long *recv_elems)
{
    const gtc_trans_mstage *sm = plan_id == GTC_FE_PLAN_N2D ? plan.n2d : plan.d2n;
    long long send = 0, recv = 0;
    for (int s = 0; s < sm->num_stages; s++) {
        for (const auto &act : sm->stages[s].sends)
            if (act.type == PACK_SEND) send += act.payload_count;
        for (const auto &act : sm->stages[s].recvs)
            if (act.type == RECV_UNPACK) recv += act.payload_count;
    }
    *send_elems = send;
    *recv_elems = recv;
}

void gtc_plan_key_bytes(const gtc_plan &plan, long long *first_use, long long *steady,
                        long long *largest)
{
    /* fs_array_size: 24-byte header, one uint64 shape entry, then the payload. */
    const long long frame_header = 32;
    long long first = 0, both = 0, big = 0;
    for (int p = 0; p < 2; p++) {
        const gtc_trans_mstage *sm = p == GTC_FE_PLAN_N2D ? plan.n2d : plan.d2n;
        for (int s = 0; s < sm->num_stages; s++) {
            for (const auto &pg : sm->stages[s].send_peers) {
                if (pg.peer_rank == plan.my_rank || pg.total_count <= 0) continue;
                long long frame = frame_header + (long long)pg.total_count * plan.elem_size;
                first += frame;
                both  += 2 * frame;
                if (frame > big) big = frame;
            }
        }
    }
    *first_use = first;
    *steady    = both;
    *largest   = big;
}

int gtc_plan_allocate(gtc_plan *plan)
{
    const long long line = GTC_CACHELINE_SIZE;
    for (int p = 0; p < 2; p++) {
        gtc_trans_mstage *sm = p == GTC_FE_PLAN_N2D ? plan->n2d : plan->d2n;
        if (!sm || sm->buf) continue;
        long long total = 0;
        for (int s = 0; s < sm->num_stages; s++) {
            total += MYS_ALIGN_UP((long long)sm->stages[s].total_send_size * plan->elem_size, line);
            total += MYS_ALIGN_UP((long long)sm->stages[s].total_recv_size * plan->elem_size, line);
        }
        for (size_t i = 0; i < sm->fwd_sizes.size(); i++)
            total += MYS_ALIGN_UP((long long)sm->fwd_sizes[i] * plan->elem_size, line);
        sm->use_persistent_buffer = false;
        allocate_buffers(sm, (size_t)plan->elem_size);
        if (total > 0 && !sm->buf) return GTC_FE_E_MEMORY;
        if (total > 0) memset(sm->buf, 0, (size_t)total);
    }
    return GTC_FE_OK;
}

void gtc_plan_release(gtc_plan *plan)
{
    for (int p = 0; p < 2; p++) {
        gtc_trans_mstage *sm = p == GTC_FE_PLAN_N2D ? plan->n2d : plan->d2n;
        if (sm && sm->buf) deallocate_buffers(sm);
    }
}
