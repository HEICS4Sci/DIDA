#pragma once
/* One rank's view of the two exchange plans, rebuilt without MPI from a grid
 * table. Shared by the FusionEngine transport (src/trans_fe.cpp) and by the
 * route check (LIB/GTC/tests/fe_route_check.cpp). */

#include <vector>

#include "gtc_fe.h"
#include "trans_mstage.h"

struct gtc_plan {
    int world_size = 0;
    int my_rank = 0;              /* logical rank: DA i -> i, NN j -> D + j */
    int da_procs = 0, nn_procs = 0;
    int da_color = 0, nn_color = 0;
    int elem_size = 0;            /* 4 or 8 */
    gtc_grid *grid = nullptr;     /* calloc'd by gtc_plan_build, freed by gtc_plan_clear */
    gtc_trans_mstage *n2d = nullptr;  /* NN -> DA, sender color nn_color */
    gtc_trans_mstage *d2n = nullptr;  /* DA -> NN, the same chains reversed */
};

/* One action of one rank. dir 1 = write key data/<plan>/<stage>/<me>/<peer>/0,
 * dir 2 = consume data/<plan>/<stage>/<peer>/<me>/0. src and dst are the first
 * and last rank of the chain. Rows come in action-table order: sorted by
 * (peer, src, dst) inside a (plan, stage), which is also the buffer layout the
 * two ends of an edge have to agree on. */
struct gtc_plan_edge {
    int plan, stage, dir, me, peer, src, dst, count;
};

void gtc_plan_clear(gtc_plan *plan);

/* Returns GTC_FE_OK or a GTC_FE_E_* code. colors: world_size entries, grids:
 * world_size boxes {xst, xed, yst, yed, zst, zed, wst, wed}. */
int gtc_plan_build(gtc_plan *plan, const int *colors, const int *grids, int world_size,
                   int my_rank, int da_procs, int nn_procs, int da_color, int nn_color,
                   int elem_size);

void gtc_plan_edges(const gtc_plan &plan, std::vector<gtc_plan_edge> *rows);

/* Elements this rank packs from / unpacks into its own field in one run. */
void gtc_plan_volume(const gtc_plan &plan, int plan_id, long long *send_elems, long long *recv_elems);

/* Bytes of the keys this rank is the first writer of: what the first write of
 * each key needs on its node (one slot), the steady state once every key owns
 * both slots, and the largest single frame. Edges to itself move by memcpy and
 * own no key. */
void gtc_plan_key_bytes(const gtc_plan &plan, long long *first_use, long long *steady,
                        long long *largest);

/* Send/recv/forward buffer block of both plans (the MPI transport's ondemand
 * layout), zero-filled once so that no run pays for first-touch. */
int gtc_plan_allocate(gtc_plan *plan);
void gtc_plan_release(gtc_plan *plan);
