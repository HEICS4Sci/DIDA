#include "grid.h"
#include <algorithm>

using std::max;
using std::min;

gtc_grid *gtc_grid_create(MPI_Comm comm, int my_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed) {
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);

    gtc_grid *grid = (gtc_grid *)calloc(1, sizeof(gtc_grid));
    grid->comm      = comm;
    grid->my_color  = my_color;
    grid->my_rank   = world_rank;
    grid->xst       = xst;
    grid->xed       = xed;
    grid->yst       = yst;
    grid->yed       = yed;
    grid->zst       = zst;
    grid->zed       = zed;
    grid->wst       = wst;
    grid->wed       = wed;
    grid->nx        = xed - xst + 1;
    grid->ny        = yed - yst + 1;
    grid->nz        = zed - zst + 1;
    grid->nw        = wed - wst + 1;

    const int GATHER_SIZE = 9;
    int my_data[GATHER_SIZE] = { my_color, xst, xed, yst, yed, zst, zed, wst, wed };
    int *all_data = (int *)malloc(world_size * GATHER_SIZE * sizeof(int));
    MPI_Allgather(my_data, GATHER_SIZE, MPI_INT,
                  all_data, GATHER_SIZE, MPI_INT, comm);

    gtc_grid_finish(grid, all_data, world_size);

    free(all_data);
    return grid;
}

/* MPI-free part of gtc_grid_create: the overlap list against the other color
 * plus the all_colors / all_grids tables. all_data holds world_size rows of
 * {color, xst, xed, yst, yed, zst, zed, wst, wed}; the FusionEngine transport
 * (src/trans_fe.cpp) calls it with a table read from the data plane. */
void gtc_grid_finish(gtc_grid *grid, const int *all_data, int world_size)
{
    const int GATHER_SIZE = 9;
    int my_color = grid->my_color;
    int xst = grid->xst, xed = grid->xed;
    int yst = grid->yst, yed = grid->yed;
    int zst = grid->zst, zed = grid->zed;
    int wst = grid->wst, wed = grid->wed;

    int cnt = 0;
    for (int i = 0; i < world_size; i++) {
        int base = i * GATHER_SIZE;
        int p_color = all_data[base + 0];
        if (p_color == my_color) continue;
        int p_xst = all_data[base + 1];
        int p_xed = all_data[base + 2];
        int p_yst = all_data[base + 3];
        int p_yed = all_data[base + 4];
        int p_zst = all_data[base + 5];
        int p_zed = all_data[base + 6];
        int p_wst = all_data[base + 7];
        int p_wed = all_data[base + 8];
        if (xst <= p_xed && xed >= p_xst &&
            yst <= p_yed && yed >= p_yst &&
            zst <= p_zed && zed >= p_zst &&
            wst <= p_wed && wed >= p_wst) {
            cnt++;
        }
    }
    grid->num_overlaps = cnt;

    grid->overlaps = (gtc_grid_overlap *)malloc(cnt * sizeof(gtc_grid_overlap));
    cnt = 0;
    for (int i = 0; i < world_size; i++) {
        int base = i * GATHER_SIZE;
        int p_color = all_data[base + 0];
        if (p_color == my_color) continue;
        int p_xst = all_data[base + 1];
        int p_xed = all_data[base + 2];
        int p_yst = all_data[base + 3];
        int p_yed = all_data[base + 4];
        int p_zst = all_data[base + 5];
        int p_zed = all_data[base + 6];
        int p_wst = all_data[base + 7];
        int p_wed = all_data[base + 8];
        if (xst <= p_xed && xed >= p_xst &&
            yst <= p_yed && yed >= p_yst &&
            zst <= p_zed && zed >= p_zst &&
            wst <= p_wed && wed >= p_wst) {
            gtc_grid_overlap *p = &grid->overlaps[cnt];
            p->rank   = i;
            p->color  = p_color;
            p->xst    = max(xst, p_xst);
            p->xed    = min(xed, p_xed);
            p->yst    = max(yst, p_yst);
            p->yed    = min(yed, p_yed);
            p->zst    = max(zst, p_zst);
            p->zed    = min(zed, p_zed);
            p->wst    = max(wst, p_wst);
            p->wed    = min(wed, p_wed);
            p->count  = (p->xed - p->xst + 1)
                      * (p->yed - p->yst + 1)
                      * (p->zed - p->zst + 1)
                      * (p->wed - p->wst + 1);
            cnt++;
        }
    }

    grid->world_size = world_size;
    grid->all_colors = (int *)malloc(world_size * sizeof(int));
    for (int i = 0; i < world_size; i++)
        grid->all_colors[i] = all_data[i * GATHER_SIZE + 0];

    grid->all_grids = (int *)malloc(world_size * 8 * sizeof(int));
    for (int i = 0; i < world_size; i++)
        memcpy(&grid->all_grids[i * 8], &all_data[i * GATHER_SIZE + 1], 8 * sizeof(int));
}

gtc_grid *gtc_grid_create_f(int fcomm, int my_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed) {
    MPI_Comm comm = MPI_Comm_f2c(fcomm);
    return gtc_grid_create(comm, my_color,
                           xst, xed, yst, yed,
                           zst, zed, wst, wed);
}

int gtc_grid_num_overlaps(gtc_grid *grid) {
    return grid->num_overlaps;
}

int gtc_grid_overlap_rank(gtc_grid *grid, int idx) {
    return grid->overlaps[idx].rank;
}

void gtc_grid_destroy(gtc_grid *grid) {
    if (!grid) return;
    free(grid->all_colors);
    free(grid->all_grids);
    free(grid->overlaps);
    free(grid);
}
