#include "internal.h"
#include <algorithm>

#ifndef GTC_INIT_TIMING
#define GTC_INIT_TIMING 1
#endif

using std::max;
using std::min;

gtc_grid *gtc_grid_create(MPI_Comm comm, int my_color, int peer_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed) {
#if GTC_INIT_TIMING
    double t_grid_start = MPI_Wtime();
#endif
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
    grid->peer_color = peer_color;

    const int GATHER_SIZE = 9;
    int my_data[GATHER_SIZE] = { my_color, xst, xed, yst, yed, zst, zed, wst, wed };
    int *all_data = (int *)malloc(world_size * GATHER_SIZE * sizeof(int));
#if GTC_INIT_TIMING
    double t_ag0 = MPI_Wtime();
#endif
    MPI_Allgather(my_data, GATHER_SIZE, MPI_INT,
                  all_data, GATHER_SIZE, MPI_INT, comm);
#if GTC_INIT_TIMING
    double t_ag1 = MPI_Wtime();
#endif

    int cnt = 0;
    for (int i = 0; i < world_size; i++) {
        int base = i * GATHER_SIZE;
        int p_color = all_data[base + 0];
        if (p_color != peer_color) continue;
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
    grid->num_peers = cnt;

    grid->peers = (gtc_peer *)malloc(cnt * sizeof(gtc_peer));
    cnt = 0;
    for (int i = 0; i < world_size; i++) {
        int base = i * GATHER_SIZE;
        int p_color = all_data[base + 0];
        if (p_color != peer_color) continue;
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
            gtc_peer *p = &grid->peers[cnt];
            p->peer_rank    = i;
            p->peer_color   = p_color;
            p->overlap_xst  = max(xst, p_xst);
            p->overlap_xed  = min(xed, p_xed);
            p->overlap_yst  = max(yst, p_yst);
            p->overlap_yed  = min(yed, p_yed);
            p->overlap_zst  = max(zst, p_zst);
            p->overlap_zed  = min(zed, p_zed);
            p->overlap_wst  = max(wst, p_wst);
            p->overlap_wed  = min(wed, p_wed);
            cnt++;
        }
    }

    grid->world_size = world_size;
    grid->all_colors = (int *)malloc(world_size * sizeof(int));
    for (int i = 0; i < world_size; i++)
        grid->all_colors[i] = all_data[i * GATHER_SIZE + 0];

    free(all_data);
#if GTC_INIT_TIMING
    double t_grid_end = MPI_Wtime();
    if (world_rank == 0) {
        fprintf(stdout, "[GTC INIT] grid_create: allgather=%.3fs peers=%.3fs total=%.3fs num_peers=%d world_size=%d\n",
                t_ag1 - t_ag0, t_grid_end - t_ag1, t_grid_end - t_grid_start, grid->num_peers, world_size);
        fflush(stdout);
    }
#endif
    return grid;
}

gtc_grid *gtc_grid_create_f(int fcomm, int my_color, int peer_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed) {
    MPI_Comm comm = MPI_Comm_f2c(fcomm);
    return gtc_grid_create(comm, my_color, peer_color,
                           xst, xed, yst, yed,
                           zst, zed, wst, wed);
}

int gtc_grid_num_peers(gtc_grid *grid) {
    return grid->num_peers;
}

int gtc_grid_peer_rank(gtc_grid *grid, int peer_idx) {
    return grid->peers[peer_idx].peer_rank;
}

void gtc_grid_destroy(gtc_grid *grid) {
    if (!grid) return;
    free(grid->all_colors);
    free(grid->peers);
    free(grid);
}
