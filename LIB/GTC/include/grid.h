#pragma once
#include "gtc.h"
#include "util.h"

struct gtc_grid_overlap {
    int rank;
    int color;
    int xst, xed;
    int yst, yed;
    int zst, zed;
    int wst, wed;
    int count;
};

struct gtc_grid {
    MPI_Comm comm;
    int my_color, my_rank;
    int world_size;
    int *all_colors;      /* all_colors[i] = color of rank i */
    int *all_grids;     /* all_grids[i*8+0..7] = {xst,xed,yst,yed,zst,zed,wst,wed} of rank i */
    int xst, xed, yst, yed;
    int zst, zed, wst, wed;
    int nx, ny, nz, nw;
    int num_overlaps;
    gtc_grid_overlap *overlaps;
};
