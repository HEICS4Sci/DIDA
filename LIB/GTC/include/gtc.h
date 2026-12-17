#pragma once

#include <mpi.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gtc_grid gtc_grid;
typedef struct gtc_trans gtc_trans;

/* ---- Grid ---- */
gtc_grid *gtc_grid_create(MPI_Comm comm, int my_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed);
gtc_grid *gtc_grid_create_f(int fcomm, int my_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed);
void gtc_grid_destroy(gtc_grid *grid);
int  gtc_grid_num_overlaps(gtc_grid *grid);
int  gtc_grid_overlap_rank(gtc_grid *grid, int idx);
/* MPI-free part of gtc_grid_create (src/grid.cpp): the overlap list against the
 * other color plus the all_colors / all_grids tables, from world_size rows of
 * {color, xst, xed, yst, yed, zst, zed, wst, wed}. grid must already carry
 * my_color, my_rank and the eight bounds. */
void gtc_grid_finish(gtc_grid *grid, const int *all_data, int world_size);

/* ---- Trans ---- */
/* mode: "naive", "2stage", or "mstage" */
/* data_layout: colon-separated dim names from innermost to outermost,
   e.g. "x:y:z:w" (The layout that GTC is using) or "w:z:y:x".
   Accepted dim names: x, y, z, w.
*/
gtc_trans *gtc_trans_create(gtc_grid *grid, const char *mode,
                                  int sender_color, int recv_color);
void gtc_trans_destroy(gtc_trans *transfer);
void gtc_trans_setup(gtc_trans *t);
void gtc_trans_setup_revert(gtc_trans *t, gtc_trans *t_src);
void gtc_trans_2stage_set_style(gtc_trans *t, int style);
void gtc_trans_mstage_set_style(gtc_trans *t, const char *style);
void gtc_trans_mstage_set_style_int(gtc_trans *t, int style); // old API
void gtc_trans_run_f32(gtc_trans *transfer, float   *data, const char *data_layout);
void gtc_trans_run_f64(gtc_trans *transfer, double  *data, const char *data_layout);
void gtc_trans_run_i8(gtc_trans *transfer, int8_t *data, const char *data_layout);
void gtc_trans_run_i16(gtc_trans *transfer, int16_t *data, const char *data_layout);
void gtc_trans_run_i32(gtc_trans *transfer, int32_t *data, const char *data_layout);
void gtc_trans_run_i64(gtc_trans *transfer, int64_t *data, const char *data_layout);

#ifdef __cplusplus
}
#endif
