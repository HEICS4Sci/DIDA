#pragma once

#include <mpi.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gtc_grid gtc_grid;
typedef struct gtc_trans gtc_trans;

/* ---- Grid ---- */
gtc_grid *gtc_grid_create(MPI_Comm comm, int my_color, int peer_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed);
gtc_grid *gtc_grid_create_f(int fcomm, int my_color, int peer_color,
                          int xst, int xed, int yst, int yed,
                          int zst, int zed, int wst, int wed);
void gtc_grid_destroy(gtc_grid *grid);
int  gtc_grid_num_peers(gtc_grid *grid);
int  gtc_grid_peer_rank(gtc_grid *grid, int peer_idx);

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
void gtc_trans_2stage_set_style(gtc_trans *t, int style);
void gtc_trans_mstage_set_style(gtc_trans *t, int style);
/* mstage: chain = [src_rank, hop1, ..., hopN, dst_rank], chain_len >= 2.
   Called only by the sender rank (chain[0] must be the caller's rank). */
void gtc_trans_mstage_set_peer_chain(gtc_trans *t, const int *chain, int chain_len);
void gtc_trans_run_f32(gtc_trans *transfer, float   *data, const char *data_layout);
void gtc_trans_run_f64(gtc_trans *transfer, double  *data, const char *data_layout);
void gtc_trans_run_i32(gtc_trans *transfer, int32_t *data, const char *data_layout);
void gtc_trans_run_i64(gtc_trans *transfer, int64_t *data, const char *data_layout);

#ifdef __cplusplus
}
#endif
