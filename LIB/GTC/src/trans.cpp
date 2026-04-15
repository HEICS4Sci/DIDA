#include "trans.h"
#include <cassert>

gtc_trans *gtc_trans_create(gtc_grid *grid, const char *mode,
                                  int sender_color, int recv_color) {
    gtc_trans *t = (gtc_trans *)calloc(1, sizeof(gtc_trans));
    t->mode         = gtc_parse_mode(mode);
    t->sender_color = sender_color;
    t->recv_color   = recv_color;
    t->grid         = grid;
    if (t->mode == GTC_MODE_NAIVE)
        t->s1 = gtc_trans_naive_create();
    else if (t->mode == GTC_MODE_2STAGE)
        t->s2 = gtc_trans_2stage_create();
    else if (t->mode == GTC_MODE_MSTAGE)
        t->sm = gtc_trans_mstage_create();
    return t;
}

void gtc_trans_setup(gtc_trans *t) {
    if (t->setup_done) return;
    if (t->mode == GTC_MODE_NAIVE) {
        gtc_trans_naive_setup(t);
    } else if (t->mode == GTC_MODE_2STAGE) {
        gtc_trans_2stage_setup(t);
    } else if (t->mode == GTC_MODE_MSTAGE) {
        gtc_trans_mstage_setup(t);
    }
    t->setup_done = 1;
}

void gtc_trans_setup_revert(gtc_trans *t, gtc_trans *t_src) {
    if (t->setup_done) return;
    assert(t_src->setup_done && "source trans must be set up before revert");
    assert(t->mode == GTC_MODE_MSTAGE && "revert only supports mstage mode");
    gtc_trans_mstage_setup_from_revert(t, t_src);
    t->setup_done = 1;
}

void gtc_trans_destroy(gtc_trans *transfer) {
    if (!transfer) return;
    if (transfer->mode == GTC_MODE_NAIVE)
        gtc_trans_naive_destroy(transfer->s1);
    else if (transfer->mode == GTC_MODE_2STAGE)
        gtc_trans_2stage_destroy(transfer->s2);
    else if (transfer->mode == GTC_MODE_MSTAGE)
        gtc_trans_mstage_destroy(transfer->sm);
    free(transfer);
}

template <typename T>
void gtc_trans_run(gtc_trans *t, T *d, const char *layout) {
    if (!t) return;
    int lay[4], strides[4];
    gtc_parse_layout(layout, lay);
    gtc_grid *g = t->grid;
    gtc_compute_strides(lay, g->nx, g->ny, g->nz, g->nw, strides);
    MPI_Comm comm = g->comm;
    if (t->mode == GTC_MODE_NAIVE)
        gtc_trans_naive_run<T>(t, comm, d, strides);
    else if (t->mode == GTC_MODE_2STAGE)
        gtc_trans_2stage_run<T>(t, comm, d, strides);
    else if (t->mode == GTC_MODE_MSTAGE)
        gtc_trans_mstage_run<T>(t, comm, d, strides);
}

void gtc_trans_run_f32(gtc_trans *t, float *d, const char *layout)    { gtc_trans_run<float>(t, d, layout); }
void gtc_trans_run_f64(gtc_trans *t, double *d, const char *layout)   { gtc_trans_run<double>(t, d, layout); }
void gtc_trans_run_i8(gtc_trans *t, int8_t *d, const char *layout)    { gtc_trans_run<int8_t>(t, d, layout); }
void gtc_trans_run_i16(gtc_trans *t, int16_t *d, const char *layout)  { gtc_trans_run<int16_t>(t, d, layout); }
void gtc_trans_run_i32(gtc_trans *t, int32_t *d, const char *layout)  { gtc_trans_run<int32_t>(t, d, layout); }
void gtc_trans_run_i64(gtc_trans *t, int64_t *d, const char *layout)  { gtc_trans_run<int64_t>(t, d, layout); }
