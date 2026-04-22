#pragma once
#include "gtc.h"
#include "util.h"
#include "grid.h"

#define GTC_MODE_NAIVE   1
#define GTC_MODE_2STAGE  2
#define GTC_MODE_MSTAGE  3

struct gtc_trans;
struct gtc_trans_naive;
struct gtc_trans_2stage;
struct gtc_trans_mstage;

struct gtc_trans {
    int mode;
    int sender_color;
    int recv_color;
    int setup_done;
    gtc_grid *grid;
    gtc_trans_naive *s1;
    gtc_trans_2stage *s2;
    gtc_trans_mstage *sm;
};

gtc_trans *gtc_trans_create(gtc_grid *grid, const char *mode, int sender_color, int recv_color);
void gtc_trans_setup(gtc_trans *t);
void gtc_trans_setup_revert(gtc_trans *t, gtc_trans *t_src);
void gtc_trans_destroy(gtc_trans *transfer);
template <typename T> void gtc_trans_run(gtc_trans *t, T *d, const char *layout);

/*--------------------------------*/
/* ---- naive ---- */
/*--------------------------------*/

gtc_trans_naive* gtc_trans_naive_create();
void gtc_trans_naive_destroy(gtc_trans_naive* s1);
void gtc_trans_naive_setup(gtc_trans* t);
template<typename T> void gtc_trans_naive_run(gtc_trans* t, MPI_Comm comm, T* data, const int strides[4]);

/*--------------------------------*/
/* ---- 2stage ---- */
/*--------------------------------*/

gtc_trans_2stage* gtc_trans_2stage_create();
void gtc_trans_2stage_destroy(gtc_trans_2stage* s2);
void gtc_trans_2stage_setup(gtc_trans* t);
template<typename T> void gtc_trans_2stage_run(gtc_trans* t, MPI_Comm comm, T* data, const int strides[4]);

/*--------------------------------*/
/* ---- mstage ---- */
/*--------------------------------*/

gtc_trans_mstage* gtc_trans_mstage_create();
void gtc_trans_mstage_destroy(gtc_trans_mstage* sm);
void gtc_trans_mstage_set_style(gtc_trans* t, const char *style);
void gtc_trans_mstage_set_style_int(gtc_trans* t, int style); // old API
void gtc_trans_mstage_setup(gtc_trans* t);
void gtc_trans_mstage_setup_from_revert(gtc_trans* t, gtc_trans* t_src);
template<typename T> void gtc_trans_mstage_run(gtc_trans* t, MPI_Comm comm, T* data, const int strides[4]);


/*--------------------------------*/
/* ---- other ---- */
/*--------------------------------*/

static inline int gtc_parse_mode(const char *mode) {
    if (strcmp(mode, "naive")  == 0) return GTC_MODE_NAIVE;
    if (strcmp(mode, "2stage") == 0) return GTC_MODE_2STAGE;
    if (strcmp(mode, "mstage") == 0) return GTC_MODE_MSTAGE;
    fprintf(stderr, "gtc_parse_mode: unknown mode \"%s\" (expected \"naive\", \"2stage\", or \"mstage\")\n", mode);
    MPI_Abort(MPI_COMM_WORLD, 1);
    return -1;
}

static inline int gtc_match_dim(const char *tok, int len) {
    if (len == 1 && tok[0] == 'x') return 0;
    if (len == 1 && tok[0] == 'y') return 1;
    if (len == 1 && tok[0] == 'z') return 2;
    if (len == 1 && tok[0] == 'w') return 3;
    return -1;
}

static inline void gtc_parse_layout(const char *str, int layout[4]) {
    int ndim = 1;
    for (const char *c = str; *c; c++)
        if (*c == ':') ndim++;
    if (ndim != 4) {
        fprintf(stderr, "gtc_parse_layout: expected 4 dims but got %d in \"%s\"\n", ndim, str);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    const char *p = str;
    for (int i = 0; i < 4; i++) {
        const char *tok = p;
        while (*p && *p != ':') p++;
        int dim = gtc_match_dim(tok, (int)(p - tok));
        if (dim < 0) {
            fprintf(stderr, "gtc_parse_layout: unknown dim in \"%s\"\n", str);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        layout[i] = dim;
        if (*p == ':') p++;
    }
    int seen = 0;
    for (int i = 0; i < 4; i++) {
        if (seen & (1 << layout[i])) {
            fprintf(stderr, "gtc_parse_layout: duplicate dim in \"%s\"\n", str);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        seen |= (1 << layout[i]);
    }
}

static inline void gtc_compute_strides(const int layout[4],
                                        int nx, int ny, int nz, int nw,
                                        int strides[4]) {
    int dim_sizes[4] = {nx, ny, nz, nw};
    strides[layout[0]] = 1;
    strides[layout[1]] = dim_sizes[layout[0]];
    strides[layout[2]] = dim_sizes[layout[0]] * dim_sizes[layout[1]];
    strides[layout[3]] = dim_sizes[layout[0]] * dim_sizes[layout[1]]
                       * dim_sizes[layout[2]];
}

struct pack_dim_info {
    int count;
    int data_stride;
    int local_offset;
    int buf_stride;
};

static inline void compute_pack_dims(
    const int strides[4], const gtc_grid_overlap *p,
    int my_xst, int my_yst, int my_zst, int my_wst,
    pack_dim_info dims[4], int order[4])
{
    dims[0] = { p->xed - p->xst + 1, strides[0], p->xst - my_xst, 0 };
    dims[1] = { p->yed - p->yst + 1, strides[1], p->yst - my_yst, 0 };
    dims[2] = { p->zed - p->zst + 1, strides[2], p->zst - my_zst, 0 };
    dims[3] = { p->wed - p->wst + 1, strides[3], p->wst - my_wst, 0 };
    /* Canonical buffer layout: x(dim0) varies fastest, then y, z, w outermost.
       Both sender and receiver compute identical overlap counts for the same
       peer pair, so buf_strides are guaranteed to match even when their local
       data layouts differ. */
    dims[0].buf_stride = 1;
    dims[1].buf_stride = dims[0].count;
    dims[2].buf_stride = dims[0].count * dims[1].count;
    dims[3].buf_stride = dims[0].count * dims[1].count * dims[2].count;
    /* Sort dimensions by data_stride descending so that the innermost loop
       accesses memory with the smallest stride (best cache utilization).
       The canonical buf_stride mapping (above) ensures correctness regardless
       of loop order. */
    order[0] = 0; order[1] = 1; order[2] = 2; order[3] = 3;
    for (int i = 0; i < 3; i++)
        for (int j = i + 1; j < 4; j++)
            if (dims[order[i]].data_stride < dims[order[j]].data_stride) {
                int t = order[i]; order[i] = order[j]; order[j] = t;
            }
}

template <typename T>
static void pack_overlap(const T *data,
                         int my_xst, int my_yst, int my_zst, int my_wst,
                         const int strides[4],
                         const gtc_grid_overlap *p, T *buf) {
    pack_dim_info dims[4];
    int order[4];
    compute_pack_dims(strides, p, my_xst, my_yst, my_zst, my_wst, dims, order);

    const pack_dim_info &d0 = dims[order[0]];
    const pack_dim_info &d1 = dims[order[1]];
    const pack_dim_info &d2 = dims[order[2]];
    const pack_dim_info &d3 = dims[order[3]];

    bool use_memcpy = (d3.data_stride == 1 && d3.buf_stride == 1);
    for (int i0 = 0; i0 < d0.count; i0++) {
        int doff0 = (d0.local_offset + i0) * d0.data_stride;
        int boff0 = i0 * d0.buf_stride;
        for (int i1 = 0; i1 < d1.count; i1++) {
            int doff1 = doff0 + (d1.local_offset + i1) * d1.data_stride;
            int boff1 = boff0 + i1 * d1.buf_stride;
            for (int i2 = 0; i2 < d2.count; i2++) {
                int doff2 = doff1 + (d2.local_offset + i2) * d2.data_stride;
                int boff2 = boff1 + i2 * d2.buf_stride;
                if (use_memcpy) {
                    memcpy(&buf[boff2], &data[doff2 + d3.local_offset], d3.count * sizeof(T));
                } else {
                    for (int i3 = 0; i3 < d3.count; i3++)
                        buf[boff2 + i3 * d3.buf_stride] = data[doff2 + (d3.local_offset + i3) * d3.data_stride];
                }
            }
        }
    }
}

template <typename T>
static void unpack_overlap(const T *buf, T *data,
                           int my_xst, int my_yst, int my_zst, int my_wst,
                           const int strides[4],
                           const gtc_grid_overlap *p) {
    pack_dim_info dims[4];
    int order[4];
    compute_pack_dims(strides, p, my_xst, my_yst, my_zst, my_wst, dims, order);

    const pack_dim_info &d0 = dims[order[0]];
    const pack_dim_info &d1 = dims[order[1]];
    const pack_dim_info &d2 = dims[order[2]];
    const pack_dim_info &d3 = dims[order[3]];

    bool use_memcpy = (d3.data_stride == 1 && d3.buf_stride == 1);
    for (int i0 = 0; i0 < d0.count; i0++) {
        int doff0 = (d0.local_offset + i0) * d0.data_stride;
        int boff0 = i0 * d0.buf_stride;
        for (int i1 = 0; i1 < d1.count; i1++) {
            int doff1 = doff0 + (d1.local_offset + i1) * d1.data_stride;
            int boff1 = boff0 + i1 * d1.buf_stride;
            for (int i2 = 0; i2 < d2.count; i2++) {
                int doff2 = doff1 + (d2.local_offset + i2) * d2.data_stride;
                int boff2 = boff1 + i2 * d2.buf_stride;
                if (use_memcpy) {
                    memcpy(&data[doff2 + d3.local_offset], &buf[boff2], d3.count * sizeof(T));
                } else {
                    for (int i3 = 0; i3 < d3.count; i3++)
                        data[doff2 + (d3.local_offset + i3) * d3.data_stride] = buf[boff2 + i3 * d3.buf_stride];
                }
            }
        }
    }
}
