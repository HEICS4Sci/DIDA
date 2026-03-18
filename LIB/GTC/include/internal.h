#pragma once
#include "gtc.h"
#include <mpi.h>
#include <cstdlib>
#include <cstring>
#include <vector>

#define MYS_DECL_LOCAL
#define MYS_ENABLE_DEBUG_TIMEOUT
// #define MYS_ENABLE_NUMA
#include <mys.h>

#define GTC_MODE_NAIVE   1
#define GTC_MODE_2STAGE  2
#define GTC_MODE_MSTAGE  3

#define GTC_MSTAGE_MAX_STAGES    8
#define GTC_MSTAGE_MAX_CHAIN_LEN (GTC_MSTAGE_MAX_STAGES + 1)
#define GTC_MSTAGE_DESC_SIZE     (3 + GTC_MSTAGE_MAX_CHAIN_LEN)
/* descriptor layout: [payload_count, chain_len, my_position, ranks[0..MAX_CHAIN_LEN-1]] */
#define MSDESC_PAYLOAD(d, i)   ((d)[(i) * GTC_MSTAGE_DESC_SIZE + 0])
#define MSDESC_CHAINLEN(d, i)  ((d)[(i) * GTC_MSTAGE_DESC_SIZE + 1])
#define MSDESC_POSITION(d, i)  ((d)[(i) * GTC_MSTAGE_DESC_SIZE + 2])
#define MSDESC_RANKS(d, i)     (&(d)[(i) * GTC_MSTAGE_DESC_SIZE + 3])

#define GTC_2STAGE_DESC_SIZE 4
#define DESC_PAYLOAD(d, i)   ((d)[(i) * GTC_2STAGE_DESC_SIZE + 0])
#define DESC_SRC(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 1])
#define DESC_FWD(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 2])
#define DESC_DST(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 3])

struct gtc_peer {
    int peer_rank;
    int peer_color;
    int overlap_xst, overlap_xed;
    int overlap_yst, overlap_yed;
    int overlap_zst, overlap_zed;
    int overlap_wst, overlap_wed;
};

struct gtc_grid {
    MPI_Comm comm;
    int my_color, my_rank;
    int world_size;
    int *all_colors;      /* all_colors[i] = color of rank i */
    int xst, xed, yst, yed;
    int zst, zed, wst, wed;
    int nx, ny, nz, nw;
    int peer_color;
    int num_peers;
    gtc_peer *peers;
};

struct gtc_trans_naive {
};

struct gtc_comm_desc {
    int payload_count;
    int src_rank;
    int dst_rank;
    int forwarder_rank;
};

struct gtc_trans_2stage {
    int style;
    int num_comm_descs;
    gtc_comm_desc *comm_descs;

    /* Forwarder info (Phase 1-2) */
    int my_n_fwd_recv;
    int *fwd_recv_descs;      /* flat [my_n_fwd_recv * DESC_SIZE]: payload,src,fwd,dst */
    int *fwd_buf_offsets;     /* [my_n_fwd_recv] */
    int fwd_buf_total_size;
    int n_unique_dst;
    int *seg_to_agg;          /* [my_n_fwd_recv] */
    int *agg_dst;             /* [n_unique_dst] */
    int *agg_count;           /* [n_unique_dst] */
    int *agg_offset;          /* [n_unique_dst] */

    /* Receiver info (Phase 3) */
    int n_stage2_recv;
    int *stage2_recv_descs;   /* flat [n_stage2_recv * DESC_SIZE] */
    int *recv_offsets;        /* [n_stage2_recv] */
    int recv_total_size;
    int n_fwd_for_recv;
    int *recv_fwd_ranks;      /* [n_fwd_for_recv] */
    int *recv_fwd_counts;     /* [n_fwd_for_recv] */
    int *recv_fwd_offsets;    /* [n_fwd_for_recv] */

    /* Sender info */
    int *send_offsets;        /* [num_peers] */
    int total_send_size;
};

/* ---- mstage structures ---- */

struct gtc_mstage_chain {
    int len;                                /* number of ranks in chain */
    int ranks[GTC_MSTAGE_MAX_CHAIN_LEN];   /* [src, hop1, ..., hopN, dst] */
    int payload_count;                      /* element count from grid peer overlap */
    int peer_idx;                           /* index into grid->peers */
};

struct gtc_mstage_action {
    int peer_rank;       /* communication partner */
    int payload_count;   /* element count */
    int chain_idx;       /* index into chains (sender) or intermediate_descs (others) */
    int is_pack;         /* 1 = pack from data (source at stage 0) */
    int is_unpack;       /* 1 = unpack to data (destination at final stage) */
    int peer_grid_idx;   /* index into grid->peers for pack/unpack, -1 otherwise */
    int fwd_buf_idx;     /* index into fwd_bufs for intermediate forwarding, -1 otherwise */
    int src_rank;        /* original source rank of the chain */
    int dst_rank;        /* final destination rank of the chain */
};

struct gtc_mstage_stage_info {
    std::vector<gtc_mstage_action> sends;
    std::vector<int> send_buf_offsets;
    int total_send_size;

    std::vector<gtc_mstage_action> recvs;
    std::vector<int> recv_buf_offsets;
    int total_recv_size;
};

struct gtc_trans_mstage {
    int style;  /* -1 = unset, >=0 = auto-chain style (0=direct, future: 1=2stage, ...) */

    /* set_peer_chain storage (sender only) */
    std::vector<gtc_mstage_chain> chains;

    /* computed during setup */
    int num_stages;
    std::vector<gtc_mstage_stage_info> stages;

    /* descriptors received by intermediates / receiver during setup */
    std::vector<int> intermediate_descs; /* flat [n * GTC_MSTAGE_DESC_SIZE] */

    /* pre-allocated buffers (setup-time allocation, reused across runs) */
    std::vector<void *> send_bufs;  /* [num_stages] */
    std::vector<void *> recv_bufs;  /* [num_stages] */
    std::vector<void *> fwd_bufs;   /* per intermediate chain passing through this rank */
    std::vector<int>    fwd_sizes;  /* payload_count for each fwd_buf entry */

    /* pre-allocated MPI request buffer (sized to max sends+recvs across stages) */
    std::vector<MPI_Request> reqs_buf;
};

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

static inline int peer_payload_count(const gtc_peer *p) {
    return (p->overlap_xed - p->overlap_xst + 1)
         * (p->overlap_yed - p->overlap_yst + 1)
         * (p->overlap_zed - p->overlap_zst + 1)
         * (p->overlap_wed - p->overlap_wst + 1);
}

struct pack_dim_info {
    int count;
    int data_stride;
    int local_offset;
    int buf_stride;
};

static inline void compute_pack_dims(
    const int strides[4], const gtc_peer *p,
    int my_xst, int my_yst, int my_zst, int my_wst,
    pack_dim_info dims[4], int order[4])
{
    dims[0] = { p->overlap_xed - p->overlap_xst + 1, strides[0], p->overlap_xst - my_xst, 0 };
    dims[1] = { p->overlap_yed - p->overlap_yst + 1, strides[1], p->overlap_yst - my_yst, 0 };
    dims[2] = { p->overlap_zed - p->overlap_zst + 1, strides[2], p->overlap_zst - my_zst, 0 };
    dims[3] = { p->overlap_wed - p->overlap_wst + 1, strides[3], p->overlap_wst - my_wst, 0 };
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
                         const gtc_peer *p, T *buf) {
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
                           const gtc_peer *p) {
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
