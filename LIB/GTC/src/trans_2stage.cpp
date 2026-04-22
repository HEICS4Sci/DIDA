#include "trans.h"

#define GTC_2STAGE_DESC_SIZE 4
#define DESC_PAYLOAD(d, i)   ((d)[(i) * GTC_2STAGE_DESC_SIZE + 0])
#define DESC_SRC(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 1])
#define DESC_FWD(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 2])
#define DESC_DST(d, i)       ((d)[(i) * GTC_2STAGE_DESC_SIZE + 3])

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
    int *send_offsets;        /* [num_overlaps] */
    int total_send_size;
};

using std::swap;
using std::sort;

static void calc_path_style1(gtc_trans_2stage *s2, gtc_grid *grid, int sender_color, int recv_color, MPI_Comm comm);
static void calc_path_style2(gtc_trans_2stage *s2, gtc_grid *grid, int sender_color, int recv_color, MPI_Comm comm);


gtc_trans_2stage *gtc_trans_2stage_create() {
    return (gtc_trans_2stage *)calloc(1, sizeof(gtc_trans_2stage));
}

void gtc_trans_2stage_set_style(gtc_trans *t, int style) {
    t->s2->style = style;
}

void gtc_trans_2stage_setup(gtc_trans *t) {
    MPI_Comm comm = t->grid->comm;
    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);
    bool is_sender   = (t->grid->my_color == t->sender_color);
    bool is_receiver = (t->grid->my_color == t->recv_color);
    int num_ovlps = t->grid->num_overlaps;
    gtc_trans_2stage *s2 = t->s2;

    if (s2->style == 1)
        calc_path_style1(s2, t->grid, t->sender_color, t->recv_color, comm);
    else
        calc_path_style2(s2, t->grid, t->sender_color, t->recv_color, comm);

    /* ============================================================ */
    /* Phase 1: Sender -> Forwarder descriptor distribution          */
    /* ============================================================ */
    int *n_desc_per_fwd = (int *)calloc(world_size, sizeof(int));
    if (is_sender) {
        for (int i = 0; i < num_ovlps; i++)
            n_desc_per_fwd[s2->comm_descs[i].forwarder_rank]++;
    }
    MPI_Allreduce(MPI_IN_PLACE, n_desc_per_fwd, world_size, MPI_INT, MPI_SUM, comm);
    s2->my_n_fwd_recv = n_desc_per_fwd[world_rank];

    MPI_Request *s1_reqs = nullptr;
    int *s1_buf = nullptr;
    if (is_sender && num_ovlps > 0) {
        s1_buf  = (int *)malloc(num_ovlps * GTC_2STAGE_DESC_SIZE * sizeof(int));
        s1_reqs = (MPI_Request *)malloc(num_ovlps * sizeof(MPI_Request));
        for (int i = 0; i < num_ovlps; i++) {
            DESC_PAYLOAD(s1_buf, i) = s2->comm_descs[i].payload_count;
            DESC_SRC(s1_buf, i)     = world_rank;
            DESC_FWD(s1_buf, i)     = s2->comm_descs[i].forwarder_rank;
            DESC_DST(s1_buf, i)     = s2->comm_descs[i].dst_rank;
            MPI_Isend(&s1_buf[i * GTC_2STAGE_DESC_SIZE], GTC_2STAGE_DESC_SIZE,
                      MPI_INT, s2->comm_descs[i].forwarder_rank, 8201,
                      comm, &s1_reqs[i]);
        }
    }

    if (s2->my_n_fwd_recv > 0) {
        s2->fwd_recv_descs = (int *)malloc(
            s2->my_n_fwd_recv * GTC_2STAGE_DESC_SIZE * sizeof(int));
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            MPI_Recv(&s2->fwd_recv_descs[i * GTC_2STAGE_DESC_SIZE],
                     GTC_2STAGE_DESC_SIZE, MPI_INT,
                     MPI_ANY_SOURCE, 8201, comm, MPI_STATUS_IGNORE);
        }

        /* Sort by (dst, src) */
        for (int i = 0; i < s2->my_n_fwd_recv - 1; i++) {
            int mi = i;
            for (int j = i + 1; j < s2->my_n_fwd_recv; j++) {
                if (DESC_DST(s2->fwd_recv_descs, j) < DESC_DST(s2->fwd_recv_descs, mi) ||
                    (DESC_DST(s2->fwd_recv_descs, j) == DESC_DST(s2->fwd_recv_descs, mi) &&
                     DESC_SRC(s2->fwd_recv_descs, j) < DESC_SRC(s2->fwd_recv_descs, mi)))
                    mi = j;
            }
            if (mi != i) {
                for (int k = 0; k < GTC_2STAGE_DESC_SIZE; k++)
                    swap(s2->fwd_recv_descs[i * GTC_2STAGE_DESC_SIZE + k],
                              s2->fwd_recv_descs[mi * GTC_2STAGE_DESC_SIZE + k]);
            }
        }

        s2->fwd_buf_offsets = (int *)malloc(s2->my_n_fwd_recv * sizeof(int));
        s2->fwd_buf_total_size = 0;
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            s2->fwd_buf_offsets[i] = s2->fwd_buf_total_size;
            s2->fwd_buf_total_size += DESC_PAYLOAD(s2->fwd_recv_descs, i);
        }
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            (void)i;
        }
    }

    if (is_sender && num_ovlps > 0) {
        MPI_Waitall(num_ovlps, s1_reqs, MPI_STATUSES_IGNORE);
        free(s1_reqs);
        free(s1_buf);
    }
    free(n_desc_per_fwd);

    /* ============================================================ */
    /* Phase 2: Forwarder aggregation preprocessing                  */
    /* ============================================================ */
    if (s2->my_n_fwd_recv > 0) {
        s2->seg_to_agg = (int *)malloc(s2->my_n_fwd_recv * sizeof(int));
        s2->n_unique_dst = 0;
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            if (i == 0 || DESC_DST(s2->fwd_recv_descs, i) !=
                          DESC_DST(s2->fwd_recv_descs, i - 1))
                s2->n_unique_dst++;
            s2->seg_to_agg[i] = s2->n_unique_dst - 1;
        }

        s2->agg_dst    = (int *)calloc(s2->n_unique_dst, sizeof(int));
        s2->agg_count  = (int *)calloc(s2->n_unique_dst, sizeof(int));
        s2->agg_offset = (int *)malloc(s2->n_unique_dst * sizeof(int));
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            int g = s2->seg_to_agg[i];
            if (s2->agg_count[g] == 0)
                s2->agg_dst[g] = DESC_DST(s2->fwd_recv_descs, i);
            s2->agg_count[g] += DESC_PAYLOAD(s2->fwd_recv_descs, i);
        }
        s2->agg_offset[0] = 0;
        for (int i = 1; i < s2->n_unique_dst; i++)
            s2->agg_offset[i] = s2->agg_offset[i - 1] + s2->agg_count[i - 1];
    }

    /* ============================================================ */
    /* Phase 3: Forwarder -> Receiver descriptor forwarding          */
    /* ============================================================ */
    int *n_desc_per_recv = (int *)calloc(world_size, sizeof(int));
    if (s2->my_n_fwd_recv > 0) {
        for (int i = 0; i < s2->my_n_fwd_recv; i++)
            n_desc_per_recv[DESC_DST(s2->fwd_recv_descs, i)]++;
    }
    MPI_Allreduce(MPI_IN_PLACE, n_desc_per_recv, world_size,
                   MPI_INT, MPI_SUM, comm);
    s2->n_stage2_recv = n_desc_per_recv[world_rank];
    free(n_desc_per_recv);

    MPI_Request *s2_reqs = nullptr;
    if (s2->my_n_fwd_recv > 0) {
        s2_reqs = (MPI_Request *)malloc(
            s2->my_n_fwd_recv * sizeof(MPI_Request));
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            MPI_Isend(&s2->fwd_recv_descs[i * GTC_2STAGE_DESC_SIZE],
                      GTC_2STAGE_DESC_SIZE, MPI_INT,
                      DESC_DST(s2->fwd_recv_descs, i), 8202,
                      comm, &s2_reqs[i]);
        }
    }

    if (is_receiver && s2->n_stage2_recv > 0) {
        s2->stage2_recv_descs = (int *)malloc(
            s2->n_stage2_recv * GTC_2STAGE_DESC_SIZE * sizeof(int));
        for (int i = 0; i < s2->n_stage2_recv; i++) {
            MPI_Recv(&s2->stage2_recv_descs[i * GTC_2STAGE_DESC_SIZE],
                     GTC_2STAGE_DESC_SIZE, MPI_INT,
                     MPI_ANY_SOURCE, 8202, comm, MPI_STATUS_IGNORE);
        }
    }

    if (s2->my_n_fwd_recv > 0) {
        MPI_Waitall(s2->my_n_fwd_recv, s2_reqs, MPI_STATUSES_IGNORE);
        free(s2_reqs);
    }

    if (is_receiver && s2->n_stage2_recv > 0) {
        for (int i = 0; i < s2->n_stage2_recv - 1; i++) {
            int mi = i;
            for (int j = i + 1; j < s2->n_stage2_recv; j++) {
                if (DESC_FWD(s2->stage2_recv_descs, j) < DESC_FWD(s2->stage2_recv_descs, mi) ||
                    (DESC_FWD(s2->stage2_recv_descs, j) == DESC_FWD(s2->stage2_recv_descs, mi) &&
                     DESC_SRC(s2->stage2_recv_descs, j) < DESC_SRC(s2->stage2_recv_descs, mi)))
                    mi = j;
            }
            if (mi != i) {
                for (int k = 0; k < GTC_2STAGE_DESC_SIZE; k++)
                    swap(s2->stage2_recv_descs[i * GTC_2STAGE_DESC_SIZE + k],
                              s2->stage2_recv_descs[mi * GTC_2STAGE_DESC_SIZE + k]);
            }
        }

        s2->recv_offsets = (int *)malloc(s2->n_stage2_recv * sizeof(int));
        s2->recv_total_size = 0;
        for (int i = 0; i < s2->n_stage2_recv; i++) {
            s2->recv_offsets[i] = s2->recv_total_size;
            s2->recv_total_size += DESC_PAYLOAD(s2->stage2_recv_descs, i);
        }

        s2->recv_fwd_ranks  = (int *)malloc(s2->n_stage2_recv * sizeof(int));
        s2->recv_fwd_counts = (int *)calloc(s2->n_stage2_recv, sizeof(int));
        s2->n_fwd_for_recv = 0;
        for (int i = 0; i < s2->n_stage2_recv; i++) {
            int fwd = DESC_FWD(s2->stage2_recv_descs, i);
            bool found = false;
            for (int j = 0; j < s2->n_fwd_for_recv; j++) {
                if (s2->recv_fwd_ranks[j] == fwd) {
                    s2->recv_fwd_counts[j] += DESC_PAYLOAD(s2->stage2_recv_descs, i);
                    found = true;
                    break;
                }
            }
            if (!found) {
                s2->recv_fwd_ranks[s2->n_fwd_for_recv] = fwd;
                s2->recv_fwd_counts[s2->n_fwd_for_recv] =
                    DESC_PAYLOAD(s2->stage2_recv_descs, i);
                s2->n_fwd_for_recv++;
            }
        }

        if (s2->n_fwd_for_recv > 0) {
            s2->recv_fwd_offsets = (int *)malloc(
                s2->n_fwd_for_recv * sizeof(int));
            s2->recv_fwd_offsets[0] = 0;
            for (int i = 1; i < s2->n_fwd_for_recv; i++)
                s2->recv_fwd_offsets[i] = s2->recv_fwd_offsets[i - 1]
                                       + s2->recv_fwd_counts[i - 1];
        }
    }

    if (is_sender && num_ovlps > 0) {
        s2->send_offsets = (int *)malloc(num_ovlps * sizeof(int));
        s2->total_send_size = 0;
        for (int i = 0; i < num_ovlps; i++) {
            s2->send_offsets[i] = s2->total_send_size;
            s2->total_send_size += s2->comm_descs[i].payload_count;
        }
    }
}

/* ------------------------------------------------------------------ */
/*  2stage: destroy                                                    */
/* ------------------------------------------------------------------ */

void gtc_trans_2stage_destroy(gtc_trans_2stage *s2) {
    if (!s2) return;
    free(s2->comm_descs);
    free(s2->fwd_recv_descs);
    free(s2->fwd_buf_offsets);
    free(s2->seg_to_agg);
    free(s2->agg_dst);
    free(s2->agg_count);
    free(s2->agg_offset);
    free(s2->stage2_recv_descs);
    free(s2->recv_offsets);
    free(s2->recv_fwd_ranks);
    free(s2->recv_fwd_counts);
    free(s2->recv_fwd_offsets);
    free(s2->send_offsets);
    free(s2);
}

/* ------------------------------------------------------------------ */
/*  2stage: run                                                        */
/* ------------------------------------------------------------------ */

template <typename T>
void gtc_trans_2stage_run(gtc_trans *transfer,
                          MPI_Comm comm, T *data,
                          const int strides[4]) {
    gtc_grid *g = transfer->grid;
    gtc_trans_2stage *s2 = transfer->s2;
    int n = g->num_overlaps;
    bool is_sender = (g->my_color == transfer->sender_color);
    int world_rank;
    MPI_Comm_rank(comm, &world_rank);

    /* ============================================================ */
    /* Phase 4: Sender pack & send to Forwarder                      */
    /* ============================================================ */
    T *send_buf = nullptr;
    MPI_Request *s1_reqs = nullptr;
    if (is_sender && n > 0) {
        send_buf = (T *)malloc(s2->total_send_size * sizeof(T));
        s1_reqs  = (MPI_Request *)malloc(n * sizeof(MPI_Request));
        for (int i = 0; i < n; i++) {
            pack_overlap<T>(data,
                            g->xst, g->yst, g->zst, g->wst,
                            strides,
                            &g->overlaps[i],
                            &send_buf[s2->send_offsets[i]]);
        }
        for (int i = 0; i < n; i++) {
            MPI_Isend(&send_buf[s2->send_offsets[i]],
                      s2->comm_descs[i].payload_count * sizeof(T), MPI_BYTE,
                      s2->comm_descs[i].forwarder_rank, 8204,
                      comm, &s1_reqs[i]);
        }
    }

    T *fwd_buf = nullptr;
    if (s2->my_n_fwd_recv > 0) {
        fwd_buf = (T *)malloc(s2->fwd_buf_total_size * sizeof(T));
        MPI_Request *fwd_reqs = (MPI_Request *)malloc(
            s2->my_n_fwd_recv * sizeof(MPI_Request));
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            MPI_Irecv(&fwd_buf[s2->fwd_buf_offsets[i]],
                      DESC_PAYLOAD(s2->fwd_recv_descs, i) * sizeof(T), MPI_BYTE,
                      DESC_SRC(s2->fwd_recv_descs, i), 8204,
                      comm, &fwd_reqs[i]);
        }
        MPI_Waitall(s2->my_n_fwd_recv, fwd_reqs, MPI_STATUSES_IGNORE);
        free(fwd_reqs);
    }

    if (is_sender && n > 0) {
        MPI_Waitall(n, s1_reqs, MPI_STATUSES_IGNORE);
        free(s1_reqs);
        free(send_buf);
    }

    /* ============================================================ */
    /* Phase 5: Forwarder aggregate & send to Receiver               */
    /* ============================================================ */
    T *recv_agg_buf = nullptr;
    MPI_Request *recv_agg_reqs = nullptr;
    if (!is_sender && s2->n_fwd_for_recv > 0) {
        recv_agg_buf = (T *)malloc(s2->recv_total_size * sizeof(T));
        recv_agg_reqs = (MPI_Request *)malloc(
            s2->n_fwd_for_recv * sizeof(MPI_Request));
        for (int i = 0; i < s2->n_fwd_for_recv; i++) {
            MPI_Irecv(&recv_agg_buf[s2->recv_fwd_offsets[i]],
                      s2->recv_fwd_counts[i] * sizeof(T), MPI_BYTE,
                      s2->recv_fwd_ranks[i], 8205,
                      comm, &recv_agg_reqs[i]);
        }
    }

    if (s2->my_n_fwd_recv > 0) {
        T *agg_buf = (T *)malloc(s2->fwd_buf_total_size * sizeof(T));
        int *bucket_pos = (int *)calloc(s2->n_unique_dst, sizeof(int));
        for (int i = 0; i < s2->my_n_fwd_recv; i++) {
            int g_idx = s2->seg_to_agg[i];
            int pc = DESC_PAYLOAD(s2->fwd_recv_descs, i);
            memcpy(&agg_buf[s2->agg_offset[g_idx] + bucket_pos[g_idx]],
                        &fwd_buf[s2->fwd_buf_offsets[i]],
                        pc * sizeof(T));
            bucket_pos[g_idx] += pc;
        }

        MPI_Request *fwd_send_reqs = (MPI_Request *)malloc(
            s2->n_unique_dst * sizeof(MPI_Request));
        for (int i = 0; i < s2->n_unique_dst; i++) {
            MPI_Isend(&agg_buf[s2->agg_offset[i]],
                      s2->agg_count[i] * sizeof(T), MPI_BYTE,
                      s2->agg_dst[i], 8205,
                      comm, &fwd_send_reqs[i]);
        }
        MPI_Waitall(s2->n_unique_dst, fwd_send_reqs, MPI_STATUSES_IGNORE);
        free(fwd_send_reqs);
        free(bucket_pos);
        free(agg_buf);
        free(fwd_buf);
    }

    /* ============================================================ */
    /* Phase 6: Receiver unpack into data_array                      */
    /* ============================================================ */
    if (!is_sender && s2->n_fwd_for_recv > 0) {
        MPI_Waitall(s2->n_fwd_for_recv, recv_agg_reqs, MPI_STATUSES_IGNORE);
        free(recv_agg_reqs);
    }

    if (!is_sender && s2->n_stage2_recv > 0) {
        for (int i = 0; i < s2->n_stage2_recv; i++) {
            int src_rank = DESC_SRC(s2->stage2_recv_descs, i);
            int peer_idx = -1;
            for (int j = 0; j < n; j++) {
                if (s2->comm_descs[j].src_rank == src_rank) {
                    peer_idx = j;
                    break;
                }
            }
            if (peer_idx >= 0) {
                unpack_overlap<T>(
                    &recv_agg_buf[s2->recv_offsets[i]], data,
                    g->xst, g->yst, g->zst, g->wst,
                    strides,
                    &g->overlaps[peer_idx]);
            }
        }
        free(recv_agg_buf);
    }

    // if (!is_sender) {
    //     DLOG(0, "The data size is %d, poisoning the last element", (int)g->nx * g->ny * g->nz * g->nw);
    //     data[g->nx * g->ny * g->nz * g->nw - 1] = (T)(-999);
    // }
}

template void gtc_trans_2stage_run<float>(gtc_trans*, MPI_Comm, float*, const int[4]);
template void gtc_trans_2stage_run<double>(gtc_trans*, MPI_Comm, double*, const int[4]);
template void gtc_trans_2stage_run<int8_t>(gtc_trans*, MPI_Comm, int8_t*, const int[4]);
template void gtc_trans_2stage_run<int16_t>(gtc_trans*, MPI_Comm, int16_t*, const int[4]);
template void gtc_trans_2stage_run<int32_t>(gtc_trans*, MPI_Comm, int32_t*, const int[4]);
template void gtc_trans_2stage_run<int64_t>(gtc_trans*, MPI_Comm, int64_t*, const int[4]);

/* ------------------------------------------------------------------ */
/*  Path calculation                                                   */
/* ------------------------------------------------------------------ */

static void calc_path_style1(gtc_trans_2stage *s2, gtc_grid *grid,
                             int sender_color, int recv_color, MPI_Comm comm) {
    int num_ovlps = grid->num_overlaps;
    bool is_sender   = (grid->my_color == sender_color);
    bool is_receiver = (grid->my_color == recv_color);

    s2->num_comm_descs = num_ovlps;
    s2->comm_descs = (gtc_comm_desc *)malloc(num_ovlps * sizeof(gtc_comm_desc));
    for (int i = 0; i < num_ovlps; i++) {
        const gtc_grid_overlap *p = &grid->overlaps[i];
        s2->comm_descs[i].payload_count = p->count;
        if (is_sender) {
            s2->comm_descs[i].src_rank = grid->my_rank;
            s2->comm_descs[i].dst_rank = p->rank;
        } else {
            s2->comm_descs[i].src_rank = p->rank;
            s2->comm_descs[i].dst_rank = grid->my_rank;
        }
        s2->comm_descs[i].forwarder_rank = -1;
    }

    if (num_ovlps <= 0) return;

    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);

    int *all_colors = (int *)malloc(world_size * sizeof(int));
    MPI_Allgather(&grid->my_color, 1, MPI_INT, all_colors, 1, MPI_INT, comm);

    int sender_size = 0, recv_size = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) sender_size++;
        if (all_colors[i] == recv_color)   recv_size++;
    }

    int *sender_ranks = (int *)malloc(sender_size * sizeof(int));
    int *recv_ranks   = (int *)malloc(recv_size * sizeof(int));
    int si = 0, ri = 0;
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) sender_ranks[si++] = i;
        if (all_colors[i] == recv_color)   recv_ranks[ri++]   = i;
    }

    auto calc_fwd = [&](int sender_local_idx_1, int recv_idx_1) -> int {
        int group_size = recv_size;
        int grp = (sender_local_idx_1 - 1) / group_size;
        int fwd  = grp * group_size + recv_idx_1;
        if (fwd > sender_size)
            fwd = ((fwd - 1) % sender_size) + 1;
        return sender_ranks[fwd - 1];
    };

    if (is_sender) {
        int my_idx_1 = -1;
        for (int i = 0; i < sender_size; i++)
            if (sender_ranks[i] == world_rank) { my_idx_1 = i + 1; break; }

        for (int i = 0; i < num_ovlps; i++) {
            int recv_idx_1 = -1;
            for (int j = 0; j < recv_size; j++)
                if (recv_ranks[j] == s2->comm_descs[i].dst_rank) { recv_idx_1 = j + 1; break; }
            s2->comm_descs[i].forwarder_rank = calc_fwd(my_idx_1, recv_idx_1);
        }
    } else if (is_receiver) {
        int my_recv_idx_1 = -1;
        for (int j = 0; j < recv_size; j++)
            if (recv_ranks[j] == world_rank) { my_recv_idx_1 = j + 1; break; }

        for (int i = 0; i < num_ovlps; i++) {
            int sender_idx_1 = -1;
            for (int j = 0; j < sender_size; j++)
                if (sender_ranks[j] == s2->comm_descs[i].src_rank) { sender_idx_1 = j + 1; break; }
            s2->comm_descs[i].forwarder_rank = calc_fwd(sender_idx_1, my_recv_idx_1);
        }
    }

    free(all_colors);
    free(sender_ranks);
    free(recv_ranks);
}

static void calc_path_style2(gtc_trans_2stage *s2, gtc_grid *grid,
                      int sender_color, int recv_color, MPI_Comm comm) {
    int num_ovlps = grid->num_overlaps;
    bool is_sender   = (grid->my_color == sender_color);
    bool is_receiver = (grid->my_color == recv_color);

    s2->num_comm_descs = num_ovlps;
    s2->comm_descs = (gtc_comm_desc *)calloc(num_ovlps, sizeof(gtc_comm_desc));
    for (int i = 0; i < num_ovlps; i++) {
        const gtc_grid_overlap *p = &grid->overlaps[i];
        s2->comm_descs[i].payload_count = p->count;
        if (is_sender) {
            s2->comm_descs[i].src_rank = grid->my_rank;
            s2->comm_descs[i].dst_rank = p->rank;
        } else {
            s2->comm_descs[i].src_rank = p->rank;
            s2->comm_descs[i].dst_rank = grid->my_rank;
        }
        s2->comm_descs[i].forwarder_rank = -1;
    }

    if (num_ovlps <= 0) return;

    int world_rank, world_size;
    MPI_Comm_rank(comm, &world_rank);
    MPI_Comm_size(comm, &world_size);

    std::vector<int> all_colors(world_size);
    std::vector<int> senders, recvers;
    MPI_Allgather(&grid->my_color, 1, MPI_INT, all_colors.data(), 1, MPI_INT, comm);
    for (int i = 0; i < world_size; i++) {
        if (all_colors[i] == sender_color) senders.push_back(i);
        if (all_colors[i] == recv_color)   recvers.push_back(i);
    }

    int S = (int)senders.size();
    int R = (int)recvers.size();

    int Gs = (int)ceil(sqrt((double)S));
    int Gr = (int)ceil(sqrt((double)R));
    int sgrp_size = (S + Gs - 1) / Gs;
    int rgrp_size = (R + Gr - 1) / Gr;
    int total_fwd_slots = Gs * Gr;

    std::vector<int> fwd_ranks(total_fwd_slots);
    for (int k = 0; k < total_fwd_slots; k++)
        fwd_ranks[k] = (int)((long long)k * world_size / total_fwd_slots);

    if (is_sender) {
        int my_sidx = -1;
        for (int i = 0; i < S; i++)
            if (senders[i] == world_rank) { my_sidx = i; break; }
        int my_sg = my_sidx / sgrp_size;

        for (int i = 0; i < num_ovlps; i++) {
            int ridx = -1;
            for (int j = 0; j < R; j++)
                if (recvers[j] == s2->comm_descs[i].dst_rank) { ridx = j; break; }
            int rg = ridx / rgrp_size;
            int slot = my_sg * Gr + rg;
            assert(slot >= 0 && slot < total_fwd_slots);
            s2->comm_descs[i].forwarder_rank = fwd_ranks[slot];
        }
    } else if (is_receiver) {
        int my_ridx = -1;
        for (int j = 0; j < R; j++)
            if (recvers[j] == world_rank) { my_ridx = j; break; }
        int my_rg = my_ridx / rgrp_size;

        for (int i = 0; i < num_ovlps; i++) {
            int sidx = -1;
            for (int j = 0; j < S; j++)
                if (senders[j] == s2->comm_descs[i].src_rank) { sidx = j; break; }
            int sg = sidx / sgrp_size;
            int slot = sg * Gr + my_rg;
            assert(slot >= 0 && slot < total_fwd_slots);
            s2->comm_descs[i].forwarder_rank = fwd_ranks[slot];
        }
    }
}
