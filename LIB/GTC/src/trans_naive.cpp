#include "trans.h"

struct gtc_trans_naive {
};

gtc_trans_naive *gtc_trans_naive_create() {
    return (gtc_trans_naive *)calloc(1, sizeof(gtc_trans_naive));
}

void gtc_trans_naive_setup(gtc_trans *t) {
    (void)t;
}

void gtc_trans_naive_destroy(gtc_trans_naive *s1) {
    if (!s1) return;
    free(s1);
}

template <typename T>
void gtc_trans_naive_run(gtc_trans *transfer,
                         MPI_Comm comm, T *data,
                         const int strides[4]) {
    gtc_grid *g = transfer->grid;
    int n = g->num_overlaps;
    bool is_sender = (g->my_color == transfer->sender_color);

    int send_count = 0, recv_count = 0;
    int total_send = 0, total_recv = 0;
    for (int i = 0; i < n; i++) {
        int pc = g->overlaps[i].count;
        if (is_sender)
            { send_count++; total_send += pc; }
        else
            { recv_count++; total_recv += pc; }
    }

    T   *send_buf = nullptr;
    int *send_off = nullptr;
    MPI_Request *send_reqs = nullptr;

    T   *recv_buf = nullptr;
    int *recv_off = nullptr;
    MPI_Request *recv_reqs = nullptr;

    if (send_count > 0) {
        send_buf  = (T *)malloc(total_send * sizeof(T));
        send_off  = (int *)malloc(n * sizeof(int));
        send_reqs = (MPI_Request *)malloc(send_count * sizeof(MPI_Request));
        int off = 0, si = 0;
        for (int i = 0; i < n; i++) {
            send_off[i] = off;
            pack_overlap<T>(data,
                            g->xst, g->yst, g->zst, g->wst,
                            strides,
                            &g->overlaps[i], &send_buf[off]);
            off += g->overlaps[i].count;
        }
        for (int i = 0; i < n; i++) {
            int pc = g->overlaps[i].count;
            MPI_Isend(&send_buf[send_off[i]], pc * sizeof(T), MPI_BYTE,
                      g->overlaps[i].rank, 8203, comm,
                      &send_reqs[si++]);
        }
    }

    if (recv_count > 0) {
        recv_buf  = (T *)malloc(total_recv * sizeof(T));
        recv_off  = (int *)malloc(n * sizeof(int));
        recv_reqs = (MPI_Request *)malloc(recv_count * sizeof(MPI_Request));
        int off = 0, ri = 0;
        for (int i = 0; i < n; i++) {
            recv_off[i] = off;
            off += g->overlaps[i].count;
        }
        for (int i = 0; i < n; i++) {
            int pc = g->overlaps[i].count;
            MPI_Irecv(&recv_buf[recv_off[i]], pc * sizeof(T), MPI_BYTE,
                      g->overlaps[i].rank, 8203, comm,
                      &recv_reqs[ri++]);
        }
    }

    if (recv_count > 0) {
        MPI_Waitall(recv_count, recv_reqs, MPI_STATUSES_IGNORE);
        for (int i = 0; i < n; i++) {
            unpack_overlap<T>(&recv_buf[recv_off[i]], data,
                              g->xst, g->yst, g->zst, g->wst,
                              strides,
                              &g->overlaps[i]);
        }
        free(recv_buf);
        free(recv_off);
        free(recv_reqs);
    }

    if (send_count > 0) {
        MPI_Waitall(send_count, send_reqs, MPI_STATUSES_IGNORE);
        free(send_buf);
        free(send_off);
        free(send_reqs);
    }
}

template void gtc_trans_naive_run<float>(gtc_trans*, MPI_Comm, float*, const int[4]);
template void gtc_trans_naive_run<double>(gtc_trans*, MPI_Comm, double*, const int[4]);
template void gtc_trans_naive_run<int8_t>(gtc_trans*, MPI_Comm, int8_t*, const int[4]);
template void gtc_trans_naive_run<int16_t>(gtc_trans*, MPI_Comm, int16_t*, const int[4]);
template void gtc_trans_naive_run<int32_t>(gtc_trans*, MPI_Comm, int32_t*, const int[4]);
template void gtc_trans_naive_run<int64_t>(gtc_trans*, MPI_Comm, int64_t*, const int[4]);
