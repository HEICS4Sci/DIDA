#pragma once
/* mstage descriptors, action tables and the routing cores of the default
 * 3stage grouping ("3stage+fastsetup+color:<fwd>").
 *
 * The types live here and the routing cores live in src/mstage_route.cpp so
 * that two transports share them:
 *   - src/trans_mstage.cpp: the MPI transport (Isend/Irecv per peer group);
 *   - src/trans_fe.cpp:    the FusionEngine put/get transport (two MPI tasks
 *                          without a common communicator).
 * Nothing in this header or in mstage_route.cpp calls MPI. A transport owns rank
 * discovery, descriptor exchange, timing and the data movement; it hands the
 * cores a gtc_grid whose my_rank / world_size / all_colors / all_grids are
 * already filled. Ranks are numbered in one logical space on both sides. */

#include <algorithm>
#include <cassert>
#include <cmath>
#include <string>
#include <vector>

#include "trans.h"

#define GTC_MSTAGE_MAX_STAGES    8
#define GTC_MSTAGE_MAX_CHAIN_LEN (GTC_MSTAGE_MAX_STAGES + 1)

struct gtc_mstage_desc {
    static constexpr int SERIALIZED_SIZE = 2 + GTC_MSTAGE_MAX_CHAIN_LEN;

    int payload_count;                      /* overlap 区域的数据元素数量 */
    int chain_len;                          /* chain 中 rank 的总数（含 src 和 dst） */
    int chain[GTC_MSTAGE_MAX_CHAIN_LEN];   /* 完整路由路径 [src, hop1, ..., hopN, dst] */
    gtc_grid_overlap *ovlp;                 /* 对应的 grid overlap；
                                               仅 sender 的 sm->setup_descs 有意义，其余为 nullptr */

    int hop(int i) const { return (i >= 0 && i < chain_len) ? chain[i] : -1; }

    void serialize(int *buf) const {
        buf[0] = payload_count;
        buf[1] = chain_len;
        memcpy(&buf[2], chain, GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
    }

    static gtc_mstage_desc deserialize(const int *buf) {
        gtc_mstage_desc d;
        d.payload_count = buf[0];
        d.chain_len = buf[1];
        memcpy(d.chain, &buf[2], GTC_MSTAGE_MAX_CHAIN_LEN * sizeof(int));
        d.ovlp = nullptr;
        return d;
    }
};

enum gtc_mstage_action_type { PACK_SEND, FWD_SEND, FWD_RECV, RECV_UNPACK };

struct gtc_mstage_action {
    int peer_rank;
    int payload_count;
    int src_rank, dst_rank;
    gtc_mstage_action_type type;
    union {
        struct { gtc_grid_overlap *ovlp; } pack_send;
        struct { int fwd_buf_idx; }        fwd_send;
        struct { int fwd_buf_idx; }        fwd_recv;
        struct { gtc_grid_overlap *ovlp; } recv_unpack;
    };
};

struct gtc_mstage_peer_group {
    int peer_rank;
    int buf_offset;
    int total_count;
};

struct gtc_mstage_stage_info {
    std::vector<gtc_mstage_action> sends;
    std::vector<int> send_buf_offsets;
    int total_send_size;

    std::vector<gtc_mstage_action> recvs;
    std::vector<int> recv_buf_offsets;
    int total_recv_size;

    std::vector<gtc_mstage_peer_group> send_peers;
    std::vector<gtc_mstage_peer_group> recv_peers;
};

struct gtc_trans_mstage {
    std::string style_name;

    /* set_peer_chain storage (sender only) */
    std::vector<gtc_mstage_desc> setup_descs;

    /* computed during setup */
    int num_stages;
    std::vector<gtc_mstage_stage_info> stages;

    /* descriptors received by intermediates / receiver during setup, grouped by stage */
    std::vector<std::vector<gtc_mstage_desc>> intermediate_descs;

    /* pre-allocated buffers (setup-time allocation, reused across runs) */
    void *buf = nullptr;    /* single allocation backing send/recv/fwd bufs */
    std::vector<void *> send_bufs;  /* [num_stages] */
    std::vector<void *> recv_bufs;  /* [num_stages] */
    std::vector<void *> fwd_bufs;   /* per intermediate chain passing through this rank */
    std::vector<int>    fwd_sizes;  /* payload_count for each fwd_buf entry */

    bool use_persistent_buffer = false;
    int fwd_color = -1;        /* -1: select forwarders from all ranks; >=0: only from ranks with this color */
    int num_comm_windows = 1;  /* flow control: split comm pairs into N windows via deterministic hash */
};

/* Grouping of calc_3stage_grouping_chains / distribute_chain_descriptors_3stage_grouping_fast. */
struct gtc_mstage3_params {
    int S, R;                        /* sender and receiver counts */
    int Gs1, Gs2;                    /* ceil(cbrt(S)) twice: sender super- and sub-group counts */
    int total_sender_subgroups;      /* Gs1 * Gs2 */
    int sgrp_size;                   /* ceil(S / total_sender_subgroups) */
    int Gr1, Gr2;                    /* ceil(cbrt(R)) twice */
    int total_receiver_subgroups;    /* Gr1 * Gr2 */
    int rgrp_size;                   /* ceil(R / total_receiver_subgroups) */
    int fwd1_slots;                  /* total_sender_subgroups * Gr1 */
    int fwd2_slots;                  /* Gs1 * total_receiver_subgroups */
    int pool_size;                   /* ranks with color == fwd_color, or world_size when fwd_color < 0 */
};

gtc_mstage3_params gtc_mstage3_grouping(const int *all_colors, int world_size,
                                        int sender_color, int recv_color, int fwd_color);

/* Forwarders of slot k are pool[floor(k * pool_size / num_fwds)], the pool being
 * the ranks of pool_color in ascending rank order. */
std::vector<int> gtc_mstage_fwd_ranks(const int *all_colors, int world_size,
                                      int pool_color, int num_fwds);

/* Element count of the intersection of two rank boxes; 0 when any dimension is empty. */
int gtc_mstage_overlap_count(const int *all_grids, int rank_a, int rank_b);

/* Chain of every non-empty (sender, receiver) intersection, sender ranks only. */
void gtc_mstage3_sender_chains(gtc_trans_mstage *sm, const gtc_grid *g,
                               int sender_color, int recv_color);

/* Full-chain descriptors seen by this rank as fwd1, fwd2 and final receiver. */
void gtc_mstage3_local_descs(gtc_trans_mstage *sm, const gtc_grid *g,
                             int sender_color, int recv_color);

/* rev = src with every chain reversed (the former receiver becomes the sender). */
void gtc_mstage_reverse(gtc_trans_mstage *rev, const gtc_trans_mstage *src, const gtc_grid *g,
                        int rev_sender_color, int src_sender_color);

/* build_chain_actions in three MPI-free steps: action lists, sorted layout with
 * buffer offsets and per-peer groups, then the sender's overlap coverage check. */
void gtc_mstage_actions_build(gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank);
void gtc_mstage_actions_layout(gtc_trans_mstage *sm);
void gtc_mstage_actions_verify(const gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank);
void gtc_mstage_build_actions(gtc_trans_mstage *sm, const gtc_grid *g, int is_sender, int world_rank);

/* Send/recv/fwd buffer block of one plan (src/trans_mstage.cpp). The caller keeps
 * the plan until deallocate_buffers; the MPI transport calls both around every run. */
void allocate_buffers(gtc_trans_mstage *sm, size_t element_size);
void deallocate_buffers(gtc_trans_mstage *sm);
