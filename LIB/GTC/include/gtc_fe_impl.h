#pragma once
/* Private layout of the FusionEngine transport handle and the helpers shared
 * by src/trans_fe.cpp (handshake, create) and src/trans_fe_run.cpp (run, final,
 * destroy). Not part of the Fortran-facing API in gtc_fe.h. */

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "gtc_fe.h"

#ifdef WITH_FE_SDK
#include "fusionengine_data.h"
#include "gtc_plan.h"
#endif

struct gtc_fe {
    int role = GTC_FE_ROLE_DA;
    int rank = 0, size = 1;
    int gid = 0;                     /* DA i -> i, NN j -> D + j */
    int da_procs = 0, nn_procs = 0;
    int da_color = 0, nn_color = 0;
    int type_code = GTC_FE_TYPE_F32;
    int n_init = 0, n_cycles = 0, n_events = 0, events_done = 0;
    int sync_mode = GTC_FE_SYNC_STAGE;
    int slots = 1;
    int generation[2] = {0, 0};  /* every fixed edge occurs once per invocation of its plan */
    int verbose = 0;
    int box[8] = {0, 0, 0, 0, 0, 0, 0, 0};   /* xst xed yst yed zst zed wst wed */
    long long cross_pairs = 0;       /* non-empty NN x DA intersections per plan */
    bool final_done = false;
    int failed = GTC_FE_OK;
    char error[1024] = "";
    /* statistics, seconds via CLOCK_MONOTONIC */
    long long n_put = 0, n_get = 0, bytes_put = 0, bytes_get = 0;
    double t_pack = 0, t_put = 0, t_get = 0, t_fwd = 0, t_unpack = 0, t_sync = 0;
#ifdef WITH_FE_SDK
    fs_data_client *client = nullptr;
    double wait_seconds = 600.0;
    uint64_t host = 0;               /* FNV-1a of the hostname */
    char host_name[256] = "";
    int node_index = -1;
    double node_capacity = 0.0;      /* bytes, 0 when unknown */
    double max_value_bytes = 0.0;   /* bytes, 0 when unknown */
    gtc_plan plan;
#endif
};

/* Every key of this transport lives under one prefix inside the coupled
 * group's namespace, which the Engine derives per workflow. */
#define GTC_FE_KEY(...) "gtc3/" __VA_ARGS__

namespace gtc_fe_detail {

/* Retain the stage/event wire values, including for old binaries. */
inline int sync_code(const gtc_fe *fe)
{
    if (fe->sync_mode == GTC_FE_SYNC_SHM) return 10;  /* distinct from slot depths 1,2,4,8 */
    return fe->sync_mode == GTC_FE_SYNC_SLOTS ? 1 + fe->slots : fe->sync_mode;
}

const double MAGIC = 20261217.0;
const int VERSION = 1;

double now_seconds();
/* Records "message" on the handle, prints it and returns code; the first code
 * sticks, later calls only extend the text. */
int fail(gtc_fe *fe, int code, const char *fmt, ...);

#ifdef WITH_FE_SDK
/* Wall-clock "YYYY-MM-DD HH:MM:SS.mmm" in local time, for the log lines below:
   the coupler's own region lines carry the same stamp, so the two interleave. */
void log_stamp(char *buffer, size_t size);
#endif

/* Every diagnostic line of the transport starts with its wall-clock time. */
#define GTC3_LOG(...)                                        \
    do {                                                     \
        char stamp_[40];                                     \
        gtc_fe_detail::log_stamp(stamp_, sizeof stamp_);     \
        fprintf(stderr, "[gtc3 %s] ", stamp_);               \
        fprintf(stderr, __VA_ARGS__);                        \
        fputc('\n', stderr);                                 \
        fflush(stderr);                                      \
    } while (0)

#ifdef WITH_FE_SDK
const int REG_LEN = 25;        /* reg/<gid>, one f64 per field */
const int MAN_LEN = 24;        /* manifest */
const int READY_LEN = 12;      /* ready/<gid> */
const int STATUS_LEN = 8;      /* start */
const int TOKEN_LEN = 4;       /* up/<gid>, go/<gid> */
const int FINAL_LEN = 4;       /* final/<gid> */
const int WHY_LEN = 150;       /* DA0's failure text, 7 ASCII chars per f64 */
const int TABLE_COLS = 9;      /* color + xst xed yst yed zst zed wst wed */
const int EDGE_COLS = 8;       /* plan stage dir me peer src dst count */
/* Rows per shard of the published tables. DA0 states both in its manifest and
   ready records and every reader takes them from there, so the compile-time
   values only have to agree with the writer; the mock test lowers them to
   force many shards. */
#ifndef GTC3_TABLE_ROWS
#define GTC3_TABLE_ROWS 64      /* grid table rows per shard */
#endif
#ifndef GTC3_EDGE_ROWS
#define GTC3_EDGE_ROWS 256     /* edge rows per shard */
#endif
const int TABLE_ROWS = GTC3_TABLE_ROWS;
const int EDGE_ROWS = GTC3_EDGE_ROWS;
const long long MAX_ROWS = 4000000;      /* sanity bound on one rank's action count */
const long long FRAME_HEADER = 32;       /* fs_array_size of a 1-D frame */
const uint64_t FNV_BASIS = 1469598103934665603ULL;
const char PLAN_NAME[2][4] = {"n2d", "d2n"};

/* Adds context to the message a failed SDK call already left behind. */
int fail_after(gtc_fe *fe, int code, const char *what, int gid);
/* Field data: count elements of the registered precision (F32 or F64). */
int sdk_put(gtc_fe *fe, const char *key, const void *data, long long count, int type_code,
            int *occupied = nullptr);
/* Always waits (bounded by wait_seconds); consume=1 removes the key. */
int sdk_get(gtc_fe *fe, const char *key, void *data, long long count, int consume, int type_code);
/* Control records are always f64, whatever the field precision is. */
int put_record(gtc_fe *fe, const char *key, const double *record, int len);
int get_record(gtc_fe *fe, const char *key, double *record, int len, int consume);
uint32_t low32(uint64_t value);
uint32_t high32(uint64_t value);
/* Integer environment variable; false when unset or not a plain integer. */
bool env_int(const char *name, long long *out);
/* Event index -> (plan, kind, step): INIT first when the NN side provides the
 * initial members, then D2N(1), N2D(1), D2N(2), ... , D2N(T). */
void expected_event(const gtc_fe *fe, int index, int *plan, int *kind, int *seq);

/* The whole handshake of gtc_fe_create: registration, grid table, plans,
 * ready, edge pairing and start. Leaves the plan buffers allocated. */
int handshake(gtc_fe *fe);
#endif

}  // namespace gtc_fe_detail
