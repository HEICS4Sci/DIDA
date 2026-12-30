/* FusionEngine put/get transport for GTC's default 3stage grouping ("gtc3"):
 * the shared handle helpers and the handshake of gtc_fe_create. The data path
 * is in src/trans_fe_run.cpp. The protocol follows
 * doc/03-耦合对比/gtc-fe-independent-mpi-design.md:
 *
 *   reg/<gid>              every rank publishes its box and configuration
 *   grid/0/<part>, manifest
 *                          DA0 publishes the checked grid table
 *   edges/<gid>/<part>, ready/<gid>
 *                          every rank rebuilds the native plans and publishes
 *                          its own actions; DA0 pairs every edge, checks the
 *                          node pools and frees the static table
 *   start                  DA0 releases the group (status 0 plus a "why" text
 *                          when it stopped the handshake)
 *
 * Built with WITH_FE_SDK against the Engine's native SDK; without it the entry
 * points here report GTC_FE_E_NOSDK, so the native GTC build still links and a
 * namelist asking for gtc3 fails with an actionable message. */

#include "gtc_fe_impl.h"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <exception>
#include <map>
#include <new>
#include <string>
#include <vector>

namespace gtc_fe_detail {

double now_seconds()
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int fail(gtc_fe *fe, int code, const char *fmt, ...)
{
    char body[896];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(body, sizeof body, fmt, ap);
    va_end(ap);
    snprintf(fe->error, sizeof fe->error, "[gtc3 %s rank %d gid %d] %s",
             fe->role == GTC_FE_ROLE_DA ? "da" : "nn", fe->rank, fe->gid, body);
    fprintf(stderr, "%s\n", fe->error);
    fflush(stderr);
    if (fe->failed == GTC_FE_OK) fe->failed = code;
    return code;
}

#ifdef WITH_FE_SDK

void log_stamp(char *buffer, size_t size)
{
    struct timespec ts;
    struct tm local_time;
    clock_gettime(CLOCK_REALTIME, &ts);
    localtime_r(&ts.tv_sec, &local_time);
    snprintf(buffer, size, "%04d-%02d-%02d %02d:%02d:%02d.%03ld",
             local_time.tm_year + 1900, local_time.tm_mon + 1, local_time.tm_mday,
             local_time.tm_hour, local_time.tm_min, local_time.tm_sec,
             (long)(ts.tv_nsec / 1000000));
}

/* ---- small utilities ------------------------------------------------------ */

bool env_int(const char *name, long long *out)
{
    const char *value = getenv(name);
    if (!value || !*value) return false;
    char *end = NULL;
    const long long parsed = strtoll(value, &end, 10);
    if (end == value) return false;
    while (*end == ' ' || *end == '\t' || *end == '\n') end++;
    if (*end) return false;
    *out = parsed;
    return true;
}

bool env_positive(const char *name, double *out)
{
    const char *value = getenv(name);
    if (!value || !*value) return false;
    char *end = NULL;
    const double parsed = strtod(value, &end);
    if (end == value) return false;
    while (*end == ' ' || *end == '\t' || *end == '\n') end++;
    if (*end || !(parsed > 0.0)) return false;
    *out = parsed;
    return true;
}

uint64_t fnv1a64(uint64_t hash, const void *data, size_t bytes)
{
    const unsigned char *p = (const unsigned char *)data;
    for (size_t i = 0; i < bytes; i++) {
        hash ^= p[i];
        hash *= 1099511628211ULL;
    }
    return hash;
}

uint64_t digest_ints(uint64_t hash, const int *values, size_t count)
{
    for (size_t i = 0; i < count; i++) {
        const uint32_t little = (uint32_t)values[i];
        const unsigned char bytes[4] = {(unsigned char)little, (unsigned char)(little >> 8),
                                        (unsigned char)(little >> 16), (unsigned char)(little >> 24)};
        hash = fnv1a64(hash, bytes, 4);
    }
    return hash;
}

uint32_t low32(uint64_t value) { return (uint32_t)(value & 0xFFFFFFFFULL); }
uint32_t high32(uint64_t value) { return (uint32_t)(value >> 32); }

/* Free text over an f64 array: seven 7-bit ASCII characters per value. */
void text_to_record(const char *text, double *record, int len)
{
    const size_t length = strlen(text);
    for (int i = 0; i < len; i++) {
        uint64_t packed = 0;
        for (int k = 6; k >= 0; k--) {
            const size_t position = (size_t)i * 7 + (size_t)k;
            unsigned char c = position < length ? (unsigned char)text[position] : (unsigned char)' ';
            if (c < 0x20 || c > 0x7E) c = '?';
            packed = (packed << 7) | (uint64_t)(c & 0x7F);
        }
        record[i] = (double)packed;   /* < 2^49, exact */
    }
}

std::string record_to_text(const double *record, int len)
{
    std::string text;
    for (int i = 0; i < len; i++) {
        uint64_t packed = (uint64_t)record[i];
        if (packed == 0) break;
        for (int k = 0; k < 7; k++) {
            const unsigned char c = (unsigned char)(packed & 0x7F);
            packed >>= 7;
            if (c == 0) break;
            text.push_back((char)c);
        }
    }
    while (!text.empty() && text[text.size() - 1] == ' ') text.erase(text.size() - 1);
    return text;
}

int shard_count(long long rows, long long per_shard)
{
    return (int)((rows + per_shard - 1) / per_shard);
}

void expected_event(const gtc_fe *fe, int index, int *plan, int *kind, int *seq)
{
    if (fe->n_init && index == 0) {
        *plan = GTC_FE_PLAN_N2D;
        *kind = GTC_FE_EVENT_INIT;
        *seq = 0;
        return;
    }
    const int k = index - fe->n_init;   /* D2N(1), N2D(1), D2N(2), ... , D2N(T) */
    *plan = (k % 2 == 0) ? GTC_FE_PLAN_D2N : GTC_FE_PLAN_N2D;
    *kind = GTC_FE_EVENT_CYCLE;
    *seq = k / 2 + 1;
}

/* ---- native SDK wrappers --------------------------------------------------
 * Integers travel as f64 and stay below 2^53; every wait is bounded by
 * wait_seconds. A failed get leaves nothing to unpack: the caller returns
 * before touching its field. */

int sdk_put(gtc_fe *fe, const char *key, const void *data, long long count, int type_code,
            int *occupied)
{
    const uint64_t shape = (uint64_t)count;
    int status;
    if (occupied) {
#ifdef FS_DATA_HAS_SHM_SLOT
        if (type_code == GTC_FE_TYPE_F64)
            status = fs_data_shm_put_slot_f64(fe->client, key, (const double *)data, (size_t)count,
                                              1, &shape, FS_ORDER_C, fe->wait_seconds, occupied);
        else
            status = fs_data_shm_put_slot_f32(fe->client, key, (const float *)data, (size_t)count,
                                              1, &shape, FS_ORDER_C, fe->wait_seconds, occupied);
#else
        return fail(fe, GTC_FE_E_NOSDK, "need a FusionEngine SDK with SHM slots");
#endif
    } else if (type_code == GTC_FE_TYPE_F64)
        status = fs_data_put_f64(fe->client, key, (const double *)data, (size_t)count, 1, &shape,
                                 FS_ORDER_C, fe->wait_seconds);
    else
        status = fs_data_put_f32(fe->client, key, (const float *)data, (size_t)count, 1, &shape,
                                 FS_ORDER_C, fe->wait_seconds);
    fe->n_put++;
    fe->bytes_put += count * type_code;
    if (status == FS_DATA_OK) return GTC_FE_OK;
    return fail(fe, status == FS_DATA_TIMEOUT ? GTC_FE_E_TIMEOUT : GTC_FE_E_SDK,
                "put '%s' (%lld elements) failed: %s%s", key, count,
                fe->client ? fs_data_error_message(fe->client) : "no data client",
                fe->client && fs_data_outcome_unknown(fe->client) ? "; operation outcome is unknown"
                                                                  : "");
}

int sdk_get(gtc_fe *fe, const char *key, void *data, long long count, int consume, int type_code)
{
    const uint64_t shape = (uint64_t)count;
    int status;
    if (type_code == GTC_FE_TYPE_F64)
        status = fs_data_get_f64(fe->client, key, (double *)data, (size_t)count, 1, &shape,
                                 FS_ORDER_C, 1, consume, fe->wait_seconds);
    else
        status = fs_data_get_f32(fe->client, key, (float *)data, (size_t)count, 1, &shape,
                                 FS_ORDER_C, 1, consume, fe->wait_seconds);
    fe->n_get++;
    if (status == FS_DATA_OK) {
        fe->bytes_get += count * type_code;
        return GTC_FE_OK;
    }
    if (status == FS_DATA_TIMEOUT)
        return fail(fe, GTC_FE_E_TIMEOUT,
                    "wait for '%s' (%lld elements) expired after %.0f s; a peer may have died, "
                    "never registered or be stuck behind a different exchange mode",
                    key, count, fe->wait_seconds);
    return fail(fe, GTC_FE_E_SDK, "get '%s' (%lld elements) failed: %s", key, count,
                fe->client ? fs_data_error_message(fe->client) : "no data client");
}

int put_record(gtc_fe *fe, const char *key, const double *record, int len)
{
    return sdk_put(fe, key, record, len, GTC_FE_TYPE_F64);
}

int get_record(gtc_fe *fe, const char *key, double *record, int len, int consume)
{
    return sdk_get(fe, key, record, len, consume, GTC_FE_TYPE_F64);
}

int fail_after(gtc_fe *fe, int code, const char *what, int gid)
{
    char previous[1024];
    snprintf(previous, sizeof previous, "%s", fe->error);
    return fail(fe, code, "%s (gid %d): %.700s", what, gid, previous);
}

void find_local_node(gtc_fe *fe)
{
    const char *local = getenv("FUSIONENGINE_DATA_LOCAL_NODE_ID");
    fe->node_index = -1;
    fe->node_capacity = 0.0;
    if (!local || !*local) return;
    char name[96];
    for (int index = 0; index < 65536; index++) {
        snprintf(name, sizeof name, "FUSIONENGINE_DATA_SHM_NODE_%d_ID", index);
        const char *id = getenv(name);
        if (!id) break;                     /* the node list is dense */
        if (strcmp(id, local)) continue;
        snprintf(name, sizeof name, "FUSIONENGINE_DATA_SHM_NODE_%d_CAPACITY", index);
        env_positive(name, &fe->node_capacity);
        fe->node_index = index;
        return;
    }
}

/* ---- handshake: registration ---------------------------------------------- */

void fill_reg(const gtc_fe *fe, double *reg)
{
    for (int i = 0; i < REG_LEN; i++) reg[i] = 0;
    reg[0] = MAGIC;
    reg[1] = VERSION;
    reg[2] = fe->gid;
    reg[3] = fe->role;
    reg[4] = fe->rank;
    reg[5] = fe->size;
    for (int d = 0; d < 8; d++) reg[6 + d] = fe->box[d];
    reg[14] = low32(fe->host);
    reg[15] = high32(fe->host);
    reg[16] = fe->type_code;
    reg[17] = fe->n_init;
    reg[18] = fe->n_cycles;
    reg[19] = sync_code(fe);
    reg[20] = fe->node_index;
    reg[21] = fe->node_capacity;
    reg[22] = fe->max_value_bytes;
    reg[23] = fe->da_procs;
    reg[24] = fe->nn_procs;
}

struct registration {
    int gid, role, rank, size;
    int box[8];
    uint64_t host;
};

const char *parse_reg(const double *reg, int world, registration *out)
{
    for (int i = 0; i < REG_LEN; i++)
        if (!(reg[i] > -1e15 && reg[i] < 1e15)) return "non-finite field";
    if (reg[0] != MAGIC) return "wrong magic";
    if ((int)reg[1] != VERSION) return "wrong protocol version";
    out->gid = (int)reg[2];
    out->role = (int)reg[3];
    out->rank = (int)reg[4];
    out->size = (int)reg[5];
    for (int d = 0; d < 8; d++) out->box[d] = (int)reg[6 + d];
    out->host = ((uint64_t)(uint32_t)reg[15] << 32) | (uint64_t)(uint32_t)reg[14];
    if (out->gid < 0 || out->gid >= world) return "gid outside the group";
    return NULL;
}

/* DA0 consumes every registration and checks it against its own configuration.
 * Fills the color table (world), the grid table (world x 8), the hostname hash
 * and the node pool capacity per gid. */
int collect_registrations(gtc_fe *fe, std::vector<int> *colors, std::vector<int> *grids,
                          std::vector<uint64_t> *hosts, std::vector<double> *capacities)
{
    const int world = fe->da_procs + fe->nn_procs;
    colors->assign(world, 0);
    grids->assign((size_t)world * 8, 0);
    hosts->assign(world, 0);
    capacities->assign(world, 0.0);
    char key[96];
    for (int g = 0; g < world; g++) {
        double reg[REG_LEN] = {0};
        snprintf(key, sizeof key, GTC_FE_KEY("reg/%d"), g);
        const int rc = get_record(fe, key, reg, REG_LEN, 1);
        if (rc)
            return fail_after(fe, rc,
                               "registration missing: the other task may not run DIDA_FE_EXCHANGE=gtc3, "
                               "or DIDA_DA_STRIDE / DIDA_AI_TOTAL differ from the task sizes", g);
        registration r;
        memset(&r, 0, sizeof r);
        const char *problem = parse_reg(reg, world, &r);
        const bool da = g < fe->da_procs;
        if (!problem && r.gid != g) problem = "gid does not match its key";
        if (!problem && r.role != (da ? GTC_FE_ROLE_DA : GTC_FE_ROLE_NN))
            problem = "role does not match its gid";
        if (!problem && r.rank != (da ? g : g - fe->da_procs)) problem = "local rank does not match its gid";
        if (!problem && r.size != (da ? fe->da_procs : fe->nn_procs))
            problem = "task size differs from DIDA_DA_STRIDE / DIDA_AI_TOTAL";
        if (!problem && (int)reg[16] != fe->type_code) problem = "peers disagree on the field precision";
        if (!problem && ((int)reg[17] != fe->n_init || (int)reg[18] != fe->n_cycles))
            problem = "peers disagree on the event sequence (init_from_nn or cycle count)";
        if (!problem && (int)reg[19] != sync_code(fe))
            problem = "peers disagree on DIDA_FE_GTC3_SYNC or DIDA_FE_GTC3_SLOTS";
        if (!problem && ((int)reg[23] != fe->da_procs || (int)reg[24] != fe->nn_procs))
            problem = "peers disagree on the task sizes";
        if (!problem)
            for (int d = 0; d < 4; d++)
                if (r.box[2 * d] > r.box[2 * d + 1] + 1) problem = "malformed box";
        if (problem) return fail(fe, GTC_FE_E_PROTO, "registration of gid %d rejected: %s", g, problem);
        (*colors)[g] = da ? fe->da_color : fe->nn_color;
        for (int d = 0; d < 8; d++) (*grids)[(size_t)g * 8 + d] = r.box[d];
        (*hosts)[g] = r.host;
        (*capacities)[g] = reg[21];
    }
    return GTC_FE_OK;
}

/* Both role groups must tile one common box exactly: every element of a
 * sender is then delivered to exactly one receiver, as the couplers assume.
 * Also counts the non-empty NN x DA intersections. */
const char *check_tiling(const std::vector<int> &grids, int world, int da_procs,
                         long long *cross_pairs)
{
    long long lo[2][4], hi[2][4];
    bool any[2] = {false, false};
    long long volume[2] = {0, 0};
    for (int side = 0; side < 2; side++) {
        const int begin = side == 0 ? 0 : da_procs;
        const int end = side == 0 ? da_procs : world;
        for (int i = begin; i < end; i++) {
            const int *box = &grids[(size_t)i * 8];
            long long vol = 1;
            for (int d = 0; d < 4; d++) {
                const long long extent = (long long)box[2 * d + 1] - box[2 * d] + 1;
                if (extent < 0) return "a box has a negative extent";
                vol *= extent;
            }
            volume[side] += vol;
            if (vol == 0) continue;            /* an explicitly empty box tiles nothing */
            for (int d = 0; d < 4; d++) {
                if (!any[side]) {
                    lo[side][d] = box[2 * d];
                    hi[side][d] = box[2 * d + 1];
                } else {
                    if (box[2 * d] < lo[side][d]) lo[side][d] = box[2 * d];
                    if (box[2 * d + 1] > hi[side][d]) hi[side][d] = box[2 * d + 1];
                }
            }
            any[side] = true;
        }
    }
    if (!any[0] || !any[1]) return "one role has no non-empty box";
    long long common = 1;
    for (int d = 0; d < 4; d++) {
        if (lo[0][d] != lo[1][d] || hi[0][d] != hi[1][d])
            return "the DA boxes and the NN boxes cover different global grids";
        common *= hi[0][d] - lo[0][d] + 1;
    }
    if (volume[0] != common || volume[1] != common)
        return "the boxes of one role do not cover their global grid exactly once";
    /* Equal volumes under a common bounding box can still hide an overlap on
     * one side; every pair of the same role must be disjoint. */
    for (int side = 0; side < 2; side++) {
        const int begin = side == 0 ? 0 : da_procs;
        const int end = side == 0 ? da_procs : world;
        for (int i = begin; i < end; i++)
            for (int j = i + 1; j < end; j++) {
                bool disjoint = false;
                for (int d = 0; d < 4 && !disjoint; d++)
                    if (grids[(size_t)i * 8 + 2 * d] > grids[(size_t)j * 8 + 2 * d + 1] ||
                        grids[(size_t)j * 8 + 2 * d] > grids[(size_t)i * 8 + 2 * d + 1])
                        disjoint = true;
                if (!disjoint) return "two boxes of the same role overlap";
            }
    }
    long long pairs = 0;
    for (int i = 0; i < da_procs; i++)
        for (int j = da_procs; j < world; j++)
            if (gtc_mstage_overlap_count(grids.data(), i, j) > 0) pairs++;
    *cross_pairs = pairs;
    return NULL;
}

/* ---- handshake: sharded tables ---------------------------------------------
 * A variable-length table is a fixed-size record holding its row count followed
 * by fixed-size shards, because a get has to name the stored shape exactly. */

int publish_shards(gtc_fe *fe, const char *prefix, int cols, int rows_per_shard,
                   const std::vector<int> &rows_flat, long long total_rows)
{
    const int count = shard_count(total_rows, rows_per_shard);
    std::vector<double> shard((size_t)rows_per_shard * cols, 0.0);
    char key[96];
    for (int k = 0; k < count; k++) {
        std::fill(shard.begin(), shard.end(), 0.0);
        for (int r = 0; r < rows_per_shard; r++) {
            const long long row = (long long)k * rows_per_shard + r;
            if (row >= total_rows) break;
            for (int c = 0; c < cols; c++)
                shard[(size_t)r * cols + c] = rows_flat[(size_t)row * cols + c];
        }
        snprintf(key, sizeof key, "%s%d", prefix, k);
        const int rc = put_record(fe, key, shard.data(), (int)shard.size());
        if (rc) return rc;
    }
    return GTC_FE_OK;
}

int fetch_shards(gtc_fe *fe, const char *prefix, int cols, int rows_per_shard,
                 long long total_rows, int consume, std::vector<int> *rows_flat)
{
    rows_flat->assign(total_rows > 0 ? (size_t)total_rows * cols : 0, 0);
    if (total_rows <= 0) return GTC_FE_OK;
    std::vector<double> shard((size_t)rows_per_shard * cols, 0.0);
    char key[96];
    const int count = shard_count(total_rows, rows_per_shard);
    for (int k = 0; k < count; k++) {
        std::fill(shard.begin(), shard.end(), 0.0);
        snprintf(key, sizeof key, "%s%d", prefix, k);
        const int rc = get_record(fe, key, shard.data(), (int)shard.size(), consume);
        if (rc) return rc;
        for (int r = 0; r < rows_per_shard; r++) {
            const long long row = (long long)k * rows_per_shard + r;
            if (row >= total_rows) break;
            for (int c = 0; c < cols; c++)
                (*rows_flat)[(size_t)row * cols + c] = (int)shard[(size_t)r * cols + c];
        }
    }
    return GTC_FE_OK;
}

/* The grid table interleaves color and bounds so that gtc_grid_finish reads the
 * same nine integers per rank as the native Allgather. */
std::vector<int> make_table(const std::vector<int> &colors, const std::vector<int> &grids)
{
    const size_t world = colors.size();
    std::vector<int> table(world * TABLE_COLS, 0);
    for (size_t i = 0; i < world; i++) {
        table[i * TABLE_COLS] = colors[i];
        for (int d = 0; d < 8; d++) table[i * TABLE_COLS + 1 + d] = grids[i * 8 + d];
    }
    return table;
}

int publish_failure(gtc_fe *fe, const char *status_key, int status_len)
{
    /* Best effort: tell the peers waiting on status_key why the handshake ended. */
    double why[WHY_LEN] = {0};
    text_to_record(fe->error[0] ? fe->error : "DA0 could not complete the handshake", why, WHY_LEN);
    (void)put_record(fe, GTC_FE_KEY("why"), why, WHY_LEN);
    double status[MAN_LEN] = {0};
    status[0] = MAGIC;
    status[1] = VERSION;
    status[2] = 0;
    status[3] = fe->failed;
    return put_record(fe, status_key, status, status_len);
}

int read_failure(gtc_fe *fe, const char *status_key)
{
    double why[WHY_LEN] = {0};
    std::string text;
    if (get_record(fe, GTC_FE_KEY("why"), why, WHY_LEN, 0) == GTC_FE_OK)
        text = record_to_text(why, WHY_LEN);
    return fail(fe, GTC_FE_E_PROTO, "DA0 stopped the handshake before '%s': %s", status_key,
                text.c_str());
}

/* ---- handshake: plans, ready and edge pairing ------------------------------ */

struct edge_row {
    int plan, stage, dir, me, peer, src, dst, count;
};

bool edge_less(const edge_row &a, const edge_row &b)
{
    const int *x = &a.plan;         /* the eight ints are declared in this order */
    const int *y = &b.plan;
    for (int i = 0; i < 8; i++)
        if (x[i] != y[i]) return x[i] < y[i];
    return false;
}

uint64_t digest_edges(const std::vector<edge_row> &rows)
{
    uint64_t hash = FNV_BASIS;
    for (size_t i = 0; i < rows.size(); i++) hash = digest_ints(hash, &rows[i].plan, 8);
    return hash;
}

std::string describe(const edge_row &r)
{
    char text[160];
    snprintf(text, sizeof text, "plan %d stage %d %s me=%d peer=%d src=%d dst=%d count=%d",
             r.plan, r.stage, r.dir == 1 ? "send" : "recv", r.me, r.peer, r.src, r.dst, r.count);
    return std::string(text);
}

bool row_in_range(const edge_row &r, int world)
{
    return (r.plan == GTC_FE_PLAN_N2D || r.plan == GTC_FE_PLAN_D2N) &&
           r.stage >= 0 && r.stage <= 2 && r.dir >= 1 && r.dir <= 2 &&
           r.me >= 0 && r.me < world && r.peer >= 0 && r.peer < world &&
           r.src >= 0 && r.src < world && r.dst >= 0 && r.dst < world && r.count > 0;
}

/* Every send row needs exactly one receive row on the peer with the same chain
 * ends and element count, the three hops of a chain have to name the same
 * forwarders, and the chains have to be the non-empty intersections. */
const char *validate_edges(std::vector<edge_row> rows, int world, int da_procs,
                           long long cross_pairs, std::string *what)
{
    std::sort(rows.begin(), rows.end(), edge_less);
    long long sends = 0, recvs = 0;
    for (size_t i = 0; i < rows.size(); i++) {
        const edge_row &r = rows[i];
        if (!row_in_range(r, world)) {
            *what = "action out of range: " + describe(r);
            return what->c_str();
        }
        if (i && !edge_less(rows[i - 1], r)) {   /* sorted, so "not less" means equal */
            *what = "duplicate action: " + describe(r);
            return what->c_str();
        }
        if (r.dir == 1) sends++;
        else recvs++;
    }
    if (sends != recvs) {
        *what = "the plans list " + std::to_string(sends) + " sends but " + std::to_string(recvs) +
                " receives";
        return what->c_str();
    }
    struct chain {
        int me[3], peer[3], count[3];
        bool seen[3];
    };
    std::map<long long, chain> chains;          /* value-initialized: zeros and false */
    for (size_t i = 0; i < rows.size(); i++) {
        const edge_row &r = rows[i];
        if (r.dir != 1) continue;
        edge_row want = r;
        want.dir = 2;
        want.me = r.peer;
        want.peer = r.me;
        std::pair<std::vector<edge_row>::iterator, std::vector<edge_row>::iterator> range =
            std::equal_range(rows.begin(), rows.end(), want, edge_less);
        if (range.second - range.first != 1) {
            *what = "no single matching receive for: " + describe(r);
            return what->c_str();
        }
        chain &c = chains[((long long)r.plan << 42) | ((long long)r.src << 21) | (long long)r.dst];
        c.me[r.stage] = r.me;
        c.peer[r.stage] = r.peer;
        c.count[r.stage] = r.count;
        c.seen[r.stage] = true;
    }
    for (std::map<long long, chain>::const_iterator it = chains.begin(); it != chains.end(); ++it) {
        const chain &c = it->second;
        const long long src = (it->first >> 21) & 0x1FFFFF;
        if (!c.seen[0] || !c.seen[1] || !c.seen[2]) {
            *what = "a chain does not have three hops (src=" + std::to_string(src) + ")";
            return what->c_str();
        }
        if (c.me[0] != src || c.me[1] != c.peer[0] || c.me[2] != c.peer[1] ||
            c.peer[2] != (it->first & 0x1FFFFF)) {
            *what = "the three hops of a chain disagree (src=" + std::to_string(src) + ")";
            return what->c_str();
        }
        if (c.count[0] != c.count[1] || c.count[0] != c.count[2]) {
            *what = "the three hops of a chain carry different element counts (src=" +
                    std::to_string(src) + ")";
            return what->c_str();
        }
        if (c.peer[0] >= da_procs || c.peer[1] >= da_procs) {
            *what = "a forwarder is not a DA rank (src=" + std::to_string(src) + ")";
            return what->c_str();
        }
    }
    long long routed[2] = {0, 0};
    for (std::map<long long, chain>::const_iterator it = chains.begin(); it != chains.end(); ++it)
        routed[(it->first >> 42) & 1]++;      /* the plan bit of the key */
    if (routed[0] != cross_pairs || routed[1] != cross_pairs) {
        *what = "the plans route " + std::to_string(routed[0]) + " and " + std::to_string(routed[1]) +
                " chains but the grid has " + std::to_string(cross_pairs) +
                " non-empty intersections per plan";
        return what->c_str();
    }
    return NULL;
}

/* Builds both plans of this rank, allocates their buffers and lists its
 * actions. Everyone but DA0 then publishes the list and announces it with
 * ready/<gid>; DA0 keeps its own rows for the pairing check. */
int build_plan(gtc_fe *fe, const std::vector<int> &colors, const std::vector<int> &grids,
               uint64_t table_digest, std::vector<edge_row> *rows, long long *first_use,
               long long *steady)
{
    const int world = fe->da_procs + fe->nn_procs;
    int rc = gtc_plan_build(&fe->plan, colors.data(), grids.data(), world, fe->gid, fe->da_procs,
                            fe->nn_procs, fe->da_color, fe->nn_color, fe->type_code * 4);
    if (rc) return fail(fe, rc, "building the exchange plans failed (code %d)", rc);
    rc = gtc_plan_allocate(&fe->plan);
    if (rc) return fail(fe, rc, "allocating the plan buffers failed (code %d)", rc);

    std::vector<gtc_plan_edge> plan_rows;
    gtc_plan_edges(fe->plan, &plan_rows);
    rows->clear();
    for (size_t i = 0; i < plan_rows.size(); i++) {
        const gtc_plan_edge &e = plan_rows[i];
        const edge_row row = {e.plan, e.stage, e.dir, e.me, e.peer, e.src, e.dst, e.count};
        rows->push_back(row);
    }

    long long largest = 0;
    gtc_plan_key_bytes(fe->plan, first_use, steady, &largest);
    if (fe->sync_mode == GTC_FE_SYNC_SLOTS) {
        // Count keys by immediate peer group, not by the original endpoints
        // of a forwarded tile. A short plan may not fill (or reuse) the ring.
        *first_use = 0;
        for (int p = 0; p < 2; ++p) {
            const bool down = p == GTC_FE_PLAN_D2N;
            const auto *sm = down ? fe->plan.d2n : fe->plan.n2d;
            const int rounds = down ? fe->n_cycles : fe->n_events - fe->n_cycles;
            const int data_keys = std::min(fe->slots, rounds);
            const int free_keys = std::min(fe->slots, std::max(0, rounds - fe->slots));
            for (int s = 0; s < sm->num_stages; ++s) {
                for (const auto &pg : sm->stages[s].send_peers)
                    if (pg.peer_rank != fe->gid)
                        *first_use += data_keys * (FRAME_HEADER + (long long)pg.total_count * fe->plan.elem_size);
                for (const auto &pg : sm->stages[s].recv_peers)
                    if (pg.peer_rank != fe->gid)
                        *first_use += free_keys * (FRAME_HEADER + TOKEN_LEN * sizeof(double));
            }
        }
        *steady = 2 * *first_use;
    }
    const long long largest_frame = largest > 0 ? largest + FRAME_HEADER : 0;
    if (fe->max_value_bytes > 0 && (double)largest_frame > fe->max_value_bytes)
        return fail(fe, GTC_FE_E_CAPACITY,
                    "the largest message frame is %lld bytes but FUSIONENGINE_DATA_MAX_VALUE_BYTES "
                    "is %.0f; raise --max-value-mib", largest_frame, fe->max_value_bytes);

    const uint64_t digest = digest_edges(*rows);
    if (fe->gid != 0) {
        std::vector<int> flat;
        flat.reserve(rows->size() * 8);
        for (size_t i = 0; i < rows->size(); i++) {
            const edge_row &r = (*rows)[i];
            const int values[8] = {r.plan, r.stage, r.dir, r.me, r.peer, r.src, r.dst, r.count};
            flat.insert(flat.end(), values, values + 8);
        }
        char prefix[96];
        snprintf(prefix, sizeof prefix, GTC_FE_KEY("edges/%d/"), fe->gid);
        rc = publish_shards(fe, prefix, EDGE_COLS, EDGE_ROWS, flat, (long long)rows->size());
        if (rc) return rc;
        double ready[READY_LEN] = {0};
        ready[0] = MAGIC;
        ready[1] = VERSION;
        ready[2] = fe->gid;
        ready[3] = (double)rows->size();
        ready[4] = low32(digest);
        ready[5] = high32(digest);
        ready[6] = low32(table_digest);
        ready[7] = high32(table_digest);
        ready[8] = (double)*first_use;
        ready[9] = (double)*steady;
        ready[10] = (double)largest_frame;
        ready[11] = (double)EDGE_ROWS;          /* DA0 reads the shards with this size */
        snprintf(prefix, sizeof prefix, GTC_FE_KEY("ready/%d"), fe->gid);
        rc = put_record(fe, prefix, ready, READY_LEN);
        if (rc) return rc;
    }

    long long send_elems = 0, recv_elems = 0;
    gtc_plan_volume(fe->plan, GTC_FE_PLAN_N2D, &send_elems, &recv_elems);
    GTC3_LOG("ready role=%s rank=%d gid=%d host=%s D=%d N=%d events=%d sync=%s slots=%d "
             "cross_pairs=%lld actions=%zu n2d_send_elems=%lld n2d_recv_elems=%lld "
             "key_first=%.1fMiB key_steady=%.1fMiB max_msg=%.1fMiB",
             fe->role == GTC_FE_ROLE_DA ? "da" : "nn", fe->rank, fe->gid, fe->host_name,
             fe->da_procs, fe->nn_procs, fe->n_events,
             fe->sync_mode == GTC_FE_SYNC_STAGE ? "stage" :
             fe->sync_mode == GTC_FE_SYNC_EVENT ? "event" :
             fe->sync_mode == GTC_FE_SYNC_SHM ? "shm" : "slots",
             fe->slots, fe->cross_pairs, rows->size(),
             send_elems, recv_elems, *first_use / 1048576.0, *steady / 1048576.0,
             largest_frame / 1048576.0);
    return GTC_FE_OK;
}

/* DA0 only: consumes every ready and edge table, pairs all edges and checks
 * that each node's shared-memory pool can hold the keys first written there. */
int da0_pair(gtc_fe *fe, const std::vector<edge_row> &own, uint64_t table_digest,
             const std::vector<uint64_t> &hosts, const std::vector<double> &capacities,
             int table_shards, long long own_first, long long own_steady)
{
    const int world = fe->da_procs + fe->nn_procs;
    std::vector<edge_row> all(own);
    std::vector<long long> first_use(world, 0), steady(world, 0);
    first_use[0] = own_first;
    steady[0] = own_steady;
    char key[96], prefix[96];
    for (int g = 1; g < world; g++) {
        double ready[READY_LEN] = {0};
        snprintf(key, sizeof key, GTC_FE_KEY("ready/%d"), g);
        int rc = get_record(fe, key, ready, READY_LEN, 1);
        if (rc)
            return fail_after(fe, rc,
                               "ready missing: that rank may have died or rejected the grid table", g);
        const long long count = (long long)ready[3];
        const long long edge_rows = (long long)ready[11];     /* the writer's shard size */
        if (ready[0] != MAGIC || (int)ready[1] != VERSION || (int)ready[2] != g ||
            count < 0 || count > MAX_ROWS || edge_rows < 1 || edge_rows > 65536)
            return fail(fe, GTC_FE_E_PROTO, "ready of gid %d is malformed", g);
        if (low32(table_digest) != (uint32_t)ready[6] || high32(table_digest) != (uint32_t)ready[7])
            return fail(fe, GTC_FE_E_PROTO, "gid %d built its plan from a different grid table", g);
        std::vector<int> flat;
        snprintf(prefix, sizeof prefix, GTC_FE_KEY("edges/%d/"), g);
        rc = fetch_shards(fe, prefix, EDGE_COLS, (int)edge_rows, count, 1, &flat);
        if (rc) return fail_after(fe, rc, "edge table unreadable", g);
        std::vector<edge_row> rows;
        for (long long i = 0; i < count; i++) {
            const int *v = &flat[(size_t)i * 8];
            const edge_row row = {v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]};
            if (row.me != g)
                return fail(fe, GTC_FE_E_PROTO, "gid %d published an action of gid %d", g, row.me);
            rows.push_back(row);
        }
        const uint64_t digest = digest_edges(rows);
        if (low32(digest) != (uint32_t)ready[4] || high32(digest) != (uint32_t)ready[5])
            return fail(fe, GTC_FE_E_PROTO, "the edge table of gid %d does not match its digest", g);
        all.insert(all.end(), rows.begin(), rows.end());
        first_use[g] = (long long)ready[8];
        steady[g] = (long long)ready[9];
    }
    std::string what;
    const char *problem = validate_edges(all, world, fe->da_procs, fe->cross_pairs, &what);
    if (problem) return fail(fe, GTC_FE_E_PROTO, "the plans do not pair: %s", problem);

    /* Node pools: the first write of every key must fit. A steady state above
     * the pool still works, but later cycles pay for storage reclamation. */
    std::map<uint64_t, long long> node_first, node_steady;
    std::map<uint64_t, double> node_capacity;
    for (int g = 0; g < world; g++) {
        const uint64_t node = hosts[(size_t)g];
        node_first[node] += first_use[g];
        node_steady[node] += steady[g];
        const double capacity = capacities[(size_t)g];
        if (capacity > 0 && (node_capacity.count(node) == 0 || capacity < node_capacity[node]))
            node_capacity[node] = capacity;
    }
    const long long static_bytes =
        2LL * table_shards * (TABLE_ROWS * TABLE_COLS * 8 + FRAME_HEADER) + 65536;
    for (std::map<uint64_t, long long>::const_iterator it = node_first.begin();
         it != node_first.end(); ++it) {
        const double capacity = node_capacity.count(it->first) ? node_capacity[it->first] : 0.0;
        if (capacity <= 0) continue;
        if ((double)(it->second + static_bytes) > capacity)
            return fail(fe, GTC_FE_E_CAPACITY,
                        "node %016llx needs %.1f MiB for the first write of every key but its "
                        "shared-memory pool holds %.1f MiB; raise FE_POOL_MIB (it is split across "
                        "the nodes)", (unsigned long long)it->first,
                        (it->second + static_bytes) / 1048576.0, capacity / 1048576.0);
        if ((double)(node_steady[it->first] + static_bytes) > capacity)
            GTC3_LOG("warning: node %016llx will need %.1f MiB once every key owns "
                     "both slots but its shared-memory pool holds %.1f MiB; later cycles "
                     "then pay for storage reclamation (raise FE_POOL_MIB)",
                     (unsigned long long)it->first,
                     (node_steady[it->first] + static_bytes) / 1048576.0, capacity / 1048576.0);
    }
    return GTC_FE_OK;
}

int handshake(gtc_fe *fe)
{
    const int world = fe->da_procs + fe->nn_procs;
    char key[96];
    double reg[REG_LEN] = {0};
    fill_reg(fe, reg);
    snprintf(key, sizeof key, GTC_FE_KEY("reg/%d"), fe->gid);
    int rc = put_record(fe, key, reg, REG_LEN);
    if (rc) return rc;

    std::vector<int> colors, grids, table;
    std::vector<uint64_t> hosts;
    std::vector<double> capacities;
    uint64_t table_digest = 0;
    int table_shards = shard_count(world, TABLE_ROWS);
    if (fe->gid == 0) {
        rc = collect_registrations(fe, &colors, &grids, &hosts, &capacities);
        if (!rc) {
            const char *problem = check_tiling(grids, world, fe->da_procs, &fe->cross_pairs);
            if (problem) rc = fail(fe, GTC_FE_E_PROTO, "grid table rejected: %s", problem);
        }
        table = make_table(colors, grids);
        if (!rc) {
            table_digest = digest_ints(FNV_BASIS, table.data(), table.size());
            rc = publish_shards(fe, GTC_FE_KEY("grid/0/"), TABLE_COLS, TABLE_ROWS, table, world);
        }
        if (rc) return publish_failure(fe, GTC_FE_KEY("manifest"), MAN_LEN);
        double man[MAN_LEN] = {0};
        man[0] = MAGIC;
        man[1] = VERSION;
        man[2] = 1;                                   /* status: table published */
        man[5] = world;
        man[6] = fe->da_procs;
        man[7] = fe->nn_procs;
        man[8] = TABLE_ROWS;
        man[9] = table_shards;
        man[10] = low32(table_digest);
        man[11] = high32(table_digest);
        man[12] = (double)fe->cross_pairs;
        man[13] = sync_code(fe);
        man[14] = fe->n_events;
        man[15] = fe->type_code;
        rc = put_record(fe, GTC_FE_KEY("manifest"), man, MAN_LEN);
        if (rc) return rc;
    } else {
        double man[MAN_LEN] = {0};
        rc = get_record(fe, GTC_FE_KEY("manifest"), man, MAN_LEN, 0);
        if (rc) return rc;
        if (man[0] != MAGIC || (int)man[1] != VERSION)
            return fail(fe, GTC_FE_E_PROTO, "malformed manifest");
        if ((int)man[2] != 1) return read_failure(fe, "manifest");
        if ((int)man[5] != world || (int)man[6] != fe->da_procs || (int)man[7] != fe->nn_procs ||
            (int)man[13] != sync_code(fe) || (int)man[14] != fe->n_events ||
            (int)man[15] != fe->type_code)
            return fail(fe, GTC_FE_E_PROTO, "the manifest disagrees with this rank's configuration");
        /* The shard size is the writer's choice: take it from the manifest. */
        const int manifest_rows = (int)man[8];
        if (manifest_rows < 1 || manifest_rows > 4096)
            return fail(fe, GTC_FE_E_PROTO, "malformed manifest shard size");
        if (shard_count(world, manifest_rows) != (int)man[9])
            return fail(fe, GTC_FE_E_PROTO, "malformed manifest shard count");
        rc = fetch_shards(fe, GTC_FE_KEY("grid/0/"), TABLE_COLS, manifest_rows, world, 0, &table);
        if (rc) return rc;
        table_digest = digest_ints(FNV_BASIS, table.data(), table.size());
        if (low32(table_digest) != (uint32_t)man[10] || high32(table_digest) != (uint32_t)man[11])
            return fail(fe, GTC_FE_E_PROTO, "the grid table does not match the digest in the manifest");
        colors.assign(world, 0);
        grids.assign((size_t)world * 8, 0);
        for (int i = 0; i < world; i++) {
            colors[i] = table[(size_t)i * TABLE_COLS];
            for (int d = 0; d < 8; d++)
                grids[(size_t)i * 8 + d] = table[(size_t)i * TABLE_COLS + 1 + d];
        }
        fe->cross_pairs = (long long)man[12];
    }

    std::vector<edge_row> rows;
    long long first_use = 0, steady = 0;
    rc = build_plan(fe, colors, grids, table_digest, &rows, &first_use, &steady);
    if (rc) return rc;

    if (fe->gid == 0) {
        rc = da0_pair(fe, rows, table_digest, hosts, capacities, table_shards, first_use, steady);
        if (rc) return publish_failure(fe, GTC_FE_KEY("start"), STATUS_LEN);
        /* Every rank read the static table before it published ready, and all
         * of them have: free the pool space the table still holds. */
        std::vector<int> scratch;
        rc = fetch_shards(fe, GTC_FE_KEY("grid/0/"), TABLE_COLS, TABLE_ROWS, world, 1, &scratch);
        if (rc) return rc;
        double man[MAN_LEN] = {0};
        rc = get_record(fe, GTC_FE_KEY("manifest"), man, MAN_LEN, 1);
        if (rc) return rc;
        double start[STATUS_LEN] = {0};
        start[0] = MAGIC;
        start[1] = VERSION;
        start[2] = 1;                                 /* status: go */
        start[5] = sync_code(fe);
        start[6] = fe->n_events;
        start[7] = (double)fe->cross_pairs;
        return put_record(fe, GTC_FE_KEY("start"), start, STATUS_LEN);
    }
    double start[STATUS_LEN] = {0};
    rc = get_record(fe, GTC_FE_KEY("start"), start, STATUS_LEN, 0);
    if (rc) return rc;
    if (start[0] != MAGIC || (int)start[1] != VERSION)
        return fail(fe, GTC_FE_E_PROTO, "malformed start");
    if ((int)start[2] != 1) return read_failure(fe, "start");
    if ((int)start[5] != sync_code(fe) || (int)start[6] != fe->n_events)
        return fail(fe, GTC_FE_E_PROTO, "start disagrees with this rank's configuration");
    return GTC_FE_OK;
}

#endif  /* WITH_FE_SDK */

}  // namespace gtc_fe_detail

using gtc_fe_detail::fail;
#ifdef WITH_FE_SDK
using gtc_fe_detail::env_int;
using gtc_fe_detail::env_positive;
using gtc_fe_detail::find_local_node;
using gtc_fe_detail::fnv1a64;
using gtc_fe_detail::handshake;
using gtc_fe_detail::now_seconds;
using gtc_fe_detail::FNV_BASIS;
#endif

extern "C" {

gtc_fe *gtc_fe_create(int role, int rank, int size, int da_procs, int nn_procs,
                      int da_color, int nn_color,
                      int xst, int xed, int yst, int yed, int zst, int zed, int wst, int wed,
                      int type_code, int n_init, int n_cycles, int *status)
{
    gtc_fe *fe = new (std::nothrow) gtc_fe();
    if (!fe) {
        if (status) *status = GTC_FE_E_MEMORY;
        return NULL;
    }
    int rc = GTC_FE_OK;
    fe->role = role;
    fe->rank = rank;
    fe->size = size;
    fe->da_procs = da_procs;
    fe->nn_procs = nn_procs;
    fe->da_color = da_color;
    fe->nn_color = nn_color;
    fe->type_code = type_code;
    fe->n_init = n_init;
    fe->n_cycles = n_cycles;
    fe->n_events = n_init + (n_cycles > 0 ? 2 * n_cycles - 1 : 0);
    fe->box[0] = xst; fe->box[1] = xed; fe->box[2] = yst; fe->box[3] = yed;
    fe->box[4] = zst; fe->box[5] = zed; fe->box[6] = wst; fe->box[7] = wed;
    if (da_procs > 0 && rank >= 0) fe->gid = role == GTC_FE_ROLE_DA ? rank : da_procs + rank;

    if (role != GTC_FE_ROLE_DA && role != GTC_FE_ROLE_NN)
        rc = fail(fe, GTC_FE_E_ARG, "unknown role %d (expected %d for DA or %d for NN)", role,
                  GTC_FE_ROLE_DA, GTC_FE_ROLE_NN);
    else if (da_procs < 1 || nn_procs < 1)
        rc = fail(fe, GTC_FE_E_ARG, "invalid task sizes D=%d N=%d", da_procs, nn_procs);
    else if (size < 1 || rank < 0 || rank >= size)
        rc = fail(fe, GTC_FE_E_ARG, "invalid rank %d of %d", rank, size);
    else if (size != (role == GTC_FE_ROLE_DA ? da_procs : nn_procs))
        rc = fail(fe, GTC_FE_E_ENV,
                  "this task has %d ranks but the launcher announced D=%d (DIDA_DA_STRIDE) and N=%d "
                  "(DIDA_AI_TOTAL)", size, da_procs, nn_procs);
    else if (type_code != GTC_FE_TYPE_F32 && type_code != GTC_FE_TYPE_F64)
        rc = fail(fe, GTC_FE_E_ARG, "unknown element type code %d", type_code);
    else if (n_init < 0 || n_init > 1 || n_cycles < 0 || n_init + n_cycles < 1)
        rc = fail(fe, GTC_FE_E_ARG, "invalid event sequence: n_init=%d n_cycles=%d", n_init, n_cycles);
#ifdef WITH_FE_SDK
    if (!rc) {
        if (gethostname(fe->host_name, sizeof fe->host_name - 1) != 0)
            snprintf(fe->host_name, sizeof fe->host_name, "unknown");
        fe->host_name[sizeof fe->host_name - 1] = '\0';
        fe->host = fnv1a64(FNV_BASIS, fe->host_name, strlen(fe->host_name));
        long long value = 0;
        double number = 0.0;
        const char *sync = getenv("DIDA_FE_GTC3_SYNC");
        if (sync && !strcmp(sync, "event")) fe->sync_mode = GTC_FE_SYNC_EVENT;
        else if (sync && !strcmp(sync, "shm")) {
#ifdef FS_DATA_HAS_SHM_SLOT
            fe->sync_mode = GTC_FE_SYNC_SHM;
            if (getenv("DIDA_FE_GTC3_SLOTS") &&
                (!env_int("DIDA_FE_GTC3_SLOTS", &value) || value != 1))
                rc = fail(fe, GTC_FE_E_ENV, "DIDA_FE_GTC3_SYNC=shm requires exactly one slot");
#else
            rc = fail(fe, GTC_FE_E_NOSDK, "DIDA_FE_GTC3_SYNC=shm requires an SDK with SHM slots");
#endif
        }
        else if (sync && !strcmp(sync, "slots")) {
            fe->sync_mode = GTC_FE_SYNC_SLOTS;
            fe->slots = 2;
            if (getenv("DIDA_FE_GTC3_SLOTS")) {
                if (!env_int("DIDA_FE_GTC3_SLOTS", &value) ||
                    (value != 1 && value != 2 && value != 4 && value != 8))
                    rc = fail(fe, GTC_FE_E_ENV, "DIDA_FE_GTC3_SLOTS must be 1, 2, 4 or 8");
                else
                    fe->slots = (int)value;
            }
        }
        else if (sync && *sync && strcmp(sync, "stage"))
            rc = fail(fe, GTC_FE_E_ENV, "invalid DIDA_FE_GTC3_SYNC='%s' (stage/event/slots/shm)", sync);
        if (!rc && env_positive("DIDA_FE_WAIT", &number)) fe->wait_seconds = number;
        if (!rc && env_int("DIDA_FE_GTC3_VERBOSE", &value)) fe->verbose = value != 0;
        if (!rc) {
            find_local_node(fe);
            env_positive("FUSIONENGINE_DATA_MAX_VALUE_BYTES", &fe->max_value_bytes);
        }
        if (!rc) {
            const double begin = now_seconds();
            const int opened = fs_data_open_from_env(0, &fe->client);
            if (opened != FS_DATA_OK)
                rc = fail(fe, GTC_FE_E_OPEN, "native data client open failed: %s",
                          fe->client ? fs_data_error_message(fe->client) : "no handle returned");
            else {
                try {
                    rc = handshake(fe);
#ifdef DIDA_GTC_TRACE
                    fprintf(stderr, "[gtc-setup] %.9f %.9f\n", begin, now_seconds());
#endif
                } catch (const std::exception &error) {
                    rc = fail(fe, GTC_FE_E_MEMORY, "handshake raised %s", error.what());
                } catch (...) {
                    rc = fail(fe, GTC_FE_E_MEMORY, "handshake raised an unknown exception");
                }
            }
            if (!rc)
                GTC3_LOG("start role=%s rank=%d gid=%d host=%s node=%d wait=%.0fs setup=%.3fs",
                         fe->role == GTC_FE_ROLE_DA ? "da" : "nn", fe->rank, fe->gid,
                         fe->host_name, fe->node_index, fe->wait_seconds, now_seconds() - begin);
        }
    }
#else
    rc = fail(fe, GTC_FE_E_NOSDK,
              "DIDA_FE_EXCHANGE=gtc3 needs dida built with the FusionEngine SDK "
              "(compile with -DWITH_FE_SDK=ON -DFE_SDK_ROOT=<engine SDK build>); this binary only "
              "carries the native GTC transport");
#endif
    if (status) *status = rc;
    return fe;
}

const char *gtc_fe_error(const gtc_fe *fe)
{
    return fe ? fe->error : "gtc_fe: null handle";
}

int gtc_fe_gid(const gtc_fe *fe)
{
    return fe ? fe->gid : -1;
}

}  // extern "C"
