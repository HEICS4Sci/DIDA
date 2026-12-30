/* Protocol test of the FusionEngine transport of GTC's 3stage grouping.
 *
 * The transport (src/trans_fe.cpp, src/trans_fe_run.cpp) is linked against an
 * in-memory stand-in for the Engine's native SDK, and every rank of both tasks
 * runs as its own thread against that shared store with arbitrary scheduling.
 * Each event is checked element by element against a coordinate-encoded
 * field, so a wrong chain, hop, offset or layout shows up as a wrong value.
 *
 * usage: fe_mock_test [case name ...]     (default: every case)
 * exit: 0 when every case behaves as declared
 *
 * The stand-in follows the SDK contract the transport relies on: a get with
 * wait blocks until the key exists or the timeout expires, consume removes the
 * key, and a shape other than the stored one fails without consuming. */

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <vector>

#include "fusionengine_data.h"
#include "gtc_fe.h"

/* ---- in-memory stand-in for the native SDK --------------------------------- */

namespace {

struct Store {
    std::mutex mutex;
    std::condition_variable wake;
    std::map<std::string, std::vector<unsigned char> > values;
};

Store store;

double monotonic()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int mock_put(const char *key, const void *buffer, size_t count, size_t item,
             double timeout = 0, int *occupied = nullptr)
{
    std::unique_lock<std::mutex> lock(store.mutex);
    if (occupied) {
        *occupied = store.values.count(key) != 0;
        if (!store.wake.wait_for(lock, std::chrono::duration<double>(timeout),
                                 [&] { return !store.values.count(key); }))
            return FS_DATA_TIMEOUT;
    }
    if ((!strncmp(key, "gtc3/data/", 10) || !strncmp(key, "gtc3/free/", 10)) &&
        store.values.count(key)) return FS_DATA_SHAPE_MISMATCH;
    const unsigned char *p = (const unsigned char *)buffer;
    store.values[key].assign(p, p + count * item);
    return FS_DATA_OK;
}

int mock_get(const char *key, void *buffer, size_t count, size_t item, int wait, int consume,
             double timeout)
{
    const double deadline = monotonic() + (timeout > 0 ? timeout : 10.0);
    std::unique_lock<std::mutex> lock(store.mutex);
    for (;;) {
        std::map<std::string, std::vector<unsigned char> >::iterator it = store.values.find(key);
        if (it != store.values.end()) {
            if (it->second.size() != count * item) return FS_DATA_SHAPE_MISMATCH;
            memcpy(buffer, it->second.data(), count * item);
            if (consume) {
                store.values.erase(it);
                store.wake.notify_all();
            }
            return FS_DATA_OK;
        }
        if (!wait) return FS_DATA_NOT_FOUND;
        const double remaining = deadline - monotonic();
        if (remaining <= 0) return FS_DATA_TIMEOUT;
        store.wake.wait_for(lock, std::chrono::duration<double>(remaining < 0.002 ? remaining : 0.002));
    }
}

}  // namespace

/* fs_data_client is opaque to the transport; the stand-in gives it a body. */
struct fs_data_client {
    char error[512];
    int unknown;
};

extern "C" {

int fs_data_open_from_env(int shared, fs_data_client **out)
{
    (void)shared;
    *out = new fs_data_client();
    (*out)->error[0] = '\0';
    (*out)->unknown = 0;
    return FS_DATA_OK;
}

void fs_data_close(fs_data_client *client) { delete client; }

const char *fs_data_error_message(const fs_data_client *client) { return client->error; }

int fs_data_outcome_unknown(const fs_data_client *client) { return client->unknown; }

#ifdef FS_DATA_HAS_SHM_SLOT
int fs_data_shm_put_slot_f32(fs_data_client *, const char *key, const float *buffer, size_t count,
                             uint32_t, const uint64_t *, int, double timeout, int *occupied)
{
    int seen;
    return mock_put(key, buffer, count, sizeof(float), timeout, occupied ? occupied : &seen);
}

int fs_data_shm_put_slot_f64(fs_data_client *, const char *key, const double *buffer, size_t count,
                             uint32_t, const uint64_t *, int, double timeout, int *occupied)
{
    int seen;
    return mock_put(key, buffer, count, sizeof(double), timeout, occupied ? occupied : &seen);
}
#endif

int fs_data_put_f32(fs_data_client *, const char *key, const float *buffer, size_t count, uint32_t,
                    const uint64_t *, int, double)
{
    return mock_put(key, buffer, count, sizeof(float));
}

int fs_data_put_f64(fs_data_client *, const char *key, const double *buffer, size_t count, uint32_t,
                    const uint64_t *, int, double)
{
    return mock_put(key, buffer, count, sizeof(double));
}

int fs_data_get_f32(fs_data_client *, const char *key, float *buffer, size_t count, uint32_t,
                    const uint64_t *, int, int wait, int consume, double timeout)
{
    return mock_get(key, buffer, count, sizeof(float), wait, consume, timeout);
}

int fs_data_get_f64(fs_data_client *, const char *key, double *buffer, size_t count, uint32_t,
                    const uint64_t *, int, int wait, int consume, double timeout)
{
    return mock_get(key, buffer, count, sizeof(double), wait, consume, timeout);
}

}  // extern "C"

/* ---- the test -------------------------------------------------------------- */

namespace {

const int DA_COLOR = 10000;
const int NN_COLOR = 10001;
const int TEST_WRONG_VALUE = -100;   /* local status: a received element is off */
const int TEST_DEAD = -101;         /* local status: the rank died where the fault asked for */

/* What a case must prove. OK: every rank ends with status 0. FAIL_FAST: the
 * ranks named by the fault stop with a status other than 0 and TIMEOUT without
 * waiting for a deadline. TIMEOUT: all ranks stop, at least one by deadline. */
enum Outcome { OK, FAIL_FAST, TIMEOUT };

enum Fault {
    NO_FAULT,
    WRONG_NEXT_EVENT,     /* DA rank 0 calls the event after the agreed one   */
    EVENT_AFTER_END,      /* DA rank 3 calls one event more than agreed        */
    DISAGREES_ON_CYCLES,  /* NN rank 0 declares one more cycle                 */
    NEVER_REGISTERS,      /* NN rank 0 never calls gtc_fe_create               */
    OVERLAPPING_BOXES,    /* NN rank 1 claims the members of NN rank 0         */
    VALUE_CAP_TOO_SMALL,  /* FUSIONENGINE_DATA_MAX_VALUE_BYTES below a frame   */
    POOL_TOO_SMALL,       /* the node pool cannot hold the first writes        */
    DIES_AT_EVENT         /* one NN rank leaves for good between two events   */
};

struct Case {
    const char *name;
    int da, nn;
    int nx, ny, nz, nw;
    int elem;             /* 4 or 8 */
    int n_init, n_cycles;
    int sync;             /* stage/event, or slots (width below) */
    Outcome outcome;
    Fault fault;
    int slots = 0;
};

const Case CASES[] = {
#ifdef FS_DATA_HAS_SHM_SLOT
    {"shm single f32", 3, 5, 40, 30, 7, 10, 4, 1, 12, GTC_FE_SYNC_SHM, OK, NO_FAULT, 1},
    {"shm single f64", 5, 3, 40, 30, 7, 10, 8, 0, 12, GTC_FE_SYNC_SHM, OK, NO_FAULT},
    {"shm bad depth", 2, 3, 33, 17, 4, 8, 4, 1, 2, GTC_FE_SYNC_SHM, FAIL_FAST, NO_FAULT, 2},
    {"shm peer death", 4, 4, 32, 24, 5, 6, 4, 1, 4, GTC_FE_SYNC_SHM, TIMEOUT, DIES_AT_EVENT, 1},
#endif
    {"invalid slot depth", 2, 3, 33, 17, 4, 8, 4, 1, 2, GTC_FE_SYNC_SLOTS, FAIL_FAST, NO_FAULT, 3},
    {"slots init only", 3, 5, 40, 30, 7, 10, 4, 1, 0, GTC_FE_SYNC_SLOTS, OK, NO_FAULT, 4},
    {"slots short plan", 3, 5, 40, 30, 7, 10, 4, 0, 2, GTC_FE_SYNC_SLOTS, OK, NO_FAULT, 4},
    {"slots 1 skew", 3, 5, 40, 30, 7, 10, 4, 1, 9, GTC_FE_SYNC_SLOTS, OK, NO_FAULT, 1},
    {"slots default", 5, 3, 40, 30, 7, 10, 8, 0, 9, GTC_FE_SYNC_SLOTS, OK, NO_FAULT},
    {"slots 4 skew", 2, 3, 33, 17, 4, 8, 4, 1, 10, GTC_FE_SYNC_SLOTS, OK, NO_FAULT, 4},
    {"slots 8 skew", 4, 4, 32, 24, 5, 6, 8, 1, 18, GTC_FE_SYNC_SLOTS, OK, NO_FAULT, 8},
    {"slots peer death", 4, 4, 32, 24, 5, 6, 4, 1, 4, GTC_FE_SYNC_SLOTS, TIMEOUT, DIES_AT_EVENT, 1},
    {"smoke f32 stage", 16, 16, 256, 128, 69, 16, 4, 1, 1, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"smoke f64 event", 16, 16, 256, 128, 69, 16, 8, 1, 1, GTC_FE_SYNC_EVENT, OK, NO_FAULT},
    {"16+16 two cycles", 16, 16, 256, 128, 69, 16, 4, 1, 2, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"1+1 two cycles", 1, 1, 8, 6, 3, 1, 4, 1, 2, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"1+1 no init", 1, 1, 8, 6, 3, 1, 8, 0, 3, GTC_FE_SYNC_EVENT, OK, NO_FAULT},
    {"3+5 three cycles", 3, 5, 40, 30, 7, 10, 4, 1, 3, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"5+3 two cycles", 5, 3, 40, 30, 7, 10, 8, 1, 2, GTC_FE_SYNC_EVENT, OK, NO_FAULT},
    {"2+3 uneven", 2, 3, 33, 17, 4, 8, 4, 1, 2, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"8+8 empty members", 8, 8, 32, 24, 5, 5, 4, 1, 2, GTC_FE_SYNC_STAGE, OK, NO_FAULT},
    {"9+4 f64", 9, 4, 45, 20, 6, 12, 8, 1, 2, GTC_FE_SYNC_EVENT, OK, NO_FAULT},
    {"wrong next event", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, WRONG_NEXT_EVENT},
    {"event after end", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, EVENT_AFTER_END},
    {"disagreeing cycles", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, DISAGREES_ON_CYCLES},
    {"overlapping boxes", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, OVERLAPPING_BOXES},
    {"value cap", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, VALUE_CAP_TOO_SMALL},
    {"pool too small", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, FAIL_FAST, POOL_TOO_SMALL},
    {"missing rank", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, TIMEOUT, NEVER_REGISTERS},
    {"rank dies mid-exchange", 4, 4, 32, 24, 5, 6, 4, 1, 1, GTC_FE_SYNC_STAGE, TIMEOUT, DIES_AT_EVENT},
};

struct Box {
    int b[8];   /* xst xed yst yed zst zed wst wed */
};

/* Same decomposition as fe_route_check.cpp: DA tiles lon x lat, NN ranks take
 * the whole grid with a member range each (empty when there are more NN ranks
 * than members). */
void make_boxes(const Case &c, std::vector<Box> *da, std::vector<Box> *nn)
{
    int px = 0, py = 0;
    for (int s = 1; s * s <= c.da; s++)
        if (s * s == c.da) { px = s; py = s; }
    if (px * py != c.da) { px = c.da; py = 1; }
    const int xs = c.nx / px, xr = c.nx % px, ys = c.ny / py, yr = c.ny % py;
    for (int r = 0; r < c.da; r++) {
        const int cx = r % px, cy = r / px;
        Box box;
        box.b[0] = cx < xr ? cx * (xs + 1) + 1 : cx * xs + xr + 1;
        box.b[1] = cx < xr ? box.b[0] + xs : box.b[0] + xs - 1;
        box.b[2] = cy < yr ? cy * (ys + 1) + 1 : cy * ys + yr + 1;
        box.b[3] = cy < yr ? box.b[2] + ys : box.b[2] + ys - 1;
        box.b[4] = 1; box.b[5] = c.nz; box.b[6] = 1; box.b[7] = c.nw;
        da->push_back(box);
    }
    const int ms = c.nw / c.nn, mr = c.nw % c.nn;
    for (int j = 0; j < c.nn; j++) {
        Box box;
        box.b[0] = 1; box.b[1] = c.nx; box.b[2] = 1; box.b[3] = c.ny;
        box.b[4] = 1; box.b[5] = c.nz;
        box.b[6] = j < mr ? j * (ms + 1) + 1 : j * ms + mr + 1;
        box.b[7] = j < mr ? box.b[6] + ms : box.b[6] + ms - 1;
        nn->push_back(box);
    }
}

/* The field a sender holds for a tag. float64: tag * 2^40 plus the linear
 * global index, exact and injective. float32 keeps 23 bits: a multiplicative
 * mix of the coordinates and the tag, exact as well; a systematic routing or
 * layout error changes almost every element. */
template <typename T>
T field(int x, int y, int z, int w, long long tag, int nx, int ny, int nz)
{
    if (sizeof(T) == 8)
        return (T)((double)tag * 1099511627776.0 +
                   (double)((((long long)w * nz + z) * ny + y) * nx + x));
    const unsigned a = (unsigned)x * 2654435761u, b = (unsigned)y * 2246822519u;
    const unsigned c = (unsigned)z * 3266489917u, d = (unsigned)w * 668265263u;
    const unsigned e = (unsigned)tag * 374761393u;
    return (T)((float)(((a ^ b ^ c ^ d ^ e) * 2654435761u) & 0x7FFFFFu));
}

/* The global coordinates of local element (i, j, k, l) of this rank's array:
 * i counts the first (fastest) array index, l the last. */
struct Local {
    bool is_da;
    const Box *box;
    void locate(int i, int j, int k, int l, int *x, int *y, int *z, int *w) const {
        if (is_da) {   /* (w, z, y, x) */
            *w = box->b[6] + i; *z = box->b[4] + j; *y = box->b[2] + k; *x = box->b[0] + l;
        } else {       /* (x, y, z, w) */
            *x = box->b[0] + i; *y = box->b[2] + j; *z = box->b[4] + k; *w = box->b[6] + l;
        }
    }
};

template <typename T>
void fill(std::vector<T> *data, const Local &local, const int dims[4], long long tag, int nx,
          int ny, int nz)
{
    std::vector<T> &a = *data;
    size_t p = 0;
    /* Fortran storage: the first array index is the fastest one. */
    for (int l = 0; l < dims[3]; l++)
        for (int k = 0; k < dims[2]; k++)
            for (int j = 0; j < dims[1]; j++)
                for (int i = 0; i < dims[0]; i++) {
                    int x, y, z, w;
                    local.locate(i, j, k, l, &x, &y, &z, &w);
                    a[p++] = field<T>(x, y, z, w, tag, nx, ny, nz);
                }
}

/* Returns the number of elements that differ from the field of that tag. */
template <typename T>
long long compare(const std::vector<T> &data, const Local &local, const int dims[4],
                  long long tag, int nx, int ny, int nz, std::string *first)
{
    size_t p = 0;
    long long wrong = 0;
    /* Fortran storage: the first array index is the fastest one. */
    for (int l = 0; l < dims[3]; l++)
        for (int k = 0; k < dims[2]; k++)
            for (int j = 0; j < dims[1]; j++)
                for (int i = 0; i < dims[0]; i++) {
                    int x, y, z, w;
                    local.locate(i, j, k, l, &x, &y, &z, &w);
                    const T want = field<T>(x, y, z, w, tag, nx, ny, nz);
                    if (data[p] != want) {
                        if (wrong < 5) {
                            char text[256];
                            snprintf(text, sizeof text, " x=%d y=%d z=%d w=%d got %.10g want %.10g;", x, y,
                                     z, w, (double)data[p], (double)want);
                            *first += text;
                        }
                        wrong++;
                    }
                    p++;
                }
    return wrong;
}

struct RankResult {
    int status = 0;
    std::string where;
};

/* One rank of one case, from the handshake to the release of its client. */
template <typename T>
int rank_main(const Case &c, int gid, const std::vector<Box> &da, const std::vector<Box> &nn,
              std::string *where)
{
    const bool is_da = gid < c.da;
    const int local = is_da ? gid : gid - c.da;
    if (c.fault == NEVER_REGISTERS && gid == c.da) return GTC_FE_OK;   /* that rank is absent */
    Box mine = is_da ? da[local] : nn[local];
    if (c.fault == OVERLAPPING_BOXES && gid == c.da + 1) mine = nn[0];
    int n_init = c.n_init, n_cycles = c.n_cycles;
    if (c.fault == DISAGREES_ON_CYCLES && gid == c.da) n_cycles += 1;

    int status = GTC_FE_OK;
    gtc_fe *fe = gtc_fe_create(is_da ? GTC_FE_ROLE_DA : GTC_FE_ROLE_NN, local, is_da ? c.da : c.nn,
                               c.da, c.nn, DA_COLOR, NN_COLOR, mine.b[0], mine.b[1], mine.b[2],
                               mine.b[3], mine.b[4], mine.b[5], mine.b[6], mine.b[7],
                               c.elem == 8 ? GTC_FE_TYPE_F64 : GTC_FE_TYPE_F32, n_init, n_cycles,
                               &status);
    if (!fe) { *where = "create returned no handle"; return GTC_FE_E_MEMORY; }
    if (status != GTC_FE_OK) {
        *where = std::string("create: ") + gtc_fe_error(fe);
        gtc_fe_destroy(fe);
        return status;
    }
    /* Array extents of the box this rank registered: DA (w, z, y, x), NN (x, y, z, w). */
    const int nx = mine.b[1] - mine.b[0] + 1, ny = mine.b[3] - mine.b[2] + 1;
    const int nz = mine.b[5] - mine.b[4] + 1, nw = mine.b[7] - mine.b[6] + 1;
    int dims[4];
    if (is_da) { dims[0] = nw; dims[1] = nz; dims[2] = ny; dims[3] = nx; }
    else       { dims[0] = nx; dims[1] = ny; dims[2] = nz; dims[3] = nw; }
    const size_t count = (size_t)dims[0] * dims[1] * dims[2] * dims[3];
    std::vector<T> data(count > 0 ? count : 1, (T)0);
    const Local mapper = {is_da, &mine};
    const int n_events = n_init + (n_cycles > 0 ? 2 * n_cycles - 1 : 0);
    int wrong_status = GTC_FE_OK;

    for (int e = 0; e < n_events; e++) {
        if ((c.sync == GTC_FE_SYNC_SLOTS || c.sync == GTC_FE_SYNC_SHM) && gid == e % (c.da + c.nn))
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        int plan, kind, seq;
        long long tag;
        if (n_init && e == 0) {
            plan = GTC_FE_PLAN_N2D; kind = GTC_FE_EVENT_INIT; seq = 0; tag = 1;
        } else {
            const int k = e - n_init;
            const bool down = k % 2 == 0;
            plan = down ? GTC_FE_PLAN_D2N : GTC_FE_PLAN_N2D;
            kind = GTC_FE_EVENT_CYCLE;
            seq = k / 2 + 1;
            tag = down ? 10 + seq : 100 + seq;
        }
        if (c.fault == DIES_AT_EVENT && gid == c.da + 3 && e == 1) {
            /* It leaves for good after the handshake, while its peers are
             * about to wait for its messages. */
            gtc_fe_destroy(fe);
            *where = "injected death before event 1";
            return TEST_DEAD;
        }
        /* N2D: NN sends, DA receives. D2N: DA sends, NN receives. */
        const bool sends = (plan == GTC_FE_PLAN_N2D) ? !is_da : is_da;
        if (sends) {
            std::fill(data.begin(), data.end(), (T)0);
            fill<T>(&data, mapper, dims, tag, c.nx, c.ny, c.nz);
        } else {
            std::fill(data.begin(), data.end(), (T)0);
        }
        if (c.fault == WRONG_NEXT_EVENT && gid == 0 && e == 0) {
            /* Calling the event after the agreed one is refused before any
             * message: the transport checks every call against the sequence. */
            plan = GTC_FE_PLAN_D2N; kind = GTC_FE_EVENT_CYCLE; seq = 1;
        }
        status = gtc_fe_run(fe, plan, kind, seq, is_da ? GTC_FE_LAYOUT_WZYX : GTC_FE_LAYOUT_XYZW,
                            dims, data.data());
        if (status != GTC_FE_OK) {
            *where = "event " + std::to_string(e) + ": " + gtc_fe_error(fe);
            gtc_fe_destroy(fe);
            return status;
        }
        if (!sends) {
            std::string first;
            const long long wrong = compare<T>(data, mapper, dims, tag, c.nx, c.ny, c.nz, &first);
            if (wrong) {
                *where = "event " + std::to_string(e) + ": " + std::to_string(wrong) +
                         " wrong elements at" + first;
                wrong_status = TEST_WRONG_VALUE;
                break;
            }
        }
    }
    if (wrong_status != GTC_FE_OK) {
        gtc_fe_destroy(fe);
        return wrong_status;
    }
    if (c.fault == EVENT_AFTER_END && gid == 3) {
        /* Every agreed event is done; one more call must be refused on the spot. */
        status = gtc_fe_run(fe, GTC_FE_PLAN_D2N, GTC_FE_EVENT_CYCLE, n_cycles + 1,
                            GTC_FE_LAYOUT_WZYX, dims, data.data());
        if (status == GTC_FE_OK) {
            gtc_fe_destroy(fe);
            *where = "an event beyond the agreed sequence was accepted";
            return TEST_WRONG_VALUE;
        }
        gtc_fe_destroy(fe);
        *where = gtc_fe_error(fe);
        return status;
    }
    status = gtc_fe_final(fe);
    if (status != GTC_FE_OK) {
        *where = std::string("final: ") + gtc_fe_error(fe);
        gtc_fe_destroy(fe);
        return status;
    }
    status = gtc_fe_destroy(fe);
    if (status != GTC_FE_OK) *where = "destroy reported a failed handle";
    return status;
}

int rank_dispatch(const Case &c, int gid, const std::vector<Box> &da,
                  const std::vector<Box> &nn, std::string *where)
{
    if (c.elem == 8) return rank_main<double>(c, gid, da, nn, where);
    return rank_main<float>(c, gid, da, nn, where);
}

void set_env(const char *name, const char *value)
{
    if (value) setenv(name, value, 1);
    else unsetenv(name);
}

/* Which ranks must stop with a non-timeout status for a FAIL_FAST case. */
bool must_fail_fast(const Case &c, int gid)
{
    switch (c.fault) {
        case NO_FAULT:
        case NEVER_REGISTERS:
        case DIES_AT_EVENT: return false;      /* nobody can fail before a deadline */
        case EVENT_AFTER_END: return gid == 3;   /* the rank that asked for one more */
        case WRONG_NEXT_EVENT: return gid == 0;  /* the rank that skipped an event */
        default: return true;                    /* every rank sees DA0's verdict or its own */
    }
}

bool run_case(const Case &c, bool verbose)
{
    std::vector<Box> da, nn;
    make_boxes(c, &da, &nn);
    {
        std::lock_guard<std::mutex> lock(store.mutex);
        store.values.clear();
    }
    set_env("DIDA_FE_WAIT", c.outcome == TIMEOUT ? "0.3" : "10");
    const char *mode = c.sync == GTC_FE_SYNC_SHM ? "shm" : c.sync == GTC_FE_SYNC_EVENT ? "event" :
                       c.sync == GTC_FE_SYNC_SLOTS ? "slots" : "stage";
    set_env("DIDA_FE_GTC3_SYNC", mode);
    set_env("DIDA_FE_GTC3_SLOTS", c.slots ? std::to_string(c.slots).c_str() : NULL);
    set_env("DIDA_FE_GTC3_VERBOSE", verbose ? "1" : NULL);
    set_env("FUSIONENGINE_DATA_MAX_VALUE_BYTES", c.fault == VALUE_CAP_TOO_SMALL ? "64" : NULL);
    /* All ranks share one host: a node pool of 1000 bytes cannot hold anything. */
    const bool pool = c.fault == POOL_TOO_SMALL;
    set_env("FUSIONENGINE_DATA_LOCAL_NODE_ID", pool ? "n0" : NULL);
    set_env("FUSIONENGINE_DATA_SHM_NODE_0_ID", pool ? "n0" : NULL);
    set_env("FUSIONENGINE_DATA_SHM_NODE_0_CAPACITY", pool ? "1000" : NULL);

    const int world = c.da + c.nn;
    std::vector<RankResult> results(world);
    std::vector<std::thread> threads;
    const double begin = monotonic();
    for (int gid = 0; gid < world; gid++)
        threads.push_back(std::thread([&, gid] {
            results[(size_t)gid].status = rank_dispatch(c, gid, da, nn, &results[(size_t)gid].where);
        }));
    for (size_t i = 0; i < threads.size(); i++) threads[i].join();
    const double elapsed = monotonic() - begin;
    std::set<std::string> left;
    {
        std::lock_guard<std::mutex> lock(store.mutex);
        for (std::map<std::string, std::vector<unsigned char> >::iterator it = store.values.begin();
             it != store.values.end(); ++it) left.insert(it->first);
    }

    bool ok = true;
    std::string why;
    int failed = 0, timed_out = 0;
    for (int gid = 0; gid < world; gid++) {
        const RankResult &r = results[(size_t)gid];
        if (r.status != 0) failed++;
        if (r.status == GTC_FE_E_TIMEOUT) timed_out++;
        if (r.status == TEST_WRONG_VALUE)
            ok = false, why += "\n    gid " + std::to_string(gid) + " " + r.where;
        if (c.outcome == OK && r.status != 0)
            ok = false, why += "\n    gid " + std::to_string(gid) + " (" + r.where + ")";
        if (c.outcome == FAIL_FAST && must_fail_fast(c, gid)) {
            const char *reason = r.status == 0 ? "succeeded although it had to fail"
                                 : r.status == GTC_FE_E_TIMEOUT ? "only stopped when its deadline expired"
                                                                : NULL;
            if (reason) ok = false, why += "\n    gid " + std::to_string(gid) + " " + reason + " (" + r.where + ")";
        }
    }
    if (c.outcome == TIMEOUT && failed != (c.fault == NEVER_REGISTERS ? world - 1 : world))
        ok = false, why += " not every present rank stopped";
    if (c.outcome == OK) {
        /* Every key is consumed by its single reader; only the start record stays. */
        if (left.size() != 1 || left.count("gtc3/start") != 1) {
            ok = false;
            why += " keys left behind:";
            for (std::set<std::string>::iterator it = left.begin(); it != left.end(); ++it)
                why += " " + *it;
        }
    }
    printf("CASE %-20s ranks %2d elem %d sync %s -> %s (failed %d, by deadline %d, %.2fs)%s\n",
           c.name, world, c.elem, mode,
           ok ? "as declared" : "UNEXPECTED", failed, timed_out, elapsed, why.c_str());
    if (!ok && verbose)
        for (int gid = 0; gid < world; gid++)
            printf("    gid %d status %d %s\n", gid, results[(size_t)gid].status,
                   results[(size_t)gid].where.c_str());
    return ok;
}

}  // namespace

int main(int argc, char **argv)
{
    /* Keep the transport's own diagnostics off the summary. */
    const bool verbose = getenv("GTC3_MOCK_VERBOSE") != NULL;
    int failures = 0, ran = 0;
    for (size_t k = 0; k < sizeof CASES / sizeof CASES[0]; k++) {
        bool wanted = argc <= 1;
        for (int i = 1; i < argc; i++)
            if (!strcmp(argv[i], CASES[k].name)) wanted = true;
        if (!wanted) continue;
        if (!run_case(CASES[k], verbose)) failures++;
        ran++;
    }
    printf("MOCK_TEST cases %d failures %d\n", ran, failures);
    return failures ? 1 : 0;
}
