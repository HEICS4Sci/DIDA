#pragma once
/* FusionEngine transport for GTC's default 3stage grouping ("gtc3").
 *
 * DA and NN are two separately launched MPI tasks without a common
 * communicator. Every rank opens its own native data client in the coupled
 * group namespace, publishes its grid box, and rebuilds the native chains from
 * the published grid table (shared routing cores in src/mstage_route.cpp). A run
 * then moves only this rank's own PACK_SEND / FWD_RECV / FWD_SEND / RECV_UNPACK
 * actions with the Engine's synchronous put and get:
 *
 *   data/<plan>/<stage>/<src>/<dst>/<slot>   one writer, one consumer per key
 *   free/<plan>/<stage>/<src>/<dst>/<slot>   consumed generation (slot mode)
 *   up/<gid>, go/<gid>                       binary-tree completion of a window
 *
 * All calls are blocking and collective over both tasks in the agreed event
 * order (INIT, then D2N and N2D per cycle). They never call MPI.
 * DIDA_FE_GTC3_SYNC=slots selects local completion for run. Set
 * DIDA_FE_GTC3_SLOTS=1,2,4 or 8 (default 2). With SYNC=shm the local
 * SHM writer waits for one free slot without exchanging explicit credits.
 * All ranks must call final. */

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gtc_fe gtc_fe;

enum {
    GTC_FE_OK = 0,
    GTC_FE_E_ARG = 1,        /* invalid argument or array shape mismatch */
    GTC_FE_E_ENV = 2,        /* launcher environment incomplete */
    GTC_FE_E_OPEN = 3,       /* native data client could not be opened */
    GTC_FE_E_PROTO = 4,      /* handshake failed or peers disagree */
    GTC_FE_E_SDK = 5,        /* FusionEngine put/get failed */
    GTC_FE_E_TIMEOUT = 6,    /* a wait expired */
    GTC_FE_E_CAPACITY = 7,   /* a node's shared-memory pool cannot hold the plan */
    GTC_FE_E_STATE = 8,      /* call does not match the agreed event sequence */
    GTC_FE_E_NOSDK = 9,      /* dida was built without the FusionEngine SDK */
    GTC_FE_E_MEMORY = 10
};

enum { GTC_FE_ROLE_DA = 0, GTC_FE_ROLE_NN = 1 };
enum { GTC_FE_PLAN_N2D = 0, GTC_FE_PLAN_D2N = 1 };
enum { GTC_FE_EVENT_INIT = 1, GTC_FE_EVENT_CYCLE = 2 };
enum { GTC_FE_TYPE_F32 = 1, GTC_FE_TYPE_F64 = 2 };
/* Fastest..slowest array axes: (w,z,y,x) is the DA tile, (x,y,z,w) the NN shard. */
enum { GTC_FE_LAYOUT_WZYX = 0, GTC_FE_LAYOUT_XYZW = 1 };
/* Global stage or event confirmation, or local completion with bounded peer slots. */
enum { GTC_FE_SYNC_STAGE = 0, GTC_FE_SYNC_EVENT = 1, GTC_FE_SYNC_SLOTS = 2, GTC_FE_SYNC_SHM = 3 };

/* Blocking handshake; returns NULL only when the handle cannot be allocated.
 * *status is GTC_FE_OK or a GTC_FE_E_* code; on failure the handle still carries
 * the message for gtc_fe_error and must be released with gtc_fe_destroy.
 *
 * role/rank/size: this task's role and its rank and size in the task world.
 * da_procs/nn_procs: the two task sizes (logical rank: DA i -> i, NN j -> D + j).
 * xst..wed: this rank's closed box in the exchange grid. type_code: F32 or F64.
 * n_init: 1 when an NN -> DA initial member exchange precedes the cycles,
 * n_cycles: number of assimilation cycles (each sends DA -> NN; all but the
 * last also return NN -> DA). */
gtc_fe *gtc_fe_create(int role, int rank, int size, int da_procs, int nn_procs,
                      int da_color, int nn_color,
                      int xst, int xed, int yst, int yed, int zst, int zed, int wst, int wed,
                      int type_code, int n_init, int n_cycles, int *status);

const char *gtc_fe_error(const gtc_fe *fe);
int gtc_fe_gid(const gtc_fe *fe);

/* One exchange event, called by every rank of both tasks. dims are the array
 * extents along the axes named by layout; they must equal the registered box. */
int gtc_fe_run(gtc_fe *fe, int plan, int event_kind, int seq, int layout,
               const int dims[4], void *data);

/* NN ranks publish final/<gid> after their last event; DA rank 0 consumes all of
 * them, so the main task cannot succeed before every NN rank got here. */
int gtc_fe_final(gtc_fe *fe);

/* Releases the buffers, the plans and the native client of this rank. */
int gtc_fe_destroy(gtc_fe *fe);

#ifdef __cplusplus
}
#endif
