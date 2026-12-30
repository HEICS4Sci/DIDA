/* FusionEngine put/get transport for GTC's default 3stage grouping ("gtc3"):
 * the data path. gtc_fe_run moves one event through the plans built by the
 * handshake in src/trans_fe.cpp, exactly as the MPI transport does, except that
 * a peer group becomes one put or get on a bounded set of keys:
 *
 *   for each stage: fill the send buffer (pack from the field or copy from a
 *   forward buffer), put every peer group, consume every peer group, confirm
 *   the stage, then unpack into the field or copy into a forward buffer.
 *
 * A hop to the same rank stays a memcpy. Completion is a binary tree over the
 * gids: when the root has collected every "up", the whole window has been
 * consumed, and nobody rewrites a key before "go" comes back down. In slots
 * mode only final uses the tree. A consumer releases a slot after a successful
 * consuming get, and the next writer on that edge checks the exact generation.
 * The SHM variant uses one writer and one ordered consumer per key. The
 * backend only admits a new value after the preceding consume releases it. */

#include "gtc_fe_impl.h"

#include <cstdio>
#include <cstring>

#if defined(DIDA_GTC_TRACE) && defined(WITH_FE_SDK)
extern "C" void fs_gtc_trace_emit(fs_data_client *) __attribute__((weak));
#endif

namespace gtc_fe_detail {

#ifdef WITH_FE_SDK

/* Strides (x, y, z, w) of a contiguous 4-D array, after checking that its
 * extents are those of the box this rank registered. */
int strides_for(gtc_fe *fe, int layout, const int dims[4], int strides[4])
{
    const int nx = fe->box[1] - fe->box[0] + 1;
    const int ny = fe->box[3] - fe->box[2] + 1;
    const int nz = fe->box[5] - fe->box[4] + 1;
    const int nw = fe->box[7] - fe->box[6] + 1;
    int want[4];
    const char *name;
    if (layout == GTC_FE_LAYOUT_XYZW) {
        want[0] = nx; want[1] = ny; want[2] = nz; want[3] = nw;
        name = "(x,y,z,w)";
    } else if (layout == GTC_FE_LAYOUT_WZYX) {
        want[0] = nw; want[1] = nz; want[2] = ny; want[3] = nx;
        name = "(w,z,y,x)";
    } else {
        return fail(fe, GTC_FE_E_ARG, "unknown array layout code %d", layout);
    }
    if (dims[0] != want[0] || dims[1] != want[1] || dims[2] != want[2] || dims[3] != want[3])
        return fail(fe, GTC_FE_E_ARG,
                    "array shape (%d,%d,%d,%d) in layout %s does not match the registered box "
                    "x=[%d,%d] y=[%d,%d] z=[%d,%d] w=[%d,%d]",
                    dims[0], dims[1], dims[2], dims[3], name, fe->box[0], fe->box[1], fe->box[2],
                    fe->box[3], fe->box[4], fe->box[5], fe->box[6], fe->box[7]);
    /* Strides are indexed by dimension as everywhere in GTC (x=0, y=1, z=2,
     * w=3: see gtc_compute_strides and compute_pack_dims). Fortran storage has
     * the first axis fastest, so (w,z,y,x) runs w=1, z=nw, y=nw*nz, x=nw*nz*ny
     * and (x,y,z,w) runs x=1, y=nx, z=nx*ny, w=nx*ny*nz. */
    if (layout == GTC_FE_LAYOUT_XYZW) {
        strides[0] = 1;                                  /* x */
        strides[1] = dims[0];                            /* y */
        strides[2] = dims[0] * dims[1];                  /* z */
        strides[3] = dims[0] * dims[1] * dims[2];        /* w */
    } else {
        strides[3] = 1;                                  /* w */
        strides[2] = dims[0];                            /* z */
        strides[1] = dims[0] * dims[1];                  /* y */
        strides[0] = dims[0] * dims[1] * dims[2];        /* x */
    }
    return GTC_FE_OK;
}

/* Consumes one control message and checks that it carries the expected token. */
int control_get(gtc_fe *fe, const char *key, const double *expect, int *misses = nullptr)
{
    double seen[TOKEN_LEN] = {0};
    if (misses) {
        const uint64_t shape = TOKEN_LEN;
        const int status = fs_data_get_f64(fe->client, key, seen, TOKEN_LEN, 1, &shape,
                                           FS_ORDER_C, 0, 1, fe->wait_seconds);
        fe->n_get++;
        if (status == FS_DATA_OK)
            fe->bytes_get += sizeof seen;
        else if (status == FS_DATA_NOT_FOUND && !fs_data_outcome_unknown(fe->client)) {
            ++*misses;
            const int rc = get_record(fe, key, seen, TOKEN_LEN, 1);
            if (rc) return rc;
        } else
            return fail(fe, status == FS_DATA_TIMEOUT ? GTC_FE_E_TIMEOUT : GTC_FE_E_SDK,
                        "slot '%s' failed: %s", key, fs_data_error_message(fe->client));
    } else {
        const int rc = get_record(fe, key, seen, TOKEN_LEN, 1);
        if (rc) return rc;
    }
    for (int i = 0; i < TOKEN_LEN; i++)
        if (seen[i] != expect[i])
            return fail(fe, GTC_FE_E_PROTO,
                        "control message '%s' carries token (%g,%g,%g,%g) instead of (%g,%g,%g,%g): "
                        "a stale value or peers out of step",
                        key, seen[0], seen[1], seen[2], seen[3], expect[0], expect[1], expect[2],
                        expect[3]);
    return GTC_FE_OK;
}

int tree_finish(gtc_fe *fe, int event_index, int stage)
{
    const int world = fe->da_procs + fe->nn_procs;
    const int g = fe->gid;
    double token[TOKEN_LEN];
    token[0] = MAGIC;
    token[1] = event_index;
    token[2] = stage;
    token[3] = 0.0;
    char key[96];
    const double begin = now_seconds();
    for (int c = 2 * g + 1; c <= 2 * g + 2; c++) {
        if (c >= world) break;
        snprintf(key, sizeof key, GTC_FE_KEY("up/%d"), c);
        const int rc = control_get(fe, key, token);
        if (rc) return rc;
    }
    if (g != 0) {
        snprintf(key, sizeof key, GTC_FE_KEY("up/%d"), g);
        int rc = put_record(fe, key, token, TOKEN_LEN);
        if (rc) return rc;
        snprintf(key, sizeof key, GTC_FE_KEY("go/%d"), g);
        rc = control_get(fe, key, token);
        if (rc) return rc;
    }
    for (int c = 2 * g + 1; c <= 2 * g + 2; c++) {
        if (c >= world) break;
        snprintf(key, sizeof key, GTC_FE_KEY("go/%d"), c);
        const int rc = put_record(fe, key, token, TOKEN_LEN);
        if (rc) return rc;
    }
    fe->t_sync += now_seconds() - begin;
    return GTC_FE_OK;
}

template <typename T>
int run_event(gtc_fe *fe, gtc_trans_mstage *sm, T *data, const int strides[4], int event_index,
              int plan)
{
    const gtc_grid *g = fe->plan.grid;
    const int me = g->my_rank;
    char key[96];
    const double event_begin = now_seconds();
    double pack = 0, put = 0, get = 0, fwd = 0, unpack = 0, sync = 0;
    long long puts = 0, gets = 0;
    const bool local = fe->sync_mode == GTC_FE_SYNC_SLOTS;
    const bool shm_slot = fe->sync_mode == GTC_FE_SYNC_SHM;
    int full_slots = 0;
    const int generation = fe->generation[plan];
    const int slot = generation % fe->slots;
    const int rounds = plan == GTC_FE_PLAN_D2N ? fe->n_cycles : fe->n_events - fe->n_cycles;
    const bool reuse = local && generation >= fe->slots;
    // Omit credits that would have no reader, including in a short run.
    const bool release = local && generation < rounds - fe->slots;
    int acquired = 0, released = 0, misses = 0;
    double acquire_time = 0, release_time = 0;
#ifdef DIDA_GTC_TRACE
    double move[3] = {}, io[3] = {}, waits[3] = {}, final = 0;
    double complete_begin = 0;
#endif

    for (int s = 0; s < sm->num_stages; s++) {
        const gtc_mstage_stage_info &st = sm->stages[s];
        T *sbuf = (T *)sm->send_bufs[s];
        T *rbuf = (T *)sm->recv_bufs[s];

        /* Send buffer: pack from the field, or copy what the previous hop left. */
        const double t0 = now_seconds();
        for (size_t i = 0; i < st.sends.size(); i++) {
            const gtc_mstage_action &act = st.sends[i];
            T *out = sbuf + st.send_buf_offsets[i];
            if (act.type == PACK_SEND) {
                if (!act.pack_send.ovlp)
                    return fail(fe, GTC_FE_E_PROTO, "pack action without an overlap");
                pack_overlap<T>(data, g->xst, g->yst, g->zst, g->wst, strides, act.pack_send.ovlp,
                                out);
            } else {
                const T *in = (const T *)sm->fwd_bufs[act.fwd_send.fwd_buf_idx];
                if (!in)
                    return fail(fe, GTC_FE_E_PROTO,
                                "%s stage %d forwards from an unallocated buffer", PLAN_NAME[plan],
                                s);
                memcpy(out, in, (size_t)act.payload_count * sizeof(T));
            }
        }
        const double t1 = now_seconds();

        /* A credit can only depend on a strictly earlier event. At the earliest
         * unfinished stage all its credits exist, so all writes can precede
         * reads without a same-stage credit cycle. Never wait for this put's
         * own acknowledgement. Self copies use neither a key nor a credit. */
        for (size_t p = 0; p < st.send_peers.size(); p++) {
            const gtc_mstage_peer_group &pg = st.send_peers[p];
            if (pg.peer_rank == me) continue;          /* own hop: memcpy below */
            if (reuse) {
                const double a = now_seconds();
                const double token[TOKEN_LEN] = {MAGIC, double(generation - fe->slots),
                                                 double(plan), double(s)};
                snprintf(key, sizeof key, GTC_FE_KEY("free/%s/%d/%d/%d/%d"),
                         PLAN_NAME[plan], s, me, pg.peer_rank, slot);
                const int rc = control_get(fe, key, token, &misses);
                if (rc) return rc;
                acquire_time += now_seconds() - a;
                ++acquired;
            }
            snprintf(key, sizeof key, GTC_FE_KEY("data/%s/%d/%d/%d/%d"), PLAN_NAME[plan], s, me,
                     pg.peer_rank, slot);
            int occupied = 0;
            const int rc = sdk_put(fe, key, sbuf + pg.buf_offset, pg.total_count, fe->type_code,
                                   shm_slot ? &occupied : nullptr);
            if (rc) return rc;
            full_slots += occupied;
            puts++;
        }
        const double t2 = now_seconds();

        for (size_t p = 0; p < st.recv_peers.size(); p++) {
            const gtc_mstage_peer_group &pg = st.recv_peers[p];
            T *in = rbuf + pg.buf_offset;
            if (pg.peer_rank == me) {
                const gtc_mstage_peer_group *mirror = NULL;
                for (size_t q = 0; q < st.send_peers.size(); q++)
                    if (st.send_peers[q].peer_rank == me) mirror = &st.send_peers[q];
                if (!mirror || mirror->total_count != pg.total_count)
                    return fail(fe, GTC_FE_E_PROTO,
                                "%s stage %d forwards %d elements to itself but takes %d back",
                                PLAN_NAME[plan], s, mirror ? mirror->total_count : -1,
                                pg.total_count);
                memcpy(in, sbuf + mirror->buf_offset, (size_t)pg.total_count * sizeof(T));
                continue;
            }
            snprintf(key, sizeof key, GTC_FE_KEY("data/%s/%d/%d/%d/%d"), PLAN_NAME[plan], s,
                     pg.peer_rank, me, slot);
            const int rc = sdk_get(fe, key, in, pg.total_count, 1, fe->type_code);
            if (rc) return rc;                         /* nothing is unpacked from here on */
            gets++;
            if (release) {
                const double a = now_seconds();
                const double token[TOKEN_LEN] = {MAGIC, double(generation), double(plan), double(s)};
                snprintf(key, sizeof key, GTC_FE_KEY("free/%s/%d/%d/%d/%d"),
                         PLAN_NAME[plan], s, pg.peer_rank, me, slot);
                const int credit_rc = put_record(fe, key, token, TOKEN_LEN);
                if (credit_rc) return credit_rc;
                release_time += now_seconds() - a;
                ++released;
            }
        }
        const double t3 = now_seconds();

        if (fe->sync_mode == GTC_FE_SYNC_STAGE) {
            const int rc = tree_finish(fe, event_index, s);
            if (rc) return rc;
        }
        const double t4 = now_seconds();

        /* Receive buffer: into the field, or into a forward buffer for the next hop. */
        for (size_t i = 0; i < st.recvs.size(); i++) {
            const gtc_mstage_action &act = st.recvs[i];
            const T *in = rbuf + st.recv_buf_offsets[i];
            const double a = now_seconds();
            if (act.type == RECV_UNPACK) {
                if (!act.recv_unpack.ovlp)
                    return fail(fe, GTC_FE_E_PROTO, "unpack action without an overlap");
                unpack_overlap<T>(in, data, g->xst, g->yst, g->zst, g->wst, strides,
                                  act.recv_unpack.ovlp);
                unpack += now_seconds() - a;
            } else {
                T *out = (T *)sm->fwd_bufs[act.fwd_recv.fwd_buf_idx];
                if (!out)
                    return fail(fe, GTC_FE_E_PROTO,
                                "%s stage %d has no forward buffer for a chain passing through",
                                PLAN_NAME[plan], s);
                memcpy(out, in, (size_t)act.payload_count * sizeof(T));
                fwd += now_seconds() - a;
            }
        }
#ifdef DIDA_GTC_TRACE
        move[s] = (t1 - t0) + (now_seconds() - t4);
        io[s] = t3 - t1;
        waits[s] = t4 - t3;
#endif
        pack += t1 - t0;
        put += t2 - t1;
        get += t3 - t2;
        sync += t4 - t3;
        if (fe->verbose)
            GTC3_LOG("stage gid=%d %s stage %d pack=%.3f put=%.3f get=%.3f sync=%.3f fwd+unpack=%.3f",
                     me, PLAN_NAME[plan], s, t1 - t0, t2 - t1, t3 - t2, t4 - t3,
                     now_seconds() - t4);
    }
    if (fe->sync_mode == GTC_FE_SYNC_EVENT) {
        const double t5 = now_seconds();
#ifdef DIDA_GTC_TRACE
        complete_begin = t5;
#endif
        const int rc = tree_finish(fe, event_index, sm->num_stages - 1);
        if (rc) return rc;
        sync += now_seconds() - t5;
#ifdef DIDA_GTC_TRACE
        final = now_seconds() - t5;
#endif
    }

#ifdef DIDA_GTC_TRACE
    const double done = now_seconds();
    if (complete_begin != 0) final = done - complete_begin;
    fprintf(stderr, "[gtc-time] 0 %.9f %.9f\n", done - event_begin, final);
    fprintf(stderr, "[gtc-clock] %.9f %.9f %.9f\n", event_begin,
            complete_begin != 0 ? complete_begin : done, done);
    if (fs_gtc_trace_emit) fs_gtc_trace_emit(fe->client);
    if (shm_slot)
        fprintf(stderr, "[gtc-shm-slot] %d %lld %d\n", generation, puts, full_slots);
    if (local)
        fprintf(stderr, "[gtc-slots] %d %d %d %d %d %d %.9f %.9f\n", fe->slots, generation,
                slot, acquired, released, misses, acquire_time, release_time);
    for (int s = 0; s < sm->num_stages; ++s) {
        fprintf(stderr, "[gtc-stage] %d %.9f %.9f %.9f 1\n", s, move[s], io[s], waits[s]);
        for (const auto &peer : sm->stages[s].send_peers)
            fprintf(stderr, "[gtc-link] %d %d %d %zu\n", s, me, peer.peer_rank,
                    peer.total_count * sizeof(T));
    }
#endif
    fe->t_pack += pack;
    ++fe->generation[plan];
    fe->t_put += put;
    fe->t_get += get;
    fe->t_fwd += fwd;
    fe->t_unpack += unpack;
    fe->t_sync += sync;
    /* run is this rank's span from entering the event to its last completion
     * confirmation; on the side that arrives first it mostly contains the wait
     * for the other task, so the sender's ranks bound the transfer itself. */
    GTC3_LOG("event %d plan=%s gid=%d host=%s run=%.3f pack=%.3f put=%.3f get=%.3f "
             "sync=%.3f fwd=%.3f unpack=%.3f puts=%lld gets=%lld",
             event_index, PLAN_NAME[plan], me, fe->host_name, now_seconds() - event_begin, pack,
             put, get, sync, fwd, unpack, puts, gets);
    return GTC_FE_OK;
}

#endif  /* WITH_FE_SDK */

}  // namespace gtc_fe_detail

using gtc_fe_detail::fail;
#ifdef WITH_FE_SDK
using gtc_fe_detail::expected_event;
using gtc_fe_detail::FINAL_LEN;
using gtc_fe_detail::fail_after;
using gtc_fe_detail::get_record;
using gtc_fe_detail::MAGIC;
using gtc_fe_detail::env_int;
using gtc_fe_detail::PLAN_NAME;
using gtc_fe_detail::put_record;
using gtc_fe_detail::run_event;
using gtc_fe_detail::sdk_get;
using gtc_fe_detail::sdk_put;
using gtc_fe_detail::strides_for;
using gtc_fe_detail::VERSION;
#endif

extern "C" {

int gtc_fe_run(gtc_fe *fe, int plan, int event_kind, int seq, int layout, const int dims[4],
               void *data)
{
    if (!fe || !dims || !data) return GTC_FE_E_ARG;
    if (fe->failed) return fe->failed;
#ifdef WITH_FE_SDK
    if (fe->final_done) return fail(fe, GTC_FE_E_STATE, "run after final");
    int want_plan = 0, want_kind = 0, want_seq = 0;
    if (fe->events_done >= fe->n_events)
        return fail(fe, GTC_FE_E_STATE,
                    "event %d: all %d agreed events are done (n_init=%d n_cycles=%d)",
                    fe->events_done, fe->n_events, fe->n_init, fe->n_cycles);
    expected_event(fe, fe->events_done, &want_plan, &want_kind, &want_seq);
    if (plan != want_plan || event_kind != want_kind || seq != want_seq)
        return fail(fe, GTC_FE_E_STATE,
                    "event %d: run(plan=%s kind=%s seq=%d) is not the agreed next event (%s %s "
                    "seq=%d; n_init=%d n_cycles=%d)",
                    fe->events_done, plan == GTC_FE_PLAN_D2N ? "d2n" : "n2d",
                    event_kind == GTC_FE_EVENT_INIT ? "init" : "cycle", seq,
                    want_plan == GTC_FE_PLAN_D2N ? "d2n" : "n2d",
                    want_kind == GTC_FE_EVENT_INIT ? "init" : "cycle", want_seq, fe->n_init,
                    fe->n_cycles);
    /* Test hook for the group-reclaim check, never set otherwise:
     * DIDA_FE_GTC3_TEST_ABORT=<gid> makes that rank die on entering the event
     * whose index is DIDA_FE_GTC3_TEST_ABORT_AT (default 1, the second one),
     * after the handshake, while its peers are inside the exchange. */
    long long test_gid = -1, test_at = 1;
    if (env_int("DIDA_FE_GTC3_TEST_ABORT", &test_gid) && test_gid == fe->gid) {
        (void)env_int("DIDA_FE_GTC3_TEST_ABORT_AT", &test_at);
        if (fe->events_done == (int)test_at) {
            GTC3_LOG("TEST ABORT: injected failure at event %d", fe->events_done);
            abort();
        }
    }
    int strides[4];
    int rc = strides_for(fe, layout, dims, strides);
    if (rc) return rc;
    gtc_trans_mstage *sm = plan == GTC_FE_PLAN_N2D ? fe->plan.n2d : fe->plan.d2n;
    if (fe->type_code == GTC_FE_TYPE_F64)
        rc = run_event<double>(fe, sm, (double *)data, strides, fe->events_done, plan);
    else
        rc = run_event<float>(fe, sm, (float *)data, strides, fe->events_done, plan);
    if (rc) return rc;
    fe->events_done++;
    return GTC_FE_OK;
#else
    (void)plan;
    (void)event_kind;
    (void)seq;
    (void)layout;
    return fail(fe, GTC_FE_E_NOSDK, "DIDA_FE_EXCHANGE=gtc3 needs dida built with the FusionEngine SDK");
#endif
}

int gtc_fe_final(gtc_fe *fe)
{
    if (!fe) return GTC_FE_E_ARG;
    if (fe->failed) return fe->failed;
#ifdef WITH_FE_SDK
    if (fe->final_done) return GTC_FE_OK;
    if (fe->events_done != fe->n_events)
        return fail(fe, GTC_FE_E_STATE, "final after %d of %d agreed events", fe->events_done,
                    fe->n_events);
    if (fe->sync_mode == GTC_FE_SYNC_SLOTS || fe->sync_mode == GTC_FE_SYNC_SHM) {
        // No participant may tear down a service while a peer is still reading.
        const int rc = gtc_fe_detail::tree_finish(fe, fe->n_events, -1);
        if (rc) return rc;
    }
    char key[96];
    if (fe->role == GTC_FE_ROLE_NN) {
        const double done[FINAL_LEN] = {MAGIC, VERSION, (double)fe->gid, (double)fe->events_done};
        snprintf(key, sizeof key, GTC_FE_KEY("final/%d"), fe->gid);
        GTC3_LOG("final publish gid=%d events=%d", fe->gid, fe->events_done);
        const int rc = put_record(fe, key, done, FINAL_LEN);
        if (rc) return rc;
        GTC3_LOG("final published gid=%d", fe->gid);
    } else if (fe->gid == 0) {
        /* The last tree_finish proved that every exchange was consumed. This
         * proves that every NN rank also finished its own work. */
        GTC3_LOG("final wait for %d NN ranks", fe->nn_procs);
        for (int j = 0; j < fe->nn_procs; j++) {
            const int gid = fe->da_procs + j;
            double done[FINAL_LEN] = {0};
            snprintf(key, sizeof key, GTC_FE_KEY("final/%d"), gid);
            const int rc = get_record(fe, key, done, FINAL_LEN, 1);
            if (rc)
                return fail_after(fe, rc, "final missing: an NN rank has not finished its work",
                                  gid);
            if (done[0] != MAGIC || (int)done[1] != VERSION || (int)done[2] != gid ||
                (int)done[3] != fe->n_events)
                return fail(fe, GTC_FE_E_PROTO, "malformed final of gid %d", gid);
        }
        GTC3_LOG("final: all %d NN ranks confirmed %d events", fe->nn_procs, fe->n_events);
    }
    fe->final_done = true;
#endif
    return GTC_FE_OK;
}

int gtc_fe_destroy(gtc_fe *fe)
{
    if (!fe) return GTC_FE_E_ARG;
    const int code = fe->failed;
#ifdef WITH_FE_SDK
    GTC3_LOG("finish role=%s rank=%d gid=%d host=%s events=%d puts=%lld gets=%lld "
             "put_mb=%.1f get_mb=%.1f t_pack=%.3f t_put=%.3f t_get=%.3f t_fwd=%.3f "
             "t_unpack=%.3f t_sync=%.3f status=%d",
             fe->role == GTC_FE_ROLE_DA ? "da" : "nn", fe->rank, fe->gid, fe->host_name,
             fe->events_done, fe->n_put, fe->n_get, fe->bytes_put / 1048576.0,
             fe->bytes_get / 1048576.0, fe->t_pack, fe->t_put, fe->t_get, fe->t_fwd,
             fe->t_unpack, fe->t_sync, code);
    gtc_plan_release(&fe->plan);
    gtc_plan_clear(&fe->plan);
    if (fe->client) fs_data_close(fe->client);
#else
    fprintf(stderr, "[gtc3] destroy role=%d rank=%d status=%d\n", fe->role, fe->rank, code);
#endif
    delete fe;
    return code;
}

}  // extern "C"
