#include <ctype.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <klapack.h>
#include <kblas.h>


double wall_time(void) { return 0.0;}

typedef int int_t;
#ifdef USE_DOUBLE
typedef double data_t;
#define PREFIX d
#else
typedef float data_t;
#define PREFIX s
#endif

#ifdef DEBUG
#define myprintf(format, ...)            \
    do {                                \
        if (rk == 0)                \
            printf(format, ##__VA_ARGS__); \
    } while (0)
#else
#define myprintf(format, ...)
#endif

const char* description = "PBJ";
// #define PBJ_DEBUG
// #define PBJ_PERF

#ifdef USE_DOUBLE
extern void dgeqp3_(const int_t* m, const int_t* n, data_t* a, const int_t* lda,
                    int_t* jpvt, data_t* tau, data_t* work, const int_t* lwork,
                    int_t* info);
extern void dgeqrt_(const int_t* m, const int_t* n, const int_t* nb, data_t* a,
                    const int_t* lda, data_t* t, const int_t* ldt, data_t* work,
                    int_t* info);
extern void dgemqrt_(const char* side, const char* trans, const int_t* m, const int_t* n,
                     const int_t* k, const int_t* nb, const data_t* v, const int_t* ldv,
                     const data_t* t, const int_t* ldt, data_t* c, const int_t* ldc,
                     data_t* work, int_t* info);
#define syevd dsyevd_
#define gemm  dgemm_
#define lange dlange_
#define geqrf dgeqrf_
#define orgqr dorgqr_
#define ormqr dormqr_
#define geqp3 dgeqp3_
#define geqrt dgeqrt_
#define gemqrt dgemqrt_
#define cblas_xgemm cblas_dgemm
#define cblas_xsyrk cblas_dsyrk
#define cblas_xswap cblas_dswap
#define pjb_sqrt sqrt
#define pjb_fabs fabs
#else
extern void sgeqp3_(const int_t* m, const int_t* n, data_t* a, const int_t* lda,
                    int_t* jpvt, data_t* tau, data_t* work, const int_t* lwork,
                    int_t* info);
extern void sgeqrt_(const int_t* m, const int_t* n, const int_t* nb, data_t* a,
                    const int_t* lda, data_t* t, const int_t* ldt, data_t* work,
                    int_t* info);
extern void sgemqrt_(const char* side, const char* trans, const int_t* m, const int_t* n,
                     const int_t* k, const int_t* nb, const data_t* v, const int_t* ldv,
                     const data_t* t, const int_t* ldt, data_t* c, const int_t* ldc,
                     data_t* work, int_t* info);
#define syevd ssyevd_
#define gemm  sgemm_
#define lange slange_
#define geqrf sgeqrf_
#define orgqr sorgqr_
#define ormqr sormqr_
#define geqp3 sgeqp3_
#define geqrt sgeqrt_
#define gemqrt sgemqrt_
#define cblas_xgemm cblas_sgemm
#define cblas_xsyrk cblas_ssyrk
#define cblas_xswap cblas_sswap
#define pjb_sqrt sqrtf
#define pjb_fabs fabsf
#endif

#define PJB_IDX(i, j, ld) ((i) + (j) * (ld))

typedef enum {
  PJB_MAT = 0,
  PJB_QR_RRT,
  PJB_QR_RTR,
  PJB_QR_PIV_RRT,
  PJB_QR_PIV_RTR,
  PJB_QR_LQ_LLT,
  PJB_QR_LQ_LTL
} pjb_candidate_t;

typedef enum {
  PERF_GEMM = 0,
  PERF_SYRK,
  PERF_SYEVD,
  PERF_GEQRF,
  PERF_GEQP3,
  PERF_ORGQR,
  PERF_NORM,
  PERF_RESTORE,
  PERF_PREP_COPY,
  PERF_PREP_ZERO,
  PERF_PREP_TRANS,
  PERF_PREP_MAKE_LOWER,
  PERF_SCAN,
  PERF_PACK,
  PERF_UPDATE_A,
  PERF_SYMFILL,
  PERF_ZERO_OFFDIAG,
  PERF_SET_DIAG,
  PERF_UPDATE_V,
  PERF_SORT_SWAP,
  PERF_SYEVD_QUERY,
  PERF_RESTORE_VAL,
  PERF_TOTAL,
  PERF_COUNT
} pjb_perf_kind_t;

typedef enum {
  PERFSEG_PREBJ = 0,
  PERFSEG_BJ,
  PERFSEG_POSTBJ,
  PERFSEG_COUNT
} pjb_perf_seg_t;

typedef struct {
  pjb_perf_seg_t seg;
  pjb_perf_kind_t kind;
  const char* name;
} pjb_perf_item_t;

typedef struct {
  long long calls;
  double time;
} pjb_perf_stat_t;

typedef struct {
  data_t* orig;
  data_t* cand;
  data_t* aux;
  data_t* restore_tau;
  data_t* colbuf;
  data_t* outbuf;
  data_t* small;
  data_t* evalbuf;
  data_t* tau;
  data_t* shared_work;
  int_t shared_lwork;
#ifdef PBJ_DEBUG
  data_t* dbg_input_orig;
  data_t* dbg_inner_v;
  data_t* dbg_vec;
  data_t* dbg_shared_work;
  int_t dbg_shared_lwork;
  int_t* dbg_iwork;
  int_t dbg_liwork;
#endif
} pjb_workspace_t;

typedef struct {
  data_t* work;
  int_t lwork;
  int_t* iwork;
  int_t liwork;
} pjb_diag_buf_t;

typedef struct {
  int valid;
  data_t a_frob;
  int_t num_iter;
  data_t sweep;
  data_t gemm_gf;
  int_t eigh_calls;
  data_t eigh_gf;
  data_t total_gf;
  data_t coeff;
  data_t offdiag;
  data_t inner_eigdiff;
  data_t inner_ortho;
  data_t inner_resid;
  int reason;
} pjb_compare_stats_t;

static pjb_perf_stat_t g_perf[PERFSEG_COUNT][PERF_COUNT];
static pjb_perf_seg_t g_perf_seg = PERFSEG_PREBJ;
static double g_perf_total = 0.0;
static int g_perf_enabled = 1;
static int g_pjb_implicit_q = 0;
static int g_pjb_use_geqrt = 0;
static pjb_diag_buf_t g_pjb_diag_buf = {NULL, 0, NULL, 0};
static const pjb_perf_item_t kPerfItems[] = {
    {PERFSEG_PREBJ, PERF_SYRK, "prebj_syrk"},
    {PERFSEG_PREBJ, PERF_GEQRF, "prebj_geqrf"},
    {PERFSEG_PREBJ, PERF_GEQP3, "prebj_geqp3"},
    {PERFSEG_PREBJ, PERF_ORGQR, "prebj_orgqr"},
    {PERFSEG_PREBJ, PERF_PREP_COPY, "prebj_prep_copy"},
    {PERFSEG_PREBJ, PERF_PREP_ZERO, "prebj_prep_zero"},
    {PERFSEG_PREBJ, PERF_PREP_TRANS, "prebj_prep_trans"},
    {PERFSEG_PREBJ, PERF_PREP_MAKE_LOWER, "prebj_prep_mklo"},
    {PERFSEG_PREBJ, PERF_SYEVD_QUERY, "prebj_syevd_qry"},
    {PERFSEG_BJ, PERF_GEMM, "bj_gemm"},
    {PERFSEG_BJ, PERF_SYEVD, "bj_syevd"},
    {PERFSEG_BJ, PERF_NORM, "bj_norm"},
    {PERFSEG_BJ, PERF_SCAN, "bj_scan"},
    {PERFSEG_BJ, PERF_PACK, "bj_pack"},
    {PERFSEG_BJ, PERF_UPDATE_A, "bj_update_a"},
    {PERFSEG_BJ, PERF_SYMFILL, "bj_symfill"},
    {PERFSEG_BJ, PERF_ZERO_OFFDIAG, "bj_zero_off"},
    {PERFSEG_BJ, PERF_SET_DIAG, "bj_set_diag"},
    {PERFSEG_BJ, PERF_UPDATE_V, "bj_update_v"},
    {PERFSEG_BJ, PERF_SORT_SWAP, "bj_sort_swap"},
    {PERFSEG_BJ, PERF_SYEVD_QUERY, "bj_syevd_qry"},
    {PERFSEG_POSTBJ, PERF_GEMM, "postbj_gemm"},
    {PERFSEG_POSTBJ, PERF_RESTORE, "postbj_restore"},
    {PERFSEG_POSTBJ, PERF_RESTORE_VAL, "postbj_rest_val"},
};
#ifdef PBJ_DEBUG
static int g_pjb_compare_printed = 0;
#endif

static void pjb_perf_set_seg(pjb_perf_seg_t seg) { g_perf_seg = seg; }

static void pjb_perf_set_enabled(int enabled) { g_perf_enabled = enabled; }

static void pjb_perf_add_seg(pjb_perf_seg_t seg, pjb_perf_kind_t kind, double elapsed) {
  g_perf[seg][kind].calls += 1;
  g_perf[seg][kind].time += elapsed;
}

static int pjb_env_bool(const char* name, int defval);
static int pjb_streq_nocase(const char* lhs, const char* rhs);
static int_t pjb_local_syevd_query(int_t m, int_t* liwork);
static int pjb_attach_diag_workspace(pjb_workspace_t* ws, int_t n);

static const char* pjb_candidate_name(pjb_candidate_t cand) {
  switch (cand) {
    case PJB_MAT:
      return "mat";
    case PJB_QR_RRT:
      return "qr_rrt";
    case PJB_QR_RTR:
      return "qr_rtr";
    case PJB_QR_PIV_RRT:
      return "qr_piv_rrt";
    case PJB_QR_PIV_RTR:
      return "qr_piv_rtr";
    case PJB_QR_LQ_LLT:
      return "qr_lq_llt";
    case PJB_QR_LQ_LTL:
      return "qr_lq_ltl";
    default:
      return "mat";
  }
}

static void pjb_perf_reset(void) {
  memset(g_perf, 0, sizeof(g_perf));
  g_perf_seg = PERFSEG_PREBJ;
  g_perf_total = 0.0;
  g_perf_enabled = 1;
  g_pjb_implicit_q = 0;
  g_pjb_use_geqrt = 0;
}

#ifdef PBJ_PERF
#define PBJ_PERF_ADD(kind, elapsed)                 \
  do {                                              \
    if (g_perf_enabled) pjb_perf_add_seg(g_perf_seg, (kind), (elapsed)); \
  } while (0)
#define PBJ_PERF_TIMER_START(var) double var = -wall_time()
#define PBJ_PERF_TIMER_RESTART(var)      \
  do {                                   \
    (var) = -wall_time();                \
  } while (0)
#define PBJ_PERF_TIMER_STOP_ADD(var, kind) \
  do {                                     \
    (var) += wall_time();                  \
    PBJ_PERF_ADD((kind), (var));           \
  } while (0)
#else
#define PBJ_PERF_ADD(kind, elapsed) \
  do {                              \
    (void)(kind);                   \
    (void)(elapsed);                \
  } while (0)
#define PBJ_PERF_TIMER_START(var) double var = 0.0
#define PBJ_PERF_TIMER_RESTART(var) \
  do {                              \
    (void)(var);                    \
  } while (0)
#define PBJ_PERF_TIMER_STOP_ADD(var, kind) \
  do {                                     \
    (void)(var);                           \
    (void)(kind);                          \
  } while (0)
#endif
#define pjb_perf_add(kind, elapsed) PBJ_PERF_ADD((kind), (elapsed))

static void pjb_print_meta(pjb_candidate_t cand, int_t n, int_t bs, int_t max_iter,
                           data_t err, int_t info) {
  myprintf("[pbj-perf] candidate=%s n=%d bs=%d max_iter=%d err=%e info=%d\n",
           pjb_candidate_name(cand), n, bs, max_iter, err, info);
}

static void pjb_perf_print(pjb_candidate_t cand, int_t n, int_t bs, int_t max_iter,
                           data_t err, int_t info) {
#ifdef PBJ_PERF
  pjb_print_meta(cand, n, bs, max_iter, err, info);
  double total = g_perf_total;
  double accounted = 0.0;
  for (size_t idx = 0; idx < sizeof(kPerfItems) / sizeof(kPerfItems[0]); ++idx) {
    const pjb_perf_item_t* item = &kPerfItems[idx];
    accounted += g_perf[item->seg][item->kind].time;
  }
  double misc = total - accounted;
  if (misc < 0.0 && pjb_fabs((data_t)misc) < (data_t)1e-9) misc = 0.0;

  myprintf("[pbj-perf] ---------------- breakdown ----------------\n");
  myprintf("[pbj-perf] %-18s %10s %12s %9s\n", "stage", "calls", "time(s)", "ratio%");
  for (size_t idx = 0; idx < sizeof(kPerfItems) / sizeof(kPerfItems[0]); ++idx) {
    const pjb_perf_item_t* item = &kPerfItems[idx];
    double ratio = (total > 0.0) ? (g_perf[item->seg][item->kind].time * 100.0 / total) : 0.0;
    myprintf("[pbj-perf] %-18s %10lld %12.6f %8.2f%%\n", item->name,
             g_perf[item->seg][item->kind].calls, g_perf[item->seg][item->kind].time, ratio);
  }
  myprintf("[pbj-perf] %-18s %10s %12.6f %8.2f%%\n", "misc", "-", misc,
           (total > 0.0) ? (misc * 100.0 / total) : 0.0);
  myprintf("[pbj-perf] %-18s %10s %12.6f %8.2f%%\n", "accounted", "-", accounted,
           (total > 0.0) ? (accounted * 100.0 / total) : 0.0);
  myprintf("[pbj-perf] %-18s %10lld %12.6f %8.2f%%\n", "total", 1LL, total,
           (total > 0.0) ? 100.0 : 0.0);
#else
  (void)cand;
  (void)n;
  (void)bs;
  (void)max_iter;
  (void)err;
  (void)info;
#endif
}

static void pjb_set_identity(data_t* a, int_t lda, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < n; ++i) {
      a[PJB_IDX(i, j, lda)] = (i == j) ? (data_t)1 : (data_t)0;
    }
  }
}

static void pjb_copy_matrix(const data_t* src, int_t ldsrc, data_t* dst, int_t lddst,
                            int_t m, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < m; ++i) {
      dst[PJB_IDX(i, j, lddst)] = src[PJB_IDX(i, j, ldsrc)];
    }
  }
}

static void pjb_zero_matrix(data_t* a, int_t lda, int_t m, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < m; ++i) {
      a[PJB_IDX(i, j, lda)] = (data_t)0;
    }
  }
}

static void pjb_symmetrize_lower_to_full(data_t* a, int_t lda, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = j + 1; i < n; ++i) {
      a[PJB_IDX(j, i, lda)] = a[PJB_IDX(i, j, lda)];
    }
  }
}

static void pjb_zero_strict_lower(data_t* a, int_t lda, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = j + 1; i < n; ++i) {
      a[PJB_IDX(i, j, lda)] = (data_t)0;
    }
  }
}

static void pjb_make_lower_from_upper_transpose(const data_t* upper, int_t ldu,
                                                data_t* lower, int_t ldl, int_t n) {
  pjb_zero_matrix(lower, ldl, n, n);
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i <= j; ++i) {
      lower[PJB_IDX(j, i, ldl)] = upper[PJB_IDX(i, j, ldu)];
    }
  }
}

static void pjb_transpose_copy(const data_t* src, int_t ldsrc, data_t* dst,
                               int_t lddst, int_t n) {
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < n; ++i) {
      dst[PJB_IDX(j, i, lddst)] = src[PJB_IDX(i, j, ldsrc)];
    }
  }
}

static void pjb_apply_gemm(const data_t* a, const data_t* bmat, data_t* c, int_t m,
                           int_t n, int_t k) {
  const data_t alpha = (data_t)1;
  const data_t beta = (data_t)0;
  BLASINT bm = (BLASINT)m;
  BLASINT bn = (BLASINT)n;
  BLASINT bk = (BLASINT)k;
  PBJ_PERF_TIMER_START(t);
  cblas_xgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, bm, bn, bk, alpha, a, bm,
              bmat, bk, beta, c, bm);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEMM);
}

static void pjb_apply_syrk(data_t* c, const data_t* a, int_t n, CBLAS_TRANSPOSE trans) {
  const data_t alpha = (data_t)1;
  const data_t beta = (data_t)0;
  BLASINT bn = (BLASINT)n;
  PBJ_PERF_TIMER_START(t);
  cblas_xsyrk(CblasColMajor, CblasLower, trans, bn, bn, alpha, a, bn, beta, c, bn);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_SYRK);
  pjb_symmetrize_lower_to_full(c, n, n);
}

static void pjb_swap_columns(data_t* a, int_t lda, int_t n, int_t c0, int_t c1) {
  BLASINT bn = (BLASINT)n;
  if (c0 == c1) return;
  cblas_xswap(bn, a + (size_t)c0 * lda, 1, a + (size_t)c1 * lda, 1);
}

static data_t pjb_matrix_norm_lange(const char* norm, const data_t* a, int_t lda, int_t n) {
  data_t work_dummy = (data_t)0;
  PBJ_PERF_TIMER_START(t);
  data_t v = lange(norm, &n, &n, (data_t*)a, &lda, &work_dummy);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_NORM);
  return v;
}

static data_t pjb_matrix_fro(const data_t* a, int_t lda, int_t n) {
  return pjb_matrix_norm_lange("F", a, lda, n);
}

static void pjb_block_range(int_t blk, int_t bs, int_t n, int_t* s, int_t* e) {
  *s = blk * bs;
  *e = *s + bs;
  if (*e > n) *e = n;
}

static int_t pjb_qr_block_nb(int_t n, int_t bs) {
  int_t nb = (bs > 0 && bs < n) ? bs : n;
  return (nb > 0) ? nb : 1;
}

static int_t pjb_qr_coeff_size(int_t n, int_t bs, int use_geqrt) {
  return use_geqrt ? (pjb_qr_block_nb(n, bs) * n) : n;
}

static data_t pjb_frob2_block(const data_t* a, int_t lda, int_t si, int_t ei, int_t sj,
                              int_t ej) {
  data_t sum = (data_t)0;
  for (int_t j = sj; j < ej; ++j) {
    for (int_t i = si; i < ei; ++i) {
      data_t v = a[PJB_IDX(i, j, lda)];
      sum += v * v;
    }
  }
  return sum;
}

static data_t pjb_scan_offdiag(const data_t* a, int_t lda, int_t n, int_t bs,
                               int_t* ii, int_t* jj) {
  int_t wn = (n + bs - 1) / bs;
  data_t offsum = (data_t)0;
  data_t max_weight = (data_t)-1;
  PBJ_PERF_TIMER_START(t);
  *ii = 0;
  *jj = 0;
  for (int_t jb = 0; jb < wn; ++jb) {
    int_t sj, ej;
    pjb_block_range(jb, bs, n, &sj, &ej);
    for (int_t ib = 0; ib < jb; ++ib) {
      int_t si, ei;
      pjb_block_range(ib, bs, n, &si, &ei);
      data_t w = pjb_frob2_block(a, lda, si, ei, sj, ej);
      offsum += w;
      if (w > max_weight) {
        max_weight = w;
        *ii = ib;
        *jj = jb;
      }
    }
  }
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_SCAN);
  return pjb_sqrt((data_t)2 * offsum);
}

static int_t pjb_query_lapack_work_geqrf(int_t n) {
  int_t info = 0;
  int_t lwork = -1;
  data_t wkopt = 0;
  data_t a = 0;
  data_t tau = 0;
  geqrf(&n, &n, &a, &n, &tau, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t pjb_query_lapack_work_ormqr(int_t n) {
  int_t info = 0;
  int_t lwork = -1;
  data_t wkopt = 0;
  data_t a = 0;
  data_t tau = 0;
  data_t c = 0;
  char side = 'L', trans = 'N';
  ormqr(&side, &trans, &n, &n, &n, &a, &n, &tau, &c, &n, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t pjb_query_lapack_work_orgqr(int_t n) {
  int_t info = 0;
  int_t lwork = -1;
  data_t wkopt = 0;
  data_t a = 0;
  data_t tau = 0;
  orgqr(&n, &n, &n, &a, &n, &tau, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t pjb_query_lapack_work_geqp3(int_t n) {
  int_t info = 0;
  int_t lwork = -1;
  data_t wkopt = 0;
  data_t a = 0;
  data_t tau = 0;
  int_t jpvt = 0;
  geqp3(&n, &n, &a, &n, &jpvt, &tau, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : (3 * n + 1);
}

static int_t pjb_query_lapack_work_geqrt(int_t n, int_t bs) {
  return pjb_qr_block_nb(n, bs) * ((n > 0) ? n : 1);
}

static int_t pjb_query_lapack_work_gemqrt(int_t n, int_t bs) {
  return pjb_qr_block_nb(n, bs) * ((n > 0) ? n : 1);
}

int_t pbj_query_compute_liwork(int_t n, int_t bs) {
  int_t blk = (2 * bs < n) ? (2 * bs) : n;
  int_t syevd_liwork = 1;
  (void)pjb_local_syevd_query(blk, &syevd_liwork);
  return (syevd_liwork > n) ? syevd_liwork : n;
}

int_t pbj_query_compute_lwork(int_t n, int_t bs) {
  int_t blk = (2 * bs < n) ? (2 * bs) : n;
  int use_geqrt = pjb_env_bool("PBJ_QRT", g_pjb_use_geqrt);
  int_t geqrf_ws = pjb_query_lapack_work_geqrf(n);
  int_t orgqr_ws = pjb_query_lapack_work_orgqr(n);
  int_t ormqr_ws = pjb_query_lapack_work_ormqr(n);
  int_t geqrt_ws = pjb_query_lapack_work_geqrt(n, bs);
  int_t gemqrt_ws = pjb_query_lapack_work_gemqrt(n, bs);
  int_t geqp3_ws = pjb_query_lapack_work_geqp3(n);
  int_t factor_ws = use_geqrt ? geqrt_ws : geqrf_ws;
  if ((use_geqrt ? gemqrt_ws : orgqr_ws) > factor_ws) {
    factor_ws = use_geqrt ? gemqrt_ws : orgqr_ws;
  }
  if ((use_geqrt ? gemqrt_ws : ormqr_ws) > factor_ws) {
    factor_ws = use_geqrt ? gemqrt_ws : ormqr_ws;
  }
  if (geqp3_ws > factor_ws) factor_ws = geqp3_ws;
  int_t syevd_liwork = 1;
  int_t syevd_ws = pjb_local_syevd_query(blk, &syevd_liwork);
  int_t shared_ws = (factor_ws > syevd_ws) ? factor_ws : syevd_ws;
  return 3 * n * n + 2 * n * blk + blk * blk + blk +
         2 * pjb_qr_coeff_size(n, bs, use_geqrt) + shared_ws;
}

int_t pbj_query_diag_liwork(int_t n, int_t bs) {
  (void)bs;
#ifdef PBJ_DEBUG
  int_t syevd_liwork = 1;
  (void)pjb_local_syevd_query(n, &syevd_liwork);
  return (syevd_liwork > n) ? syevd_liwork : n;
#else
  (void)n;
  return 0;
#endif
}

int_t pbj_query_diag_lwork(int_t n, int_t bs) {
  (void)bs;
#ifdef PBJ_DEBUG
  int_t syevd_liwork = 1;
  int_t syevd_ws = pjb_local_syevd_query(n, &syevd_liwork);
  return 2 * n * n + n + syevd_ws;
#else
  (void)n;
  return 0;
#endif
}

void pbj_set_diag_workspace(data_t* work, int_t lwork, int_t* iwork, int_t liwork) {
  g_pjb_diag_buf.work = work;
  g_pjb_diag_buf.lwork = lwork;
  g_pjb_diag_buf.iwork = iwork;
  g_pjb_diag_buf.liwork = liwork;
}

static void pjb_workspace_init(pjb_workspace_t* ws, int_t n, int_t bs, data_t* work) {
  int_t blk = (2 * bs < n) ? (2 * bs) : n;
  int_t qr_coeff_size = pjb_qr_coeff_size(n, bs, g_pjb_use_geqrt);
  int_t offset = 0;
  ws->orig = work + offset;
  offset += n * n;
  ws->cand = work + offset;
  offset += n * n;
  ws->aux = work + offset;
  offset += n * n;
  ws->restore_tau = work + offset;
  offset += qr_coeff_size;
  ws->colbuf = work + offset;
  offset += n * blk;
  ws->outbuf = work + offset;
  offset += n * blk;
  ws->small = work + offset;
  offset += blk * blk;
  ws->evalbuf = work + offset;
  offset += blk;
  ws->tau = work + offset;
  offset += qr_coeff_size;
#ifdef PBJ_DEBUG
  ws->dbg_input_orig = NULL;
  ws->dbg_inner_v = NULL;
  ws->dbg_vec = NULL;
  ws->dbg_shared_work = NULL;
  ws->dbg_shared_lwork = 0;
  ws->dbg_iwork = NULL;
  ws->dbg_liwork = 0;
#endif
  ws->shared_work = work + offset;
  ws->shared_lwork = pbj_query_compute_lwork(n, bs) - offset;
}

static int pjb_attach_diag_workspace(pjb_workspace_t* ws, int_t n) {
#ifdef PBJ_DEBUG
  int_t need_lwork = pbj_query_diag_lwork(n, 0);
  int_t need_liwork = pbj_query_diag_liwork(n, 0);
  if (g_pjb_diag_buf.work == NULL || g_pjb_diag_buf.iwork == NULL) return 0;
  if (g_pjb_diag_buf.lwork < need_lwork || g_pjb_diag_buf.liwork < need_liwork) return 0;
  int_t offset = 0;
  ws->dbg_input_orig = g_pjb_diag_buf.work + offset;
  offset += n * n;
  ws->dbg_inner_v = g_pjb_diag_buf.work + offset;
  offset += n * n;
  ws->dbg_vec = g_pjb_diag_buf.work + offset;
  offset += n;
  ws->dbg_shared_work = g_pjb_diag_buf.work + offset;
  ws->dbg_shared_lwork = g_pjb_diag_buf.lwork - offset;
  ws->dbg_iwork = g_pjb_diag_buf.iwork;
  ws->dbg_liwork = g_pjb_diag_buf.liwork;
  return 1;
#else
  (void)ws;
  (void)n;
  return 0;
#endif
}

static int_t pjb_check_args(int_t n, int_t bs, int_t max_iter, data_t err, const data_t* a,
                            int_t lda, data_t* v, int_t ldv, data_t* w, data_t* work,
                            int_t lwork) {
  if (n < 0) return -1;
  if (bs <= 0) return -2;
  if (max_iter < 0) return -3;
  if (err < (data_t)0) return -4;
  if (a == NULL && lwork >= 0) return -5;
  if (lda < ((n > 0) ? n : 1)) return -6;
  if (v == NULL && lwork >= 0) return -7;
  if (ldv < ((n > 0) ? n : 1)) return -8;
  if (w == NULL && lwork >= 0) return -9;
  if (work == NULL && lwork >= 0) return -10;
  return 0;
}

static data_t pjb_default_err(void) {
#ifdef USE_DOUBLE
  return (data_t)1e-12;
#else
  return (data_t)1e-6f;
#endif
}

static int_t pjb_env_int(const char* name, int_t defval) {
  const char* s = getenv(name);
  if (s == NULL || *s == '\0') return defval;
  char* end = NULL;
  long v = strtol(s, &end, 10);
  if (end == s) return defval;
  return (int_t)v;
}

static data_t pjb_env_real(const char* name, data_t defval) {
  const char* s = getenv(name);
  if (s == NULL || *s == '\0') return defval;
  char* end = NULL;
  double v = strtod(s, &end);
  if (end == s) return defval;
  return (data_t)v;
}

static int pjb_env_bool(const char* name, int defval) {
  const char* s = getenv(name);
  if (s == NULL || *s == '\0') return defval;
  if (pjb_streq_nocase(s, "1") || pjb_streq_nocase(s, "true") || pjb_streq_nocase(s, "yes") ||
      pjb_streq_nocase(s, "on"))
    return 1;
  if (pjb_streq_nocase(s, "0") || pjb_streq_nocase(s, "false") || pjb_streq_nocase(s, "no") ||
      pjb_streq_nocase(s, "off"))
    return 0;
  return defval;
}

static int pjb_streq_nocase(const char* lhs, const char* rhs) {
  while (*lhs != '\0' && *rhs != '\0') {
    if (tolower((unsigned char)*lhs) != tolower((unsigned char)*rhs)) return 0;
    ++lhs;
    ++rhs;
  }
  return *lhs == '\0' && *rhs == '\0';
}

static int pjb_candidate_needs_left_restore(pjb_candidate_t cand) {
  return cand == PJB_QR_RRT || cand == PJB_QR_PIV_RRT || cand == PJB_QR_LQ_LLT ||
         cand == PJB_QR_LQ_LTL;
}

static int pjb_candidate_uses_explicit_restore_buffer(pjb_candidate_t cand) {
  return !g_pjb_implicit_q && pjb_candidate_needs_left_restore(cand);
}

static pjb_candidate_t pjb_candidate_from_env(void) {
  const char* s = getenv("PBJ_CANDIDATE");
  if (s == NULL || *s == '\0') return PJB_MAT;
  if (pjb_streq_nocase(s, "mat") || pjb_streq_nocase(s, "pbj_mat")) return PJB_MAT;
  if (pjb_streq_nocase(s, "qr_rrt") || pjb_streq_nocase(s, "pbj_qr_rrt"))
    return PJB_QR_RRT;
  if (pjb_streq_nocase(s, "qr_rtr") || pjb_streq_nocase(s, "pbj_qr_rtr"))
    return PJB_QR_RTR;
  if (pjb_streq_nocase(s, "qr_piv_rrt") || pjb_streq_nocase(s, "pbj_qr_piv_rrt"))
    return PJB_QR_PIV_RRT;
  if (pjb_streq_nocase(s, "qr_piv_rtr") || pjb_streq_nocase(s, "pbj_qr_piv_rtr"))
    return PJB_QR_PIV_RTR;
  if (pjb_streq_nocase(s, "qr_lq_llt") || pjb_streq_nocase(s, "pbj_qr_lq_llt"))
    return PJB_QR_LQ_LLT;
  if (pjb_streq_nocase(s, "qr_lq_ltl") || pjb_streq_nocase(s, "pbj_qr_lq_ltl"))
    return PJB_QR_LQ_LTL;
  return PJB_MAT;
}

static int_t pjb_apply_q_left(data_t* qr_fact, data_t* tau, data_t* v, int_t n,
                              int_t bs, int use_geqrt, data_t* shared_work,
                              int_t shared_lwork) {
  int_t info = 0;
  PBJ_PERF_TIMER_START(t);
  if (use_geqrt) {
    char side = 'L', trans = 'N';
    int_t nb = pjb_qr_block_nb(n, bs);
    int_t ldt = nb;
    gemqrt(&side, &trans, &n, &n, &n, &nb, qr_fact, &n, tau, &ldt, v, &n, shared_work,
           &info);
  } else {
    char side = 'L', trans = 'N';
    ormqr(&side, &trans, &n, &n, &n, qr_fact, &n, tau, v, &n, shared_work, &shared_lwork,
          &info);
  }
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_RESTORE);
  return info;
}

static int_t pjb_build_q_matrix(data_t* qr_fact, data_t* qdst, int_t n, data_t* tau,
                                int_t bs, int use_geqrt, data_t* shared_work,
                                int_t shared_lwork) {
  int_t info = 0;
  PBJ_PERF_TIMER_START(t);
  if (use_geqrt) {
    char side = 'L', trans = 'N';
    int_t nb = pjb_qr_block_nb(n, bs);
    int_t ldt = nb;
    pjb_set_identity(qdst, n, n);
    gemqrt(&side, &trans, &n, &n, &n, &nb, qr_fact, &n, tau, &ldt, qdst, &n,
           shared_work, &info);
  } else {
    pjb_copy_matrix(qr_fact, n, qdst, n, n, n);
    orgqr(&n, &n, &n, qdst, &n, tau, shared_work, &shared_lwork, &info);
  }
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_ORGQR);
  return info;
}

static int_t pjb_factor_qr(data_t* a, int_t n, int_t bs, bool pivoting, int_t* jpvt,
                           int use_geqrt, data_t* tau, data_t* shared_work,
                           int_t shared_lwork) {
  int_t info = 0;
  PBJ_PERF_TIMER_START(t);
  if (pivoting) {
    geqp3(&n, &n, a, &n, jpvt, tau, shared_work, &shared_lwork, &info);
    PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEQP3);
  } else if (use_geqrt) {
    int_t nb = pjb_qr_block_nb(n, bs);
    int_t ldt = nb;
    geqrt(&n, &n, &nb, a, &n, tau, &ldt, shared_work, &info);
    PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEQRF);
  } else {
    geqrf(&n, &n, a, &n, tau, shared_work, &shared_lwork, &info);
    PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEQRF);
  }
  return info;
}

static void pjb_restore_values_if_needed(pjb_candidate_t cand, data_t* w, int_t n) {
  if (cand == PJB_MAT) return;
  PBJ_PERF_TIMER_START(t);
  for (int_t i = 0; i < n; ++i) {
    data_t val = w[i];
    if (val < (data_t)0) val = (data_t)0;
    w[i] = pjb_sqrt(val);
  }
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_RESTORE_VAL);
}

static int_t pjb_prepare_candidate(pjb_candidate_t cand, const data_t* a, int_t lda,
                                   int_t n, int_t bs, pjb_workspace_t* ws, int_t* jpvt) {
  data_t* tau = ws->tau;
  PBJ_PERF_TIMER_START(t);

  if (cand == PJB_MAT) {
    PBJ_PERF_TIMER_RESTART(t);
    pjb_copy_matrix(a, lda, ws->cand, n, n, n);
    PBJ_PERF_TIMER_STOP_ADD(t, PERF_PREP_COPY);
    return 0;
  }

  PBJ_PERF_TIMER_RESTART(t);
  pjb_copy_matrix(a, lda, ws->orig, n, n, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_PREP_COPY);
  if (jpvt != NULL) {
    for (int_t i = 0; i < n; ++i) jpvt[i] = 0;
  }

  bool pivoting = (cand == PJB_QR_PIV_RRT || cand == PJB_QR_PIV_RTR);
  int use_geqrt = g_pjb_use_geqrt && !pivoting;
  int_t info =
      pjb_factor_qr(ws->orig, n, bs, pivoting, jpvt, use_geqrt, tau, ws->shared_work,
                    ws->shared_lwork);
  if (info != 0) {
    return info;
  }

  if (cand == PJB_QR_RRT || cand == PJB_QR_PIV_RRT || cand == PJB_QR_LQ_LLT) {
    pjb_copy_matrix(ws->orig, n, ws->aux, n, n, n);
    if (cand == PJB_QR_LQ_LLT) {
      memcpy(ws->restore_tau, tau,
             sizeof(data_t) * (size_t)pjb_qr_coeff_size(n, bs, g_pjb_use_geqrt));
    }
  }

  PBJ_PERF_TIMER_RESTART(t);
  pjb_zero_strict_lower(ws->orig, n, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_PREP_ZERO);

  if (cand == PJB_QR_RRT || cand == PJB_QR_PIV_RRT) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasNoTrans);
    if (!g_pjb_implicit_q) {
      info = pjb_build_q_matrix(ws->aux, ws->orig, n, tau, bs, use_geqrt,
                                ws->shared_work, ws->shared_lwork);
      if (info != 0) {
        return info;
      }
      pjb_copy_matrix(ws->orig, n, ws->aux, n, n, n);
    }
    return 0;
  }
  if (cand == PJB_QR_RTR || cand == PJB_QR_PIV_RTR) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasTrans);
    return 0;
  }

  PBJ_PERF_TIMER_RESTART(t);
  pjb_transpose_copy(ws->orig, n, ws->cand, n, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_PREP_TRANS);
  info =
      pjb_factor_qr(ws->cand, n, bs, false, NULL, g_pjb_use_geqrt, tau, ws->shared_work,
                    ws->shared_lwork);
  if (info != 0) {
    return info;
  }

  if (cand == PJB_QR_LQ_LTL) {
    pjb_copy_matrix(ws->cand, n, ws->aux, n, n, n);
  }

  PBJ_PERF_TIMER_RESTART(t);
  pjb_make_lower_from_upper_transpose(ws->cand, n, ws->orig, n, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_PREP_MAKE_LOWER);
  if (cand == PJB_QR_LQ_LLT) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasNoTrans);
  } else {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasTrans);
  }
  if (!g_pjb_implicit_q && pjb_candidate_needs_left_restore(cand)) {
    data_t* q_tau = (cand == PJB_QR_LQ_LLT) ? ws->restore_tau : tau;
    info = pjb_build_q_matrix(ws->aux, ws->orig, n, q_tau, bs, g_pjb_use_geqrt,
                              ws->shared_work, ws->shared_lwork);
    if (info != 0) {
      return info;
    }
    pjb_copy_matrix(ws->orig, n, ws->aux, n, n, n);
  }
  return 0;
}

static data_t pjb_matrix_one_norm(const data_t* a, int_t lda, int_t n) {
  return pjb_matrix_norm_lange("1", a, lda, n);
}

static data_t pjb_eigvals_diff_metric(const data_t* e, const data_t* ref_e, int_t n,
                                      data_t eps) {
  data_t maxeig = (data_t)0;
  data_t maxel = (data_t)0;
  for (int_t i = 0; i < n; ++i) {
    data_t abs_e = pjb_fabs(e[i]);
    data_t abs_ref = pjb_fabs(ref_e[i]);
    data_t maxtmp = (abs_e > abs_ref) ? abs_e : abs_ref;
    data_t diff = pjb_fabs(abs_e - abs_ref);
    if (maxtmp > maxeig) maxeig = maxtmp;
    if (diff > maxel) maxel = diff;
  }
  if (maxeig == (data_t)0) return (data_t)0;
  return maxel / (maxeig * (data_t)n * eps);
}

static data_t pjb_ortho_metric(const data_t* q, int_t ldq, int_t n, data_t eps, data_t* eye,
                               int_t ldeye) {
  if (eye == NULL) return INFINITY;
#pragma omp parallel for collapse(2)
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < n; ++i) {
      eye[PJB_IDX(i, j, ldeye)] = (i == j) ? (data_t)1 : (data_t)0;
    }
  }
  data_t alpha = (data_t)-1;
  data_t beta = (data_t)1;
  PBJ_PERF_TIMER_START(t);
  gemm("T", "N", &n, &n, &n, &alpha, q, &ldq, q, &ldq, &beta, eye, &ldeye);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEMM);
  PBJ_PERF_TIMER_RESTART(t);
  data_t norm = pjb_matrix_one_norm(eye, ldeye, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_NORM);
  return norm / ((data_t)n * eps);
}

static data_t pjb_residual_metric(const data_t* a, int_t lda, const data_t* q, int_t ldq,
                                  const data_t* e, int_t n, data_t eps, data_t* tmp,
                                  int_t ldtmp, data_t* res, int_t ldres) {
  data_t norm_a = pjb_matrix_one_norm(a, lda, n);
  if (norm_a == (data_t)0) return (data_t)0;
  if (tmp == NULL || res == NULL) return INFINITY;
#pragma omp parallel for collapse(2)
  for (int_t j = 0; j < n; ++j) {
    for (int_t i = 0; i < n; ++i) {
      tmp[PJB_IDX(i, j, ldtmp)] = q[PJB_IDX(i, j, ldq)] * e[j];
      res[PJB_IDX(i, j, ldres)] = a[PJB_IDX(i, j, lda)];
    }
  }
  data_t alpha = (data_t)-1;
  data_t beta = (data_t)1;
  PBJ_PERF_TIMER_START(t);
  gemm("N", "T", &n, &n, &n, &alpha, tmp, &ldtmp, q, &ldq, &beta, res, &ldres);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_GEMM);
  PBJ_PERF_TIMER_RESTART(t);
  data_t norm_r = pjb_matrix_one_norm(res, ldres, n);
  PBJ_PERF_TIMER_STOP_ADD(t, PERF_NORM);
  return norm_r / (norm_a * (data_t)n * eps);
}

static int_t pjb_full_syevd_eigvals_desc(const data_t* a, int_t lda, int_t n, data_t* a_work,
                                         data_t* eig_desc, data_t* work, int_t lwork,
                                         int_t* iwork, int_t liwork) {
  int_t info = 0;
  char jobz = 'N', uplo = 'L';
  int_t li_need = 1;
  int_t l_need = pjb_local_syevd_query(n, &li_need);
  if (work == NULL || iwork == NULL || lwork < l_need || liwork < li_need) return -1003;
  pjb_copy_matrix(a, lda, a_work, n, n, n);
  syevd(&jobz, &uplo, &n, a_work, &n, eig_desc, work, &l_need, iwork, &li_need, &info);
  if (info == 0) {
    for (int_t i = 0; i < n / 2; ++i) {
      data_t tmp = eig_desc[i];
      eig_desc[i] = eig_desc[n - 1 - i];
      eig_desc[n - 1 - i] = tmp;
    }
  }
  return info;
}

#ifdef PBJ_DEBUG
static void pjb_rebuild_candidate_matrix(pjb_candidate_t cand, int_t n, const data_t* input_orig,
                                         pjb_workspace_t* ws) {
  if (cand == PJB_MAT) {
    pjb_copy_matrix(input_orig, n, ws->cand, n, n, n);
    return;
  }
  if (cand == PJB_QR_RRT || cand == PJB_QR_PIV_RRT) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasNoTrans);
    return;
  }
  if (cand == PJB_QR_RTR || cand == PJB_QR_PIV_RTR) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasTrans);
    return;
  }
  if (cand == PJB_QR_LQ_LLT) {
    pjb_apply_syrk(ws->cand, ws->orig, n, CblasNoTrans);
    return;
  }
  pjb_apply_syrk(ws->cand, ws->orig, n, CblasTrans);
}

static void pjb_print_compare_header(int_t n, int_t bs, data_t err, int_t max_iter,
                                     const data_t* a_orig, int_t lda) {
  data_t eps_machine = lamch("Epsilon") * lamch("Base");
  data_t mat_frob = pjb_matrix_fro(a_orig, lda, n);
  data_t mat_one = pjb_matrix_one_norm(a_orig, lda, n);
  myprintf("=== Jacobi 迭代次数对比 ===\n");
  myprintf("矩阵维度: %d x %d, bs=%d, err=%g, max_iter=%d\n", n, n, bs, err, max_iter);
  myprintf("eps_machine: %.3e\n", eps_machine);
  myprintf("A范数(原始mat): ||A||_F=%.6e, ||A||_1=%.6e\n", mat_frob, mat_one);
  myprintf("停止条件: ||off(A)||_F <= err * ||A||_F (err=%g)\n", err);
  myprintf("指标定义:\n");
  myprintf("  off_diag  = ||off(A_final)||_F\n");
  myprintf("  i_eigdiff = max_i ||e_i|-|eref_inner_i|| / (max(||e||_inf,||eref_inner||_inf) * N * eps_machine), eps_machine=%.3e\n",
           eps_machine);
  myprintf("  i_ortho   = ||I - Q_inner^T Q_inner||_1 / (N * eps_machine)\n");
  myprintf("  i_res = ||A_inner - Qdiag(e)Q^T||_1 / (||A_inner||_1 * N * eps_machine)\n");
  myprintf("  eigdiff       = 与原始矩阵特征值对比后的归一化误差\n");
  myprintf("  ortho         = 原始矩阵口径特征向量正交性\n");
  myprintf("  res       = ||A_orig - Vdiag(lam)V^T||_1 / (||A_orig||_1 * N * eps_machine)\n");
  myprintf("  GEMM_GF   = 8*S*N^3 / 1024^3  (S 为 sweep)\n");
  myprintf("  eigh_calls = num_iter + ceil(N/bs)\n");
  myprintf("  eigh_GF   = [num_iter*(20/3)*(2*bs)^3 + Σ_i (20/3)*b_i^3] / 1024^3\n");
  myprintf("              其中 b_i 为末尾块对角化时每个对角块大小\n");
  myprintf("  TOTAL_GF  = GEMM_GF + eigh_GF\n");
  myprintf("  coeff     = total_flops / N^3\n");
  myprintf("  reason: 0=converged(误差达标), 1=max_iter(达到最大迭代次数)\n");
  myprintf("------------------------------------------------------------------------------------------------------------------------------------------------------\n");
  myprintf("%-12s %9s %4s %6s %6s %6s %7s %7s %7s %8s %8s %8s %8s %8s %8s %8s %2s\n",
           "method", "A_F", "it", "swp", "g_gf", "eigN", "e_gf", "t_gf", "coef",
           "off", "i_ed", "i_or", "i_rs", "ed", "or", "rs", "r");
  myprintf("------------------------------------------------------------------------------------------------------------------------------------------------------\n");
}

static pjb_compare_stats_t pjb_prepare_compare_stats(pjb_candidate_t cand, int_t n, int_t bs,
                                                     int_t max_iter, data_t err,
                                                     int_t num_iter, data_t offdiag,
                                                     const data_t* inner_eigvals,
                                                     const data_t* inner_vecs,
                                                     const data_t* input_orig, pjb_workspace_t* ws) {
  pjb_compare_stats_t stats;
  memset(&stats, 0, sizeof(stats));
  (void)max_iter;
  data_t eps_machine = lamch("Epsilon") * lamch("Base");
  data_t eps = eps_machine;
  data_t* ref_inner = ws->tau;
  if (ref_inner == NULL || ws->dbg_shared_work == NULL || ws->dbg_iwork == NULL) return stats;

  pjb_rebuild_candidate_matrix(cand, n, input_orig, ws);

  if (pjb_full_syevd_eigvals_desc(ws->cand, n, n, ws->orig, ref_inner, ws->dbg_shared_work,
                                  ws->dbg_shared_lwork, ws->dbg_iwork, ws->dbg_liwork) != 0) {
    return stats;
  }

  stats.a_frob = pjb_matrix_fro(ws->cand, n, n);
  stats.inner_eigdiff = pjb_eigvals_diff_metric(inner_eigvals, ref_inner, n, eps);
  stats.inner_ortho = pjb_ortho_metric(inner_vecs, n, n, eps, ws->orig, n);
  stats.inner_resid =
      pjb_residual_metric(ws->cand, n, inner_vecs, n, inner_eigvals, n, eps, ws->orig, n,
                          ws->aux, n);
  stats.num_iter = num_iter;
  stats.offdiag = offdiag;
  stats.sweep = (data_t)num_iter /
                ((((data_t)n / (data_t)bs) * ((data_t)n / (data_t)bs)) / (data_t)2);
  stats.gemm_gf = ((data_t)8 * stats.sweep * (data_t)n * (data_t)n * (data_t)n) /
                  ((data_t)1024 * (data_t)1024 * (data_t)1024);
  int_t wn = (n + bs - 1) / bs;
  stats.eigh_calls = num_iter + wn;
  data_t flops_final_eigh = (data_t)0;
  for (int_t blk = 0; blk < wn; ++blk) {
    int_t si, ei;
    pjb_block_range(blk, bs, n, &si, &ei);
    data_t bsz = (data_t)(ei - si);
    flops_final_eigh += ((data_t)20 / (data_t)3) * bsz * bsz * bsz;
  }
  data_t m_iter = (data_t)((2 * bs < n) ? (2 * bs) : n);
  data_t flops_iter_eigh =
      (data_t)num_iter * ((data_t)20 / (data_t)3) * m_iter * m_iter * m_iter;
  stats.eigh_gf = (flops_iter_eigh + flops_final_eigh) /
                  ((data_t)1024 * (data_t)1024 * (data_t)1024);
  stats.total_gf = stats.gemm_gf + stats.eigh_gf;
  stats.coeff = stats.total_gf * ((data_t)1024 * (data_t)1024 * (data_t)1024) /
                ((data_t)n * (data_t)n * (data_t)n);
  data_t threshold = err * pjb_matrix_fro(ws->cand, n, n);
  stats.reason = (offdiag <= threshold) ? 0 : 1;
  stats.valid = 1;
  return stats;
}

static void pjb_print_compare_row(pjb_candidate_t cand, int_t n, const data_t* outer_eigvals,
                                  const data_t* outer_vecs, const data_t* input_orig,
                                  pjb_workspace_t* ws,
                                  const pjb_compare_stats_t* stats) {
  data_t eps_machine = lamch("Epsilon") * lamch("Base");
  data_t eps = eps_machine;
  data_t* ref_orig = ws->tau;
  if (ref_orig == NULL || !stats->valid || ws->dbg_shared_work == NULL || ws->dbg_iwork == NULL)
    return;
  if (pjb_full_syevd_eigvals_desc(input_orig, n, n, ws->orig, ref_orig, ws->dbg_shared_work,
                                  ws->dbg_shared_lwork, ws->dbg_iwork, ws->dbg_liwork) != 0)
    return;
  data_t eigdiff = pjb_eigvals_diff_metric(outer_eigvals, ref_orig, n, eps);
  data_t ortho = pjb_ortho_metric(outer_vecs, n, n, eps, ws->orig, n);
  data_t res =
      pjb_residual_metric(input_orig, n, outer_vecs, n, outer_eigvals, n, eps, ws->orig, n,
                          ws->aux, n);
  myprintf("%-12s %9.1e %4d %6.3f %6.2f %6d %7.2f %7.2f %7.2f %8.1e %8.1e %8.1e %8.1e %8.1e %8.1e %8.1e %2d\n",
           pjb_candidate_name(cand), stats->a_frob, stats->num_iter, stats->sweep,
           stats->gemm_gf, stats->eigh_calls, stats->eigh_gf, stats->total_gf,
           stats->coeff, stats->offdiag, stats->inner_eigdiff, stats->inner_ortho,
           stats->inner_resid, eigdiff, ortho, res, stats->reason);
}

static void pjb_run_diagnostics_once(pjb_candidate_t cand, int_t n, int_t bs, int_t max_iter,
                                     data_t err, const data_t* input_orig, int_t lda,
                                     const data_t* inner_w, const data_t* inner_v,
                                     const data_t* outer_w, const data_t* outer_v,
                                     int_t num_iter, data_t offdiag, pjb_workspace_t* ws) {
  if (rk != 0 || g_pjb_compare_printed != 0 || input_orig == NULL || inner_w == NULL ||
      inner_v == NULL) {
    return;
  }
  pjb_compare_stats_t compare_stats =
      pjb_prepare_compare_stats(cand, n, bs, max_iter, err, num_iter, offdiag, inner_w,
                                inner_v, input_orig, ws);
  if (!compare_stats.valid) return;

  pjb_print_compare_header(n, bs, err, max_iter, input_orig, lda);
  pjb_print_compare_row(cand, n, outer_w, outer_v, input_orig, ws, &compare_stats);

  g_pjb_compare_printed = 1;
}

static data_t* pjb_debug_capture_input(const data_t* a, int_t lda, int_t n, pjb_workspace_t* ws) {
  if (rk != 0 || g_pjb_compare_printed != 0) return NULL;
  data_t* input_orig = ws->dbg_input_orig;
  if (input_orig == NULL) return NULL;
  pjb_copy_matrix(a, lda, input_orig, n, n, n);
  return input_orig;
}

static void pjb_debug_maybe_run_once(pjb_candidate_t cand, int_t n, int_t bs, int_t max_iter,
                                     data_t err, const data_t* input_orig, int_t lda,
                                     data_t* outer_w, const data_t* inner_v_src,
                                     data_t* outer_v, int_t ldv,
                                     int_t num_iter, data_t offdiag, pjb_workspace_t* ws) {
  if (input_orig == NULL || rk != 0 || g_pjb_compare_printed != 0) return;
  data_t* inner_w = ws->dbg_vec;
  data_t* inner_v = ws->dbg_inner_v;
  if (inner_w == NULL || inner_v == NULL) return;
  memcpy(inner_w, outer_w, sizeof(data_t) * (size_t)n);
  pjb_copy_matrix(inner_v_src, ldv, inner_v, n, n, n);
  pjb_run_diagnostics_once(cand, n, bs, max_iter, err, input_orig, lda, inner_w, inner_v,
                           outer_w, outer_v, num_iter, offdiag, ws);
}
#endif

static int_t pjb_restore_candidate(pjb_candidate_t cand, int_t n, int_t bs, const data_t* vin,
                                   data_t* vout, pjb_workspace_t* ws, const int_t* jpvt) {
  if (cand == PJB_QR_RRT || cand == PJB_QR_LQ_LLT || cand == PJB_QR_PIV_RRT) {
    if (g_pjb_implicit_q) {
      data_t* restore_tau = (cand == PJB_QR_LQ_LLT) ? ws->restore_tau : ws->tau;
      int use_geqrt = (cand == PJB_QR_PIV_RRT) ? 0 : g_pjb_use_geqrt;
      if (vin != vout) pjb_copy_matrix(vin, n, vout, n, n, n);
      return pjb_apply_q_left(ws->aux, restore_tau, vout, n, bs, use_geqrt,
                              ws->shared_work, ws->shared_lwork);
    }
    pjb_apply_gemm(ws->aux, vin, vout, n, n, n);
    return 0;
  } else if (cand == PJB_QR_PIV_RTR) {
    PBJ_PERF_TIMER_START(t_restore);
    pjb_zero_matrix(ws->orig, n, n, n);
    for (int_t row = 0; row < n; ++row) {
      int_t target = jpvt[row] - 1;
      for (int_t col = 0; col < n; ++col) {
        ws->orig[PJB_IDX(target, col, n)] = vin[PJB_IDX(row, col, n)];
      }
    }
    pjb_copy_matrix(ws->orig, n, vout, n, n, n);
    PBJ_PERF_TIMER_STOP_ADD(t_restore, PERF_RESTORE);
    return 0;
  } else if (cand == PJB_QR_LQ_LTL) {
    if (g_pjb_implicit_q) {
      if (vin != vout) pjb_copy_matrix(vin, n, vout, n, n, n);
      return pjb_apply_q_left(ws->aux, ws->tau, vout, n, bs, g_pjb_use_geqrt,
                              ws->shared_work, ws->shared_lwork);
    }
    pjb_apply_gemm(ws->aux, vin, vout, n, n, n);
    return 0;
  } else if (cand == PJB_MAT) {
    return 0;
  } else if (cand == PJB_QR_RTR) {
    return 0;
  }
  return 0;
}

static int_t pjb_local_syevd_query(int_t m, int_t* liwork) {
  PBJ_PERF_TIMER_START(t_total);
  int_t info = 0;
  int_t lwork = -1;
  int_t li = -1;
  int_t lda = (m > 0) ? m : 1;
  data_t wkopt = 0;
  int_t iwkopt = 0;
  data_t a_dummy = (data_t)0;
  data_t w_dummy = (data_t)0;
  char jobz = 'V', uplo = 'L';
  syevd(&jobz, &uplo, &m, &a_dummy, &lda, &w_dummy, &wkopt, &lwork, &iwkopt, &li, &info);
  *liwork = (info == 0) ? iwkopt : 1;
  PBJ_PERF_TIMER_STOP_ADD(t_total, PERF_SYEVD_QUERY);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t pjb_block_jacobi_impl(int_t n, int_t bs, int_t max_iter, data_t err,
                                   data_t* a, int_t lda, data_t* v, int_t ldv,
                                   data_t* w, pjb_workspace_t* ws, int_t* info,
                                   int_t* local_iwork, int_t local_liwork,
                                   int_t* iter_out, data_t* offdiag_out) {
  int_t blkmax = (2 * bs < n) ? (2 * bs) : n;
  int_t syevd_liwork = 1;
  int_t syevd_lwork = pjb_local_syevd_query(blkmax, &syevd_liwork);
  data_t* local_work = ws->shared_work;
  if (local_work == NULL || local_iwork == NULL || ws->shared_lwork < syevd_lwork ||
      local_liwork < syevd_liwork) {
    *info = -1001;
    return -1001;
  }

  pjb_set_identity(v, ldv, n);
  data_t norm_a = pjb_matrix_fro(a, lda, n);
  data_t threshold = err * norm_a;
  int_t ii = 0, jj = 0;
  data_t norm_offdiag = pjb_scan_offdiag(a, lda, n, bs, &ii, &jj);
  PBJ_PERF_TIMER_START(t_stage);
  int_t iter = 0;

  while (iter < max_iter && norm_offdiag > threshold) {
    int_t si, ei, sj, ej;
    int_t bi, bj, m;
    pjb_block_range(ii, bs, n, &si, &ei);
    pjb_block_range(jj, bs, n, &sj, &ej);
    bi = ei - si;
    bj = ej - sj;
    m = bi + bj;

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bi; ++col) {
      for (int_t row = 0; row < bi; ++row) {
        ws->small[PJB_IDX(row, col, m)] = a[PJB_IDX(si + row, si + col, lda)];
      }
      for (int_t row = 0; row < bj; ++row) {
        ws->small[PJB_IDX(bi + row, col, m)] = a[PJB_IDX(sj + row, si + col, lda)];
      }
    }
    for (int_t col = 0; col < bj; ++col) {
      for (int_t row = 0; row < bi; ++row) {
        ws->small[PJB_IDX(row, bi + col, m)] = a[PJB_IDX(si + row, sj + col, lda)];
      }
      for (int_t row = 0; row < bj; ++row) {
        ws->small[PJB_IDX(bi + row, bi + col, m)] = a[PJB_IDX(sj + row, sj + col, lda)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_PACK);

    char jobz = 'V', uplo = 'L';
    int_t sinfo = 0;
    PBJ_PERF_TIMER_START(ts);
    syevd(&jobz, &uplo, &m, ws->small, &m, ws->evalbuf, local_work, &syevd_lwork,
          local_iwork, &syevd_liwork, &sinfo);
    PBJ_PERF_TIMER_STOP_ADD(ts, PERF_SYEVD);
    if (sinfo != 0) {
      *info = sinfo;
      if (iter_out) *iter_out = iter;
      if (offdiag_out) *offdiag_out = norm_offdiag;
      return sinfo;
    }

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < m; ++col) {
      for (int_t row = 0; row < n; ++row) {
        if (col < bi) {
          ws->colbuf[PJB_IDX(row, col, n)] = a[PJB_IDX(row, si + col, lda)];
        } else {
          ws->colbuf[PJB_IDX(row, col, n)] = a[PJB_IDX(row, sj + col - bi, lda)];
        }
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_PACK);
    pjb_apply_gemm(ws->colbuf, ws->small, ws->outbuf, n, m, m);
    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bi; ++col) {
      for (int_t row = 0; row < n; ++row) {
        a[PJB_IDX(row, si + col, lda)] = ws->outbuf[PJB_IDX(row, col, n)];
      }
    }
    for (int_t col = 0; col < bj; ++col) {
      for (int_t row = 0; row < n; ++row) {
        a[PJB_IDX(row, sj + col, lda)] = ws->outbuf[PJB_IDX(row, bi + col, n)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_UPDATE_A);

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < n; ++col) {
      for (int_t row = 0; row < bi; ++row) {
        a[PJB_IDX(si + row, col, lda)] = a[PJB_IDX(col, si + row, lda)];
      }
      for (int_t row = 0; row < bj; ++row) {
        a[PJB_IDX(sj + row, col, lda)] = a[PJB_IDX(col, sj + row, lda)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_SYMFILL);

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = sj; col < ej; ++col) {
      for (int_t row = si; row < ei; ++row) {
        a[PJB_IDX(row, col, lda)] = (data_t)0;
        a[PJB_IDX(col, row, lda)] = (data_t)0;
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_ZERO_OFFDIAG);
    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bi; ++col) {
      for (int_t row = 0; row < bi; ++row) {
        a[PJB_IDX(si + row, si + col, lda)] =
            (row == col) ? ws->evalbuf[row] : (data_t)0;
      }
    }
    for (int_t col = 0; col < bj; ++col) {
      for (int_t row = 0; row < bj; ++row) {
        a[PJB_IDX(sj + row, sj + col, lda)] =
            (row == col) ? ws->evalbuf[bi + row] : (data_t)0;
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_SET_DIAG);

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < m; ++col) {
      for (int_t row = 0; row < n; ++row) {
        if (col < bi) {
          ws->colbuf[PJB_IDX(row, col, n)] = v[PJB_IDX(row, si + col, ldv)];
        } else {
          ws->colbuf[PJB_IDX(row, col, n)] = v[PJB_IDX(row, sj + col - bi, ldv)];
        }
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_PACK);
    pjb_apply_gemm(ws->colbuf, ws->small, ws->outbuf, n, m, m);
    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bi; ++col) {
      for (int_t row = 0; row < n; ++row) {
        v[PJB_IDX(row, si + col, ldv)] = ws->outbuf[PJB_IDX(row, col, n)];
      }
    }
    for (int_t col = 0; col < bj; ++col) {
      for (int_t row = 0; row < n; ++row) {
        v[PJB_IDX(row, sj + col, ldv)] = ws->outbuf[PJB_IDX(row, bi + col, n)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_UPDATE_V);

    PBJ_PERF_TIMER_RESTART(t_stage);
    norm_offdiag = pjb_scan_offdiag(a, lda, n, bs, &ii, &jj);
    ++iter;
  }

  int_t wn = (n + bs - 1) / bs;
  for (int_t blk = 0; blk < wn; ++blk) {
    int_t si, ei, bsz;
    pjb_block_range(blk, bs, n, &si, &ei);
    bsz = ei - si;
    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bsz; ++col) {
      for (int_t row = 0; row < bsz; ++row) {
        ws->small[PJB_IDX(row, col, bsz)] = a[PJB_IDX(si + row, si + col, lda)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_PACK);

    char jobz = 'V', uplo = 'L';
    int_t sinfo = 0;
    PBJ_PERF_TIMER_START(ts);
    syevd(&jobz, &uplo, &bsz, ws->small, &bsz, ws->evalbuf, local_work, &syevd_lwork,
          local_iwork, &syevd_liwork, &sinfo);
    PBJ_PERF_TIMER_STOP_ADD(ts, PERF_SYEVD);
    if (sinfo != 0) {
      *info = sinfo;
      if (iter_out) *iter_out = iter;
      if (offdiag_out) *offdiag_out = norm_offdiag;
      return sinfo;
    }

    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bsz; ++col) {
      for (int_t row = 0; row < n; ++row) {
        ws->colbuf[PJB_IDX(row, col, n)] = v[PJB_IDX(row, si + col, ldv)];
      }
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_PACK);
    pjb_apply_gemm(ws->colbuf, ws->small, ws->outbuf, n, bsz, bsz);
    PBJ_PERF_TIMER_RESTART(t_stage);
    for (int_t col = 0; col < bsz; ++col) {
      for (int_t row = 0; row < n; ++row) {
        v[PJB_IDX(row, si + col, ldv)] = ws->outbuf[PJB_IDX(row, col, n)];
      }
      w[si + col] = ws->evalbuf[col];
    }
    PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_UPDATE_V);
  }

  PBJ_PERF_TIMER_RESTART(t_stage);
  for (int_t i = 0; i < n - 1; ++i) {
    int_t best = i;
    for (int_t j = i + 1; j < n; ++j) {
      if (w[j] > w[best]) best = j;
    }
    if (best != i) {
      data_t tmp = w[i];
      w[i] = w[best];
      w[best] = tmp;
      pjb_swap_columns(v, ldv, n, i, best);
    }
  }
  PBJ_PERF_TIMER_STOP_ADD(t_stage, PERF_SORT_SWAP);

  *info = (iter >= max_iter && norm_offdiag > threshold) ? iter : 0;
  if (iter_out) *iter_out = iter;
  if (offdiag_out) *offdiag_out = norm_offdiag;
  return *info;
}

static double pjb_run_impl(pjb_candidate_t cand, int_t n, int_t bs, int_t max_iter,
                           data_t err, const data_t* a, int_t lda, data_t* v, int_t ldv,
                           data_t* w, data_t* work, int_t lwork, int_t* iwork,
                           int_t liwork, int_t* info) {
  double core_elapsed = 0.0;
  int_t need = pbj_query_compute_lwork(n, bs);
  int_t need_i = pbj_query_compute_liwork(n, bs);
  int_t arg_info =
      pjb_check_args(n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork);
  if (arg_info != 0) {
    *info = arg_info;
    return core_elapsed;
  }
  if (lwork < 0 || liwork < 0) {
    work[0] = (data_t)need;
    if (iwork != NULL) iwork[0] = need_i;
    *info = 0;
    return core_elapsed;
  }
  if (lwork < need) {
    *info = -10;
    return core_elapsed;
  }
  if (iwork == NULL || liwork < need_i) {
    *info = -11;
    return core_elapsed;
  }
  if (n == 0) {
    *info = 0;
    return core_elapsed;
  }

  pjb_perf_set_seg(PERFSEG_PREBJ);
  double t = -wall_time();
  pjb_workspace_t ws;
  pjb_workspace_init(&ws, n, bs, work);
#ifdef PBJ_DEBUG
  (void)pjb_attach_diag_workspace(&ws, n);
#endif
  int_t* jpvt = iwork;
  int_t* local_iwork = iwork;
#ifdef PBJ_DEBUG
  data_t* debug_input_orig = pjb_debug_capture_input(a, lda, n, &ws);
#endif
  *info = pjb_prepare_candidate(cand, a, lda, n, bs, &ws, jpvt);
  t += wall_time();
  core_elapsed += t;
  if (*info != 0) {
    return core_elapsed;
  }

  int_t num_iter = 0;
  data_t offdiag = (data_t)0;
  data_t* inner_v = pjb_candidate_uses_explicit_restore_buffer(cand) ? ws.orig : v;
  int_t inner_ldv = pjb_candidate_uses_explicit_restore_buffer(cand) ? n : ldv;
  *info = 0;
  pjb_perf_set_seg(PERFSEG_BJ);
  t = -wall_time();
  pjb_block_jacobi_impl(n, bs, max_iter, err, ws.cand, n, inner_v, inner_ldv, w, &ws, info,
                        local_iwork, liwork, &num_iter, &offdiag);
  t += wall_time();
  core_elapsed += t;
  if (*info == 0 || *info > 0) {
    pjb_perf_set_seg(PERFSEG_POSTBJ);
    t = -wall_time();
    pjb_restore_values_if_needed(cand, w, n);
    *info = pjb_restore_candidate(cand, n, bs, inner_v, v, &ws, jpvt);
    t += wall_time();
    core_elapsed += t;
    if (*info != 0) {
      return core_elapsed;
    }
#ifdef PBJ_DEBUG
    pjb_perf_set_enabled(0);
    pjb_debug_maybe_run_once(cand, n, bs, max_iter, err, debug_input_orig, lda, w, inner_v, v,
                             inner_ldv,
                             num_iter, offdiag, &ws);
    pjb_perf_set_enabled(1);
#endif
  }
  return core_elapsed;
}

void pbj_mat(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a, int_t lda,
             data_t* v, int_t ldv, data_t* w, data_t* work, int_t lwork,
             int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_MAT, n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork, iwork,
               liwork, info);
}

void pbj_qr_rrt(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a, int_t lda,
                data_t* v, int_t ldv, data_t* w, data_t* work, int_t lwork,
                int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_RRT, n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork,
               iwork, liwork, info);
}

void pbj_qr_rtr(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a, int_t lda,
                data_t* v, int_t ldv, data_t* w, data_t* work, int_t lwork,
                int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_RTR, n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork,
               iwork, liwork, info);
}

void pbj_qr_piv_rrt(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a,
                    int_t lda, data_t* v, int_t ldv, data_t* w, data_t* work,
                    int_t lwork, int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_PIV_RRT, n, bs, max_iter, err, a, lda, v, ldv, w, work,
               lwork, iwork, liwork, info);
}

void pbj_qr_piv_rtr(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a,
                    int_t lda, data_t* v, int_t ldv, data_t* w, data_t* work,
                    int_t lwork, int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_PIV_RTR, n, bs, max_iter, err, a, lda, v, ldv, w, work,
               lwork, iwork, liwork, info);
}

void pbj_qr_lq_llt(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a, int_t lda,
                   data_t* v, int_t ldv, data_t* w, data_t* work, int_t lwork,
                   int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_LQ_LLT, n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork,
               iwork, liwork, info);
}

void pbj_qr_lq_ltl(int_t n, int_t bs, int_t max_iter, data_t err, data_t* a, int_t lda,
                   data_t* v, int_t ldv, data_t* w, data_t* work, int_t lwork,
                   int_t* iwork, int_t liwork, int_t* info) {
  pjb_run_impl(PJB_QR_LQ_LTL, n, bs, max_iter, err, a, lda, v, ldv, w, work, lwork,
               iwork, liwork, info);
}

void pbj_syevd(const char* jobz, const char* uplo, const int_t* n, data_t* a,
           const int_t* lda, data_t* w, data_t* work, const int_t* lwork,
           int_t* iwork, const int_t* liwork, int_t* info) {
  (void)uplo;
  pjb_perf_reset();
  pjb_candidate_t cand = pjb_candidate_from_env();
  int_t bs = pjb_env_int("PBJ_BS", 256);
  int_t max_iter = pjb_env_int("PBJ_MAX_ITER", 1000);
  data_t err = pjb_env_real("PBJ_ERR", pjb_default_err());
  g_pjb_implicit_q = pjb_env_bool("PBJ_IMPLICIT_Q", 0);
  g_pjb_use_geqrt = pjb_env_bool("PBJ_QRT", 0);
  if (jobz == NULL || (jobz[0] != 'V' && jobz[0] != 'v')) {
    *info = -1;
    if (lwork != NULL && liwork != NULL && (*lwork < 0 || *liwork < 0) && work != NULL) {
      work[0] = (data_t)pbj_query_compute_lwork(*n, bs);
      if (iwork != NULL) iwork[0] = pbj_query_compute_liwork(*n, bs);
      *info = 0;
    }
    return 0.0;
  }

  if (lwork == NULL || *lwork >= 0) {
    pjb_print_meta(cand, *n, bs, max_iter, err, 0);
  }
  /* PERF_TOTAL must cover every instrumented stage to keep the breakdown exclusive. */
  double total = -wall_time();
  (void)pjb_run_impl(cand, *n, bs, max_iter, err, a, *lda, a, *lda, w, work, *lwork, iwork,
                     (liwork != NULL) ? *liwork : 0, info);
  total += wall_time();
  g_perf_total = total;
  if (lwork == NULL || *lwork >= 0) {
    pjb_perf_print(cand, *n, bs, max_iter, err, *info);
  }
}
