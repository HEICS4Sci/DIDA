#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef int int_t;
#ifdef USE_DOUBLE
typedef double data_t;
#define pstrf dpstrf_
#define geqrf dgeqrf_
#define orgqr dorgqr_
#define syevd dsyevd_
#define syrk dsyrk_
#define gemm dgemm_
#define scal dscal_
#define laset dlaset_
#define lacpy dlacpy_
#else
typedef float data_t;
#define pstrf spstrf_
#define geqrf sgeqrf_
#define orgqr sorgqr_
#define syevd ssyevd_
#define syrk ssyrk_
#define gemm sgemm_
#define scal sscal_
#define laset slaset_
#define lacpy slacpy_
#endif

#ifdef __cplusplus
extern "C" {
#endif
extern void pstrf(const char* uplo, const int_t* n, data_t* a, const int_t* lda, int_t* piv,
                  int_t* rank, const data_t* tol, data_t* work, int_t* info);
extern void geqrf(const int_t* m, const int_t* n, data_t* a, const int_t* lda, data_t* tau,
                  data_t* work, const int_t* lwork, int_t* info);
extern void orgqr(const int_t* m, const int_t* n, const int_t* k, data_t* a, const int_t* lda,
                  const data_t* tau, data_t* work, const int_t* lwork, int_t* info);
extern void syevd(const char* jobz, const char* uplo, const int_t* n, data_t* a, const int_t* lda,
                  data_t* w, data_t* work, const int_t* lwork, int_t* iwork,
                  const int_t* liwork, int_t* info);
extern void syrk(const char* uplo, const char* trans, const int_t* n, const int_t* k,
                 const data_t* alpha, const data_t* a, const int_t* lda, const data_t* beta,
                 data_t* c, const int_t* ldc);
extern void gemm(const char* transa, const char* transb, const int_t* m, const int_t* n,
                 const int_t* k, const data_t* alpha, const data_t* a, const int_t* lda,
                 const data_t* b, const int_t* ldb, const data_t* beta, data_t* c,
                 const int_t* ldc);
extern void scal(const int_t* n, const data_t* alpha, data_t* x, const int_t* incx);
extern void laset(const char* uplo, const int_t* m, const int_t* n, const data_t* alpha,
                  const data_t* beta, data_t* a, const int_t* lda);
extern void lacpy(const char* uplo, const int_t* m, const int_t* n, const data_t* a,
                  const int_t* lda, data_t* b, const int_t* ldb);
#ifdef __cplusplus
}
#endif

static int_t chevd_max_i(int_t a, int_t b) { return (a > b) ? a : b; }

static int_t chevd_query_syevd_lwork(int_t n, int_t* liwork) {
  int_t info = 0;
  int_t lwork = -1;
  int_t li = -1;
  int_t lda = (n > 0) ? n : 1;
  data_t wkopt = 0;
  int_t iwkopt = 0;
  data_t a_dummy = (data_t)0;
  data_t w_dummy = (data_t)0;
  char jobz = 'V';
  char uplo = 'L';
  syevd(&jobz, &uplo, &n, &a_dummy, &lda, &w_dummy, &wkopt, &lwork, &iwkopt, &li, &info);
  *liwork = (info == 0) ? iwkopt : 1;
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t chevd_query_geqrf_lwork(int_t m, int_t n) {
  int_t info = 0;
  int_t lwork = -1;
  int_t lda = (m > 0) ? m : 1;
  data_t wkopt = 0;
  data_t a_dummy = (data_t)0;
  data_t tau_dummy = (data_t)0;
  geqrf(&m, &n, &a_dummy, &lda, &tau_dummy, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t chevd_query_orgqr_lwork(int_t n, int_t k) {
  int_t info = 0;
  int_t lwork = -1;
  int_t lda = (n > 0) ? n : 1;
  data_t wkopt = 0;
  data_t a_dummy = (data_t)0;
  data_t tau_dummy = (data_t)0;
  orgqr(&n, &n, &k, &a_dummy, &lda, &tau_dummy, &wkopt, &lwork, &info);
  return (info == 0) ? (int_t)wkopt : 1;
}

static int_t chevd_query_lwork(int_t n) {
  int_t syevd_liwork = 1;
  int_t syevd_ws = chevd_query_syevd_lwork(n, &syevd_liwork);
  int_t geqrf_ws = chevd_query_geqrf_lwork(n, n);
  int_t orgqr_ws = chevd_query_orgqr_lwork(n, n);
  int_t shared_ws = chevd_max_i(2 * ((n > 0) ? n : 1), syevd_ws);
  shared_ws = chevd_max_i(shared_ws, geqrf_ws);
  shared_ws = chevd_max_i(shared_ws, orgqr_ws);
  return n * n + n + shared_ws;
}

static int_t chevd_query_liwork(int_t n) {
  int_t syevd_liwork = 1;
  (void)chevd_query_syevd_lwork(n, &syevd_liwork);
  return n + syevd_liwork;
}

static data_t chevd_env_tol(void) {
  const char* env = getenv("CHEVD_TOL");
  if (env == NULL || env[0] == '\0') return (data_t)-1;
  return (data_t)atof(env);
}

static void chevd_zero_strict_upper(data_t* a, int_t lda, int_t rank) {
  for (int_t col = 0; col < rank; ++col) {
    for (int_t row = 0; row < col; ++row) {
      a[col * lda + row] = (data_t)0;
    }
  }
}

static void chevd_repack_q_to_ldn(data_t* gram, int_t n, int_t rank) {
  if (rank == n) return;
  for (int_t col = rank - 1; col >= 0; --col) {
    memmove(gram + col * n, gram + col * rank, (size_t)rank * sizeof(data_t));
  }
}

static void chevd_build_identity(int_t n, data_t* a, int_t lda) {
  data_t zero = (data_t)0;
  data_t one = (data_t)1;
  laset("A", &n, &n, &zero, &one, a, &lda);
}

static void chevd_zero_trailing_columns(int_t n, int_t rank, data_t* a, int_t lda) {
  for (int_t col = rank; col < n; ++col) {
    for (int_t row = 0; row < n; ++row) {
      a[col * lda + row] = (data_t)0;
    }
  }
}

static void chevd_permute_into_a(int_t n, int_t rank, const int_t* piv, const data_t* src, data_t* a,
                                 int_t lda) {
  for (int_t col = 0; col < rank; ++col) {
    for (int_t row = 0; row < n; ++row) {
      int_t dst = piv[row] - 1;
      if (dst >= 0 && dst < n) {
        a[col * lda + dst] = src[col * n + row];
      }
    }
  }
}

static void chevd_rotate_zero_eigenspace_front(int_t n, int_t rank, data_t* a, int_t lda, data_t* scratch) {
  int_t nz0 = n - rank;
  if (rank <= 0 || nz0 <= 0) return;
  lacpy("A", &n, &n, a, &lda, scratch, &n);
  for (int_t col = 0; col < nz0; ++col) {
    for (int_t row = 0; row < n; ++row) {
      a[col * lda + row] = scratch[(rank + col) * n + row];
    }
  }
  for (int_t col = 0; col < rank; ++col) {
    for (int_t row = 0; row < n; ++row) {
      a[(nz0 + col) * lda + row] = scratch[col * n + row];
    }
  }
}

void chevd(const char* jobz, const char* uplo, const int_t* n, data_t* a, const int_t* lda, data_t* w,
           data_t* work, const int_t* lwork, int_t* iwork, const int_t* liwork, int_t* info) {
  (void)uplo;
  int_t nn = (n != NULL) ? *n : 0;
  int_t need_lwork = chevd_query_lwork(nn);
  int_t need_liwork = chevd_query_liwork(nn);
  int_t rank = 0;

  if (info == NULL) return;
  *info = 0;

  if (jobz == NULL || (jobz[0] != 'V' && jobz[0] != 'v')) {
    *info = -1;
    if (work != NULL && iwork != NULL && lwork != NULL && liwork != NULL &&
        (*lwork < 0 || *liwork < 0)) {
      work[0] = (data_t)need_lwork;
      iwork[0] = need_liwork;
      *info = 0;
    }
    return;
  }

  if (lwork != NULL && liwork != NULL && (*lwork < 0 || *liwork < 0) && work != NULL &&
      iwork != NULL) {
    work[0] = (data_t)need_lwork;
    iwork[0] = need_liwork;
    *info = 0;
    return;
  }

  if (a == NULL || lda == NULL || w == NULL || work == NULL || lwork == NULL || iwork == NULL ||
      liwork == NULL) {
    *info = -4;
    return;
  }
  if (*lwork < need_lwork) {
    *info = -8;
    return;
  }
  if (*liwork < need_liwork) {
    *info = -10;
    return;
  }
  if (nn == 0) {
    return;
  }

  data_t* gram = work;
  data_t* tau = gram + (size_t)nn * (size_t)nn;
  data_t* shared = tau + nn;
  int_t shared_lwork = *lwork - (nn * nn + nn);
  int_t* piv = iwork;
  int_t* syevd_iwork = iwork + nn;

  data_t tol = chevd_env_tol();
  int_t fact_info = 0;
  char lower = 'L';
  pstrf(&lower, &nn, a, lda, piv, &rank, &tol, shared, &fact_info);
  if (fact_info < 0) {
    *info = fact_info;
    return;
  }
  if (rank < 0) rank = 0;
  if (rank > nn) rank = nn;

  for (int_t i = 0; i < nn; ++i) w[i] = (data_t)0;

  if (rank == 0) {
    chevd_build_identity(nn, a, *lda);
    *info = 0;
    return;
  }

  chevd_zero_strict_upper(a, *lda, rank);

  data_t one = (data_t)1;
  data_t zero = (data_t)0;
  syrk("L", "T", &rank, &nn, &one, a, lda, &zero, gram, &rank);

  int_t eval_offset = nn - rank;
  int_t syevd_info = 0;
  int_t syevd_liwork = need_liwork - nn;
  char jobz_v = 'V';
  syevd(&jobz_v, &lower, &rank, gram, &rank, w + eval_offset, shared, &shared_lwork, syevd_iwork,
        &syevd_liwork, &syevd_info);
  if (syevd_info != 0) {
    *info = syevd_info;
    return;
  }

  chevd_repack_q_to_ldn(gram, nn, rank);

  int_t one_col = 1;
  int_t inc1 = 1;
  for (int_t col = 0; col < rank; ++col) {
    memcpy(shared, gram + col * nn, (size_t)rank * sizeof(data_t));
    gemm("N", "N", &nn, &one_col, &rank, &one, a, lda, shared, &rank, &zero, gram + col * nn, &nn);
    if (w[eval_offset + col] > (data_t)0) {
      data_t alpha = (data_t)(1.0 / sqrt((double)w[eval_offset + col]));
      scal(&nn, &alpha, gram + col * nn, &inc1);
    } else {
      data_t alpha = (data_t)0;
      scal(&nn, &alpha, gram + col * nn, &inc1);
    }
  }

  chevd_zero_trailing_columns(nn, rank, a, *lda);
  chevd_permute_into_a(nn, rank, piv, gram, a, *lda);

  if (rank < nn) {
    int_t qr_info = 0;
    geqrf(&nn, &rank, a, lda, tau, shared, &shared_lwork, &qr_info);
    if (qr_info != 0) {
      *info = qr_info;
      return;
    }
    chevd_zero_trailing_columns(nn, rank, a, *lda);
    orgqr(&nn, &nn, &rank, a, lda, tau, shared, &shared_lwork, &qr_info);
    if (qr_info != 0) {
      *info = qr_info;
      return;
    }
    chevd_rotate_zero_eigenspace_front(nn, rank, a, *lda, gram);
  }

  *info = 0;
  return;
}
