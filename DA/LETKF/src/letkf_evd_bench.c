#include "letkf_evd_bench.h"

#include <math.h>
#include <stddef.h>
#include <stdlib.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#if !defined(F77_FUNC)
#define F77_FUNC(name) name##_
#endif

extern void F77_FUNC(dgemm)(const char *transa, const char *transb, const int *m,
                            const int *n, const int *k, const double *alpha,
                            const double *a, const int *lda, const double *b,
                            const int *ldb, const double *beta, double *c,
                            const int *ldc);
extern void F77_FUNC(dlacpy)(const char *uplo, const int *m, const int *n, const double *a,
                             const int *lda, double *b, const int *ldb);
extern void F77_FUNC(dlaset)(const char *uplo, const int *m, const int *n,
                             const double *alpha, const double *beta, double *a,
                             const int *lda);
extern double F77_FUNC(dlange)(const char *norm, const int *m, const int *n,
                               const double *a, const int *lda, double *work);
extern double F77_FUNC(dlamch)(const char *cmach);
extern void F77_FUNC(dscal)(const int *n, const double *da, double *dx, const int *incx);
extern void F77_FUNC(sgemm)(const char *transa, const char *transb, const int *m,
                            const int *n, const int *k, const float *alpha,
                            const float *a, const int *lda, const float *b,
                            const int *ldb, const float *beta, float *c,
                            const int *ldc);
extern void F77_FUNC(slacpy)(const char *uplo, const int *m, const int *n, const float *a,
                             const int *lda, float *b, const int *ldb);
extern void F77_FUNC(slaset)(const char *uplo, const int *m, const int *n,
                             const float *alpha, const float *beta, float *a,
                             const int *lda);
extern float F77_FUNC(slange)(const char *norm, const int *m, const int *n,
                              const float *a, const int *lda, float *work);
extern float F77_FUNC(slamch)(const char *cmach);
extern void F77_FUNC(sscal)(const int *n, const float *da, float *dx, const int *incx);

#ifndef _OPENMP
static int omp_get_thread_num(void) { return 0; }
#endif

void letkf_evd_bench_rs_matrix_d(int n, int lda, double *a) {
#pragma omp parallel
  {
    unsigned int seed = (unsigned int)(8888u ^ (unsigned int)omp_get_thread_num());
#pragma omp for
    for (long long j = 0; j < (long long)n; ++j) {
      for (long long i = 0; i <= j; ++i) {
        a[j * (long long)lda + i] = (double)rand_r(&seed) / (double)RAND_MAX;
      }
    }
#pragma omp for
    for (long long j = 0; j < (long long)n; ++j) {
      for (long long i = j + 1; i < (long long)n; ++i) {
        a[j * (long long)lda + i] = a[i * (long long)lda + j];
      }
    }
  }
}

void letkf_evd_bench_rs_matrix_s(int n, int lda, float *a) {
#pragma omp parallel
  {
    unsigned int seed = (unsigned int)(8888u ^ (unsigned int)omp_get_thread_num());
#pragma omp for
    for (long long j = 0; j < (long long)n; ++j) {
      for (long long i = 0; i <= j; ++i) {
        a[j * (long long)lda + i] = (float)rand_r(&seed) / (float)RAND_MAX;
      }
    }
#pragma omp for
    for (long long j = 0; j < (long long)n; ++j) {
      for (long long i = j + 1; i < (long long)n; ++i) {
        a[j * (long long)lda + i] = a[i * (long long)lda + j];
      }
    }
  }
}

int letkf_evd_bench_check_eigenvectors_d(int n, const double *q, int ldq, double *ortho_metric) {
  double *eye = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
  double *work = (double *)malloc((size_t)n * sizeof(double));
  if (!eye || !work) {
    free(eye);
    free(work);
    return -1;
  }
  {
    const double zero = 0.0, one = 1.0, mone = -1.0;
    const double eps = F77_FUNC(dlamch)("e");
    F77_FUNC(dlaset)("A", &n, &n, &zero, &one, eye, &n);
    F77_FUNC(dgemm)("T", "N", &n, &n, &n, &mone, q, &ldq, q, &ldq, &one, eye, &n);
    *ortho_metric = F77_FUNC(dlange)("I", &n, &n, eye, &n, work) / ((double)n * eps);
  }
  free(work);
  free(eye);
  return (isnan(*ortho_metric) || isinf(*ortho_metric) || (*ortho_metric > 60.0)) ? 1 : 0;
}

int letkf_evd_bench_check_eigendecomp_d(int n, const double *a_ref, int lda, const double *q,
                                        int ldq, const double *eval, double *decomp_metric) {
  double *tmp = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
  double *res = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
  double *work = (double *)malloc((size_t)n * sizeof(double));
  if (!tmp || !res || !work) {
    free(tmp);
    free(res);
    free(work);
    return -1;
  }
  F77_FUNC(dlacpy)("A", &n, &n, q, &ldq, tmp, &n);
  for (int i = 0; i < n; ++i) {
    const int inc = 1;
    F77_FUNC(dscal)(&n, &eval[i], &tmp[i * n], &inc);
  }
  F77_FUNC(dlacpy)("A", &n, &n, a_ref, &lda, res, &n);
  {
    const double one = 1.0, mone = -1.0;
    F77_FUNC(dgemm)("N", "T", &n, &n, &n, &mone, tmp, &n, q, &n, &one, res, &n);
  }
  {
    const double eps = F77_FUNC(dlamch)("e");
    const double norm_r = F77_FUNC(dlange)("I", &n, &n, res, &n, work);
    const double norm_a = F77_FUNC(dlange)("I", &n, &n, a_ref, &lda, work);
    *decomp_metric = norm_r / (norm_a * (double)n * eps);
  }
  free(work);
  free(res);
  free(tmp);
  return (isnan(*decomp_metric) || isinf(*decomp_metric) || (*decomp_metric > 60.0)) ? 1 : 0;
}

int letkf_evd_bench_check_eigenvectors_s(int n, const float *q, int ldq, float *ortho_metric) {
  float *eye = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
  float *work = (float *)malloc((size_t)n * sizeof(float));
  if (!eye || !work) {
    free(eye);
    free(work);
    return -1;
  }
  {
    const float zero = 0.0f, one = 1.0f, mone = -1.0f;
    const float eps = F77_FUNC(slamch)("e");
    F77_FUNC(slaset)("A", &n, &n, &zero, &one, eye, &n);
    F77_FUNC(sgemm)("T", "N", &n, &n, &n, &mone, q, &ldq, q, &ldq, &one, eye, &n);
    *ortho_metric = F77_FUNC(slange)("I", &n, &n, eye, &n, work) / ((float)n * eps);
  }
  free(work);
  free(eye);
  return (isnan(*ortho_metric) || isinf(*ortho_metric) || (*ortho_metric > 60.0f)) ? 1 : 0;
}

int letkf_evd_bench_check_eigendecomp_s(int n, const float *a_ref, int lda, const float *q,
                                        int ldq, const float *eval, float *decomp_metric) {
  float *tmp = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
  float *res = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
  float *work = (float *)malloc((size_t)n * sizeof(float));
  if (!tmp || !res || !work) {
    free(tmp);
    free(res);
    free(work);
    return -1;
  }
  F77_FUNC(slacpy)("A", &n, &n, q, &ldq, tmp, &n);
  for (int i = 0; i < n; ++i) {
    const int inc = 1;
    F77_FUNC(sscal)(&n, &eval[i], &tmp[i * n], &inc);
  }
  F77_FUNC(slacpy)("A", &n, &n, a_ref, &lda, res, &n);
  {
    const float one = 1.0f, mone = -1.0f;
    F77_FUNC(sgemm)("N", "T", &n, &n, &n, &mone, tmp, &n, q, &n, &one, res, &n);
  }
  {
    const float eps = F77_FUNC(slamch)("e");
    const float norm_r = F77_FUNC(slange)("I", &n, &n, res, &n, work);
    const float norm_a = F77_FUNC(slange)("I", &n, &n, a_ref, &lda, work);
    *decomp_metric = norm_r / (norm_a * (float)n * eps);
  }
  free(work);
  free(res);
  free(tmp);
  return (isnan(*decomp_metric) || isinf(*decomp_metric) || (*decomp_metric > 60.0f)) ? 1 : 0;
}
