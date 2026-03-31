#ifndef LETKF_EVD_BENCH_H
#define LETKF_EVD_BENCH_H

#ifdef __cplusplus
extern "C" {
#endif

void letkf_evd_bench_rs_matrix_d(int n, int lda, double *a);
void letkf_evd_bench_rs_matrix_s(int n, int lda, float *a);

int letkf_evd_bench_check_eigenvectors_d(int n, const double *q, int ldq, double *ortho_metric);
int letkf_evd_bench_check_eigenvectors_s(int n, const float *q, int ldq, float *ortho_metric);

int letkf_evd_bench_check_eigendecomp_d(int n, const double *a_ref, int lda, const double *q,
                                        int ldq, const double *eval, double *decomp_metric);
int letkf_evd_bench_check_eigendecomp_s(int n, const float *a_ref, int lda, const float *q,
                                        int ldq, const float *eval, float *decomp_metric);

#ifdef __cplusplus
}
#endif

#endif
