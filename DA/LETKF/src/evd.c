#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "config.h"
#include "bench_hbm_mem.h"
#include <inttypes.h>
#include <stdint.h>
#include <mpi.h>

/* rk/sz used by heap_malloc/hbm_malloc debug prints before main continues */
int w, b, ib, wb;
int rk, sz;

static void *heap_malloc(size_t size, const char *where) {
  fprintf(stderr, "[heap_malloc %s] size=%zu rk=%d tid=%d\n", where, (size_t)size, rk,
          omp_get_thread_num());
  fflush(stderr);
  return malloc(size);
}

/** BLAS_HBM_SIZE_GB 池已激活则从池分配，否则 malloc(DDR) */
static void *hbm_malloc(size_t size) {
  if (bench_hbm_pool_active()) {
    void *p = bench_hbm_pool_alloc(size, 64u);
    if (!p) {
      fprintf(stderr, "[hbm_malloc] pool alloc failed size=%zu rk=%d\n", (size_t)size, rk);
      exit(1);
    }
    return p;
  }
  return malloc(size);
}

static void hbm_free(void *ptr, size_t size) {
  (void)size;
  if (bench_hbm_pool_active()) return;
  free(ptr);
}

void die(const char* msg) {
  perror(msg);
  exit(EXIT_FAILURE);
}

double wall_time() {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return 1. * t.tv_sec + 1.e-9 * t.tv_nsec;
}

/**
 * generate symmetric semi-positive definite matrix
 */
void sspd_matrix(data_t* A, int_t n, int_t lda) {
  // sw_init_srand();
  // sw_init_random(A, m, n, lda, 0); // [0.5, -0.5]
  // srand((unsigned)time(0));
  // srand(88);
  unsigned iseed = 88;
  data_t* buf = (data_t*)heap_malloc(sizeof(data_t) * n * n, "sspd_matrix buf");
#pragma omp parallel for collapse(2)
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      buf[j * lda + i] = (data_t)rand_r(&iseed) / RAND_MAX;  // [ 0, 1 ]
#pragma omp parallel for
  for (int j = 0; j < n; ++j) {
    data_t sum = 0.0;
    for (int i = 0; i < n; ++i) {
      sum += buf[j * lda + i];
    }
    data_t avg = sum / n;
    for (int i = 0; i < n; ++i) {
      buf[j * lda + i] -= avg;
    }
  }
  data_t one = 1.0;
  data_t zero = 0.0;
  gemm("T", "N", &n, &n, &n, &one, buf, &n, buf, &n, &zero, A, &lda);

  // if (PRINT_A) {
  //   for (int i = 0; i < m; ++i) {
  //     for (int j = 0; j < n; ++j) {
  //       myprintf("%f ", A[j * lda + i]);
  //     }
  //     myprintf("\n");
  //   }
  // }
  // for (int j = 0; j < n; ++j)
  //   for (int i = 0; i < j; ++i) A[j * lda + i] = A[i * lda + j];
  // (diagonally dominant)
  // for (int d = 0; d < n; ++d) A[d * lda + d] += d * n;
  // for (int d = 0; d < n; ++d) A[d * lda + d] += n;
  free(buf);
}

/**
 * generate random symmetric matrix
 */
void rs_matrix(data_t* A, int_t n, int_t lda) {
  // sw_init_srand();
  // sw_init_random(A, m, n, lda, 0); // [0.5, -0.5]
#pragma omp parallel
  {
    unsigned int seed = (unsigned int)(8888 ^ omp_get_thread_num());
#pragma omp for
    for (long long int j = 0; j < n; ++j) {
      for (long long int i = 0; i <= j; ++i) {
        A[j * lda + i] =
            (data_t)rand_r(&seed) / RAND_MAX;  // 使用线程安全的 rand_r
      }
    }

#pragma omp for
    for (long long int j = 0; j < n; ++j) {
      for (long long int i = j + 1; i < n; ++i) {
        A[j * lda + i] = A[i * lda + j];
      }
    }
  }
  // (diagonally dominant)
  // for (int d = 0; d < n; ++d) A[d * lda + d] += n;
}

// reference: plasma 2.8.0
/*------------------------------------------------------------
 *  Check the eigenvalues
 */
#define max(a, b) ((a) > (b) ? (a) : (b))
static int check_eigenvalues(int_t n, data_t* e1, data_t* e2, data_t eps) {
  int info_solution, i;
  data_t resid;
  data_t maxtmp;
  data_t maxel = fabs(fabs(e1[0]) - fabs(e2[0]));
  data_t maxeig = max(fabs(e1[0]), fabs(e2[0]));
  for (i = 1; i < n; i++) {
    resid = fabs(fabs(e1[i]) - fabs(e2[i]));
    maxtmp = max(fabs(e1[i]), fabs(e2[i]));
    /* Update */
    maxeig = max(maxtmp, maxeig);
    maxel = max(resid, maxel);
  }
  maxel = maxel / (maxeig * n * eps);
  myprintf(" ======================================================\n");
  myprintf(
      " || E1 - E2 ||_oo / ( max(||E1||_oo,||E2||_oo) * N * eps) : %15.3E \n",
      maxel);
  myprintf(" ======================================================\n");

  if (isnan(maxel) || isinf(maxel) || (maxel > 100)) {
    myprintf("-- The eigenvalues are suspicious ! \n");
    info_solution = 1;
  } else {
    myprintf("-- The eigenvalues are CORRECT ! \n");
    info_solution = 0;
  }
  return info_solution;
}

/*-------------------------------------------------------------------
 * Check the orthogonality of Q'Q
 */
static int check_eigenvectors(int_t n, data_t* q, int_t ldq, data_t eps) {
  /* Build the idendity matrix */
  data_t* eye = (data_t*)heap_malloc(sizeof(data_t) * n * n, "check_eigenvectors eye");
  data_t zero = 0., one = 1., mone = -1.;
  laset("A", &n, &n, &zero, &one, eye, &n);
  /* Perform eye - Q'Q */
  // syrk("U", "T", &n, &n, &one, q, &ldq, &mone, eye, &n);
  double time;
  time = -wall_time();
  gemm("T", "N", &n, &n, &n, &mone, q, &ldq, q, &ldq, &one, eye, &n);
  time += wall_time();
  myprintf("gemm %lf s\n", time);
  /* Calculate norm */
  data_t* work = (data_t*)heap_malloc(sizeof(data_t) * n, "check_eigenvectors work");
  time = -wall_time();
  data_t norm = lange("I", &n, &n, eye, &n, work);
  time += wall_time();
  myprintf("lange %lf s\n", time);
  data_t result = norm / (n * eps);
  myprintf(" ======================================================\n");
  myprintf(" ||eye-Q'*Q||_oo / (N*eps)          : %15.3E \n", result);
  myprintf(" ======================================================\n");
  int info_ortho;
  if (isnan(result) || isinf(result) || (result > 60.0)) {
    myprintf("-- Orthogonality is suspicious ! \n");
    info_ortho = 1;
  } else {
    myprintf("-- Orthogonality is CORRECT ! \n");
    info_ortho = 0;
  }
  free(work);
  free(eye);
  return info_ortho;
}

/*------------------------------------------------------------
 *  Check the eigendecomposition
 */
static int check_eigendecomp(int_t n, data_t* a, int_t lda, data_t* q,
                             int_t ldq, data_t* e, data_t eps) {
  data_t* tmp = (data_t*)heap_malloc(sizeof(data_t) * n * n, "check_eigendecomp tmp");
  data_t* res = (data_t*)heap_malloc(sizeof(data_t) * n * n, "check_eigendecomp res");
  data_t* work = (data_t*)heap_malloc(sizeof(data_t) * n, "check_eigendecomp work");
  /* tmp = Q*E */
  double time;
  time = -wall_time();
  lacpy("A", &n, &n, q, &ldq, tmp, &n);
  time += wall_time();
  myprintf("lacpy %lf s\n", time);
  int i;
  int_t inc = 1;
  time = -wall_time();
  for (i = 0; i < n; i++) {
    scal(&n, &e[i], &(tmp[i * n]), &inc);
  }
  time += wall_time();
  myprintf("scal %lf s\n", time);
  /* res = A */
  lacpy("A", &n, &n, a, &lda, res, &n);
  /* res -= Q*E*Q' */
  data_t zone = 1.0;
  data_t mzone = -1.0;
  time = -wall_time();
  gemm("N", "T", &n, &n, &n, &mzone, tmp, &n, q, &n, &zone, res, &n);
  time += wall_time();
  myprintf("gemm %lf s\n", time);
  /* Compute the norms */
  time = -wall_time();
  data_t norm_r = lange("I", &n, &n, res, &n, work);
  data_t norm_a = lange("I", &n, &n, a, &lda, work);
  time += wall_time();
  myprintf("lange %lf s\n", time);
  data_t result = norm_r / (norm_a * n * eps);
  myprintf(" ======================================================\n");
  myprintf(" ||A||_oo : %15.3E \n", norm_a);
  myprintf(" ||A-Q*E*Q'||_oo/(||A||_oo*N*eps) : %15.3E \n", result);
  myprintf(" ======================================================\n");

  int info_decomp;
  if (isnan(result) || isinf(result) || (result > 60.0)) {
    myprintf("-- Decomposition is suspicious ! \n");
    info_decomp = 1;
  } else {
    myprintf("-- Decomposition is CORRECT ! \n");
    info_decomp = 0;
  }

  free(tmp);
  free(res);
  free(work);

  return info_decomp;
}

extern double evd(const char* jobz, const char* uplo, const int_t* n, data_t* a,
                  const int_t* lda, data_t* e, data_t* work, const int_t* lwork,
                  int_t* iwork, const int_t* liwork, int_t* info);
extern double evd_2stage(const char* jobz, const char* uplo, const int_t* n,
                         data_t* a, const int_t* lda, data_t* e, data_t* work,
                         const int_t* lwork, int_t* iwork, const int_t* liwork,
                         int_t* info);
#ifdef TEST_2STAGE
#define test_evd evd_2stage
#else
#define test_evd evd
#endif

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rk);
  MPI_Comm_size(MPI_COMM_WORLD, &sz);

  if (argc != 7) {
    myprintf("argc=%d\n", argc);
    for (int i = 0; i < argc; ++i) {
      myprintf("argv[%d] = %s\n", i, argv[i]);
    }
    die("input error, argc != 7!");
  }

  int_t n = atoi(argv[1]);
  w = atoi(argv[2]);
  b = atoi(argv[3]);
  ib = atoi(argv[4]);
  wb = atoi(argv[5]);
  int repeat = atoi(argv[6]);
  myprintf("\ninput n=%d, w=%d, b=%d, ib=%d, wb=%d\n", n, w, b, ib, wb);
  {
    myprintf("start bench_hbm_pool_init_from_env\n");
    int prc = bench_hbm_pool_init_from_env();
    if (prc == -1) {
      myprintf("bench_hbm_pool_init_from_env failed (BLAS_HBM_SIZE_GB)\n");
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (prc == 0 && bench_hbm_pool_active()) {
      size_t cap = 0;
      bench_hbm_pool_get_stats(NULL, &cap, NULL, NULL);
      myprintf("HBM pool: init OK (BLAS_HBM_SIZE_GB), capacity=%zu bytes (%.3f GiB)\n", cap,
               (double)cap / (1024.0 * 1024.0 * 1024.0));
    } else {
      myprintf("BLAS_HBM_SIZE_GB unset or <=0: use malloc (DDR) for matrices/workspace\n");
    }
    myprintf("bench: pool_active=%d hugepage_supported=%d\n", bench_hbm_pool_active(),
             bench_hbm_hugepage_supported());
  }
  /* Init matrices */
  /* [IMPORTANT] ELPA needs lda = n */
  int_t lda = n;
  size_t a_bytes = sizeof(data_t) * n * lda;
  size_t e_bytes = sizeof(data_t) * n;
  data_t* a = (data_t*)hbm_malloc(a_bytes);
  data_t* e1 = (data_t*)hbm_malloc(e_bytes);
  data_t* e2 = (data_t*)hbm_malloc(e_bytes);

  char jobz = 'V', uplo = 'L';
  int_t lwork = -1, liwork = -1, iwkopt, info;
  data_t wkopt;
  /* workspace allocation */
#ifdef USE_MKL
  test_evd(&jobz, &uplo, &n, NULL, &lda, e2, &wkopt, &lwork, &iwkopt, &liwork,
           &info);
  lwork = (int_t)wkopt;
  liwork = iwkopt;
  myprintf("lwork=%d, liwork=%d\n", lwork, liwork);
  size_t work_bytes = sizeof(data_t) * lwork;
  size_t iwork_bytes = sizeof(data_t) * liwork;
  data_t* work = (data_t*)hbm_malloc(work_bytes);
  int_t* iwork = (int_t*)hbm_malloc(iwork_bytes);
  if (a == NULL || e1 == NULL || e2 == NULL || work == NULL || iwork == NULL) {
    die("Memory allocation failed");
  }
#else
#ifdef USE_PLASMA
  lwork = n * lda;
  liwork = 0;
  myprintf("lwork=%d, liwork=%d\n", lwork, liwork);
  size_t work_bytes = sizeof(data_t) * lwork;
  size_t iwork_bytes = 0;
  data_t* work = (data_t*)hbm_malloc(work_bytes);
  int_t* iwork = NULL;
  if (a == NULL || e1 == NULL || e2 == NULL) {
    die("Memory allocation failed");
  }
#else
  lwork = 4 * n * n + (40 + (2 * w + 1)) * n;  // (4*n^2 + (32 + ldab)*n + 1)
  lwork = lwork < 100000 ? 100000 : lwork;     // for small n
  liwork = 80 * n;                             // 76n + 6
  myprintf("lwork=%d, liwork=%d\n", lwork, liwork);
  size_t work_bytes = sizeof(data_t) * lwork;
  size_t iwork_bytes = sizeof(data_t) * liwork;
  data_t* work = (data_t*)hbm_malloc(work_bytes);
  int_t* iwork = (int_t*)hbm_malloc(iwork_bytes);
  if (a == NULL || e1 == NULL || e2 == NULL || work == NULL || iwork == NULL) {
    die("Memory allocation failed");
  }
#endif
#endif
  /* Matrix generation */
  double tgen = -wall_time();
#ifdef SSPD_MATRIX
  // sspd_matrix(a, n, lda);
#else
#ifdef PLASMA_MATRIX
  for (int i = 0; i < n; i++) {
    e1[i] = (double)i + 1;
  }
  int iseed = 88, mode = 0;
  data_t cond = 1e6, dmax = 100.;
  latms(&n, &n, "S", &iseed, "S", e1, &mode, &cond, &dmax, &n, &n, "N", a, &lda,
        work, &info);
  lasrt("I", &n, e1, &info);
#else
  rs_matrix(a, n, lda);
#endif
#endif
  tgen += wall_time();
  myprintf("matrix generation %lf s\n", tgen);
  data_t* a_cpy = (data_t*)hbm_malloc(a_bytes);
  lacpy("A", &n, &n, a, &lda, a_cpy, &lda);
  /* Call syevd */
#ifdef WARMUP
  /* Warm up */
  lacpy("A", &n, &n, a_cpy, &lda, a, &lda);
  // BlasSetNumThreads(1);
  // printf("BlasSetNumThreads(1)\n");
  test_evd(&jobz, &uplo, &n, a, &lda, e2, work, &lwork, iwork, &liwork, &info);
  // BlasSetNumThreads(36);
  // printf("BlasSetNumThreads(36)\n");
#endif

#ifdef USE_DOUBLE
  myprintf("-----Double EVD -----\n");
#else
  myprintf("-----Single EVD -----\n");
#endif

  MPI_Barrier(MPI_COMM_WORLD);
  data_t time = 0.0;
  for (int i = 0; i < repeat; ++i) {
    lacpy("A", &n, &n, a_cpy, &lda, a, &lda);
    // BlasSetNumThreads(1);
    time += test_evd(&jobz, &uplo, &n, a, &lda, e2, work, &lwork, iwork,
      &liwork, &info);
    // BlasSetNumThreads(36);
  }
  double my_avg_time = (double)time / repeat;
  double* all_times = NULL;
  if (rk == 0) all_times = (double*)heap_malloc(sizeof(double) * sz, "MPI_Gather all_times");
  MPI_Gather(&my_avg_time, 1, MPI_DOUBLE, all_times, 1, MPI_DOUBLE, 0,
             MPI_COMM_WORLD);
  if (rk == 0) {
    double sum = 0.0, min_t = all_times[0], max_t = all_times[0];
    int min_rk = 0, max_rk = 0;
    for (int i = 0; i < sz; ++i) {
      sum += all_times[i];
      if (all_times[i] < min_t) { min_t = all_times[i]; min_rk = i; }
      if (all_times[i] > max_t) { max_t = all_times[i]; max_rk = i; }
    }
    double mean = sum / sz;
    double var_sum = 0.0;
    for (int i = 0; i < sz; ++i) {
      double diff = all_times[i] - mean;
      var_sum += diff * diff;
    }
    double variance = var_sum / sz;
    printf("[Rank 0/%d] n=%d,w=%d,b=%d,ib=%d,wb=%d,repeat=%d,mean=%.6f,std=%.6f,min=%.6f,max=%.6f,spread=%.6f\n",
           sz, n, w, b, ib, wb, repeat, mean, sqrt(variance), min_t, max_t, max_t - min_t);
    printf("per-rank:");
    for (int i = 0; i < sz; ++i) printf(" %.6f", all_times[i]);
    printf("\n");
    fflush(stdout);
    free(all_times);
  }

  /* Check the result */
  if (info != 0) {
    myprintf("-- EVD failed ! \n");
  }
  hbm_free(work, work_bytes);
  hbm_free(iwork, iwork_bytes);
#ifdef CHECK
  /* PLASMA will change the number of threads mkl used*/
  omp_set_num_threads(atoi(getenv("OMP_NUM_THREADS")));
  data_t eps = lamch("e");
  time = -wall_time();
  info = check_eigenvectors(n, a, lda, eps);
  time += wall_time();
  myprintf("check_eigenvectors %lf s\n", time);
  time = -wall_time();
  info = check_eigendecomp(n, a_cpy, lda, a, lda, e2, eps);
  time += wall_time();
  myprintf("check_eigendecomp %lf s\n", time);
#ifdef CHECK_EIGVALUES
  time = -wall_time();
  lwork = liwork = -1;
  syevd(&jobz, &uplo, &n, NULL, &lda, e2, &wkopt, &lwork, &iwkopt, &liwork,
        &info);
  lwork = (int_t)wkopt;
  liwork = iwkopt;
  work = (data_t*)heap_malloc(sizeof(data_t) * lwork, "CHECK_EIGVALUES work");
  iwork = (int_t*)heap_malloc(sizeof(data_t) * liwork, "CHECK_EIGVALUES iwork");
  syevd(&jobz, &uplo, &n, a_cpy, &lda, e1, work, &lwork, iwork, &liwork, &info);
  free(work);
  free(iwork);
  info = check_eigenvalues(n, e1, e2, eps);
  time += wall_time();
  myprintf("check_eigenvalues %lf s\n", time);
#endif
#endif
  hbm_free(a_cpy, a_bytes);
  /* Finalize */
  hbm_free(a, a_bytes);
  hbm_free(e1, e_bytes);
  hbm_free(e2, e_bytes);
  {
    uint64_t local[4] = {0, 0, 0, 0};
    if (bench_hbm_pool_active()) {
      size_t u, p, c, na;
      bench_hbm_pool_get_stats(&u, &p, &c, &na);
      local[0] = (uint64_t)u;
      local[1] = (uint64_t)p;
      local[2] = (uint64_t)c;
      local[3] = (uint64_t)na;
    }
    uint64_t *all = NULL;
    if (rk == 0) all = (uint64_t *)malloc((size_t)sz * 4u * sizeof(uint64_t));
    MPI_Gather(local, (int)(4 * sizeof(uint64_t)), MPI_BYTE, all, (int)(4 * sizeof(uint64_t)), MPI_BYTE, 0,
               MPI_COMM_WORLD);
    if (rk == 0 && bench_hbm_pool_active() && all != NULL) {
      printf("--- HBM pool (BLAS_HBM_SIZE_GB) per rank ---\n");
      for (int i = 0; i < sz; ++i) {
        /* local[] order: [0]=used [1]=capacity [2]=peak [3]=allocs (see bench_hbm_pool_get_stats) */
        printf(
            "  rank %3d: peak_used=%" PRIu64 " B (%.3f GiB)  capacity=%" PRIu64 " B (%.3f GiB)  allocs=%" PRIu64
            "\n",
            i, all[i * 4u + 2u], (double)all[i * 4u + 2u] / (1024.0 * 1024.0 * 1024.0), all[i * 4u + 1u],
            (double)all[i * 4u + 1u] / (1024.0 * 1024.0 * 1024.0), all[i * 4u + 3u]);
      }
      free(all);
    } else if (rk == 0 && all != NULL) {
      free(all);
    }
  }
  bench_hbm_pool_destroy();
  MPI_Finalize();
  return 0;
}
