/* C interface of the PolytopeSampler solver (shared library build).
 *
 * The library is compiled from PackedCholC.cpp with one lane count (SIMD_LEN 0, 1 or 4) and
 * exposes the commands of the mex solver (PackedChol.cpp) as plain C functions.
 *
 * Conventions
 *   - The constraint matrix A (m rows, n columns) is passed in compressed sparse column form
 *     with 64-bit signed indices: col_ptr has n + 1 entries, row_idx and values have
 *     col_ptr[n] entries. Row indices are strictly increasing inside a column.
 *   - A lane is one independent system that shares the sparsity pattern of A. With SIMD_LEN
 *     0 or 1 there is one lane, with SIMD_LEN 4 there are four. SIMD_LEN 0 and 1 use the same
 *     memory layout: a plain vector.
 *   - Vectors with a value for each lane have the lane index as the fastest index: the entry
 *     of lane l at position j is at [l + lanes * j]. This is the memory order of the k-by-len
 *     column-major MATLAB arrays that the mex solver takes.
 *       decompose input w:           lanes * n doubles (the diagonal of W in A W A')
 *       solve input b and output:    lanes * m doubles
 *       leverage_score_complement:   lanes * n doubles
 *       diag_l output:               lanes * m doubles
 *       decompose accuracy, logdet:  lanes doubles
 *   - Every function that can fail returns 0 on success and an error code on failure, and
 *     writes a zero-terminated message into err (err_len bytes) unless err is NULL. No C++
 *     exception leaves the library. The caller owns every buffer it passes in.
 *   - A handle is used by one thread at a time; separate handles are independent.
 */
#ifndef POLYTOPE_SOLVER_C_H
#define POLYTOPE_SOLVER_C_H

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32)
#  if defined(POLYTOPE_SOLVER_STATIC)
#    define POLYTOPE_API
#  else
#    define POLYTOPE_API __declspec(dllexport)
#  endif
#else
#  define POLYTOPE_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* error codes */
#define POLYTOPE_OK              0
#define POLYTOPE_ERR_ARGUMENT    1  /* invalid argument (null pointer, bad size, bad matrix) */
#define POLYTOPE_ERR_STATE       2  /* wrong call order or a failed internal check (for example solve before decompose) */
#define POLYTOPE_ERR_MEMORY      3  /* out of memory */
#define POLYTOPE_ERR_INTERNAL    4  /* any other C++ exception */
#define POLYTOPE_ERR_UNKNOWN     5  /* an exception that is not derived from std::exception */

/* bit masks of polytope_cpu_features */
#define POLYTOPE_CPU_SSE        (1u << 0)
#define POLYTOPE_CPU_SSE2       (1u << 1)
#define POLYTOPE_CPU_SSE3       (1u << 2)
#define POLYTOPE_CPU_SSE41      (1u << 3)
#define POLYTOPE_CPU_SSE42      (1u << 4)
#define POLYTOPE_CPU_AVX        (1u << 5)
#define POLYTOPE_CPU_AVX2       (1u << 6)
#define POLYTOPE_CPU_FMA        (1u << 7)
#define POLYTOPE_CPU_AVX512F    (1u << 8)
#define POLYTOPE_CPU_OS_AVX     (1u << 9)
#define POLYTOPE_CPU_OS_AVX512  (1u << 10)

typedef struct polytope_solver polytope_solver;

/* Version of this interface (1). */
POLYTOPE_API int polytope_solver_abi_version(void);

/* Build properties: SIMD_LEN of the file (0, 1 or 4), the number of lanes (1, 1 or 4) and
 * whether the file was compiled with OpenMP (1 or 0). */
POLYTOPE_API int polytope_solver_info(int* simd_length, int* lanes, int* has_openmp);

/* Features of the processor and the operating system, as a bit mask of POLYTOPE_CPU_*; 0 on
 * a processor that is not x86. This function is compiled without AVX instructions in every
 * build, so it can be called from the AVX2 files as well. */
POLYTOPE_API uint32_t polytope_cpu_features(void);

/* 1 if the AVX2 files can run: AVX2, FMA and operating system support for the AVX registers
 * (the test of MexSolver.solverName), else 0. */
POLYTOPE_API int polytope_cpu_supports_avx2(void);

/* Creates a solver for the m-by-n matrix A (command init). seed starts the random sketch of
 * the leverage scores (lane l uses seed + l). The accuracy target is 1e-6 until it is changed. */
POLYTOPE_API int polytope_solver_new(int64_t m, int64_t n, const int64_t* col_ptr, const int64_t* row_idx,
                                     const double* values, uint64_t seed, polytope_solver** handle,
                                     char* err, size_t err_len);

/* Frees a solver (command delete). NULL is accepted. */
POLYTOPE_API void polytope_solver_delete(polytope_solver* handle);

/* Rows and columns of A. */
POLYTOPE_API int polytope_solver_dims(const polytope_solver* handle, int64_t* m, int64_t* n);

/* Accuracy estimate above which a lane is recomputed in double-double precision (command
 * setAccuracyTarget). 0 makes every lane run in double-double precision. */
POLYTOPE_API int polytope_solver_set_accuracy_target(polytope_solver* handle, double target, char* err, size_t err_len);

/* Factorises A diag(w) A' (command decompose). accuracy (lanes doubles) receives the
 * accuracy estimate of the double-precision factor of each lane; it may be NULL. */
POLYTOPE_API int polytope_solver_decompose(polytope_solver* handle, const double* w, double* accuracy,
                                           char* err, size_t err_len);

/* out = (A diag(w) A')^-1 b with the current factor (command solve). b and out may not overlap. */
POLYTOPE_API int polytope_solver_solve(polytope_solver* handle, const double* b, double* out, char* err, size_t err_len);

/* out = 1 - w .* diag(A' (A diag(w) A')^-1 A) (command leverageScoreComplement). sketch_size
 * 0 computes it exactly; a positive value uses a Johnson-Lindenstrauss sketch of that size. */
POLYTOPE_API int polytope_solver_leverage_score_complement(polytope_solver* handle, int64_t sketch_size, double* out,
                                                           char* err, size_t err_len);

/* log det (A diag(w) A') of each lane (command logdet). */
POLYTOPE_API int polytope_solver_logdet(polytope_solver* handle, double* out, char* err, size_t err_len);

/* Diagonal of the Cholesky factor of each lane (command diagL). */
POLYTOPE_API int polytope_solver_diag_l(polytope_solver* handle, double* out, char* err, size_t err_len);

/* Number of stored entries of the Cholesky factor L (m-by-m, lower triangular, CSC). */
POLYTOPE_API int polytope_solver_l_nnz(polytope_solver* handle, int64_t* nnz, char* err, size_t err_len);

/* Cholesky factor of one lane in CSC form (command L): col_ptr has m + 1 entries, row_idx and
 * values have polytope_solver_l_nnz entries. */
POLYTOPE_API int polytope_solver_get_l(polytope_solver* handle, int64_t lane, int64_t* col_ptr, int64_t* row_idx,
                                       double* values, char* err, size_t err_len);

/* counts[0..lanes-1]: number of double-double factorisations of each lane; counts[lanes]:
 * number of decompose calls (command getDecomposeCount). counts has lanes + 1 entries. */
POLYTOPE_API int polytope_solver_get_decompose_count(polytope_solver* handle, int64_t* counts);

/* Threads for the double-double lanes (command setThreads): limited to 1..lanes, and 1 in a
 * build without OpenMP. */
POLYTOPE_API int polytope_solver_set_threads(polytope_solver* handle, int threads);

/* Threads in use (command getThreads). */
POLYTOPE_API int polytope_solver_get_threads(const polytope_solver* handle, int* threads);

/* Fill-reducing orders of a symmetric sparse matrix, as MATLAB's amd and dissect give them to
 * Polytope.reorder: the pattern of the n-by-n matrix (compressed sparse column form with 64-bit
 * indices, any order of the row indices in a column, the diagonal optional) is used, and the
 * pattern is made symmetric. perm (n entries) receives the order: the k-th pivot is vertex
 * perm[k] (zero-based, like the vector p of MATLAB, minus 1).
 *   method POLYTOPE_ORDER_AMD:   approximate minimum degree (SuiteSparse AMD, default controls)
 *   method POLYTOPE_ORDER_METIS: nested dissection (METIS_NodeND); metis_options may be NULL
 *     (METIS defaults) or an array of METIS_NOPTIONS (40) entries in which a negative entry keeps
 *     the default of that option. The order is the same for the same input and options.
 * These functions are in every library of the bundle (they need no solver handle). */
#define POLYTOPE_ORDER_AMD    0
#define POLYTOPE_ORDER_METIS  1
POLYTOPE_API int polytope_order(int64_t n, const int64_t* col_ptr, const int64_t* row_idx, int method,
                                const int64_t* metis_options, int64_t* perm, char* err, size_t err_len);

#ifdef __cplusplus
}
#endif

#endif
