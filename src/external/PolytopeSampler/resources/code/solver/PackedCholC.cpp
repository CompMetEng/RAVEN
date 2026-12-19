// C interface of the PolytopeSampler solver for shared libraries (see polytope_solver_c.h).
// It calls the same templated solver as the mex entry PackedChol.cpp, with 64-bit indices.
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <algorithm>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#include "PackedCSparse/PackedChol.h"
#include "polytope_solver_c.h"

// SIMD_LEN is the number of lanes of the file; 0 means one lane (a plain vector)
#ifndef SIMD_LEN
#define SIMD_LEN 0
#endif

namespace
{
using Index = std::int64_t;
const size_t chol_k = (SIMD_LEN == 0) ? 1 : SIMD_LEN;
using CholObj = PackedChol<chol_k, Index>;
using Matrix = SparseMatrix<double, Index>;
using Tx2 = FloatArray<double, chol_k>;
static_assert(sizeof(Tx2) == chol_k * sizeof(double), "a lane vector must be a packed array of doubles");

struct ArgumentError : std::runtime_error
{
	using std::runtime_error::runtime_error;
};

// Writes a message into the caller's buffer, truncated and zero-terminated.
void setMessage(char* err, size_t err_len, const char* msg)
{
	if (err == nullptr || err_len == 0) return;
	std::strncpy(err, msg, err_len - 1);
	err[err_len - 1] = '\0';
}

// Runs f and turns every exception into an error code and a message.
template <typename F>
int guarded(char* err, size_t err_len, F&& f)
{
	if (err != nullptr && err_len > 0) err[0] = '\0';
	try
	{
		f();
		return POLYTOPE_OK;
	}
	catch (const ArgumentError& e)
	{
		setMessage(err, err_len, e.what());
		return POLYTOPE_ERR_ARGUMENT;
	}
	catch (const std::bad_alloc&)
	{
		setMessage(err, err_len, "out of memory");
		return POLYTOPE_ERR_MEMORY;
	}
	catch (const std::logic_error& e)
	{
		setMessage(err, err_len, e.what());
		return POLYTOPE_ERR_STATE;
	}
	catch (const std::exception& e)
	{
		setMessage(err, err_len, e.what());
		return POLYTOPE_ERR_INTERNAL;
	}
	catch (...)
	{
		setMessage(err, err_len, "unknown exception");
		return POLYTOPE_ERR_UNKNOWN;
	}
}

void require(bool ok, const char* msg)
{
	if (!ok) throw ArgumentError(msg);
}

// Aligned work buffer for lane vectors: the AVX2 code loads and stores them with aligned
// instructions, and the caller's arrays have no alignment guarantee.
struct LaneBuffer
{
	UniqueAlignedPtr<Tx2> data;
	size_t len;
	explicit LaneBuffer(size_t len_) : data(pcs_aligned_new<Tx2>(len_ > 0 ? len_ : 1)), len(len_) {}
	Tx2* get() { return data.get(); }
	void load(const double* src) { if (len > 0) std::memcpy(static_cast<void*>(data.get()), src, len * sizeof(Tx2)); }
	void store(double* dst) const { if (len > 0) std::memcpy(dst, static_cast<const void*>(data.get()), len * sizeof(Tx2)); }
};

CholObj* solverOf(polytope_solver* h)
{
	require(h != nullptr, "the solver handle is NULL");
	return reinterpret_cast<CholObj*>(h);
}
}

extern "C"
{

POLYTOPE_API int polytope_solver_abi_version(void)
{
	return 1;
}

POLYTOPE_API int polytope_solver_info(int* simd_length, int* lanes, int* has_openmp)
{
	if (simd_length) *simd_length = SIMD_LEN;
	if (lanes) *lanes = (int)chol_k;
	if (has_openmp)
	{
#ifdef _OPENMP
		*has_openmp = 1;
#else
		*has_openmp = 0;
#endif
	}
	return POLYTOPE_OK;
}

POLYTOPE_API int polytope_solver_new(int64_t m, int64_t n, const int64_t* col_ptr, const int64_t* row_idx,
                                     const double* values, uint64_t seed, polytope_solver** handle,
                                     char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		require(handle != nullptr, "handle is NULL");
		*handle = nullptr;
		require(m >= 0 && n >= 0, "the matrix size is negative");
		require(col_ptr != nullptr, "col_ptr is NULL");
		require(col_ptr[0] == 0, "col_ptr[0] must be 0");
		for (int64_t j = 0; j < n; j++)
			require(col_ptr[j + 1] >= col_ptr[j], "col_ptr must not decrease");
		int64_t nnz = col_ptr[n];
		require(nnz == 0 || (row_idx != nullptr && values != nullptr), "row_idx or values is NULL");
		for (int64_t j = 0; j < n; j++)
			for (int64_t s = col_ptr[j]; s < col_ptr[j + 1]; s++)
			{
				require(row_idx[s] >= 0 && row_idx[s] < m, "a row index is outside 0..m-1");
				require(s == col_ptr[j] || row_idx[s] > row_idx[s - 1],
				        "row indices must be strictly increasing inside a column");
			}

		Matrix A(m, n, nnz);
		std::copy(col_ptr, col_ptr + n + 1, A.p.get());
		if (nnz > 0)
		{
			std::copy(row_idx, row_idx + nnz, A.i.get());
			std::copy(values, values + nnz, A.x.get());
		}
		CholObj* solver = new CholObj(A);
		solver->setSeed(seed);
		*handle = reinterpret_cast<polytope_solver*>(solver);
	});
}

POLYTOPE_API void polytope_solver_delete(polytope_solver* handle)
{
	try
	{
		delete reinterpret_cast<CholObj*>(handle);
	}
	catch (...)
	{
	}
}

POLYTOPE_API int polytope_solver_dims(const polytope_solver* handle, int64_t* m, int64_t* n)
{
	return guarded(nullptr, 0, [&]() {
		const CholObj* s = reinterpret_cast<const CholObj*>(handle);
		require(s != nullptr && m != nullptr && n != nullptr, "a pointer is NULL");
		*m = s->A.m; *n = s->A.n;
	});
}

POLYTOPE_API int polytope_solver_set_accuracy_target(polytope_solver* handle, double target, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		solverOf(handle)->accuracyThreshold = target;
	});
}

POLYTOPE_API int polytope_solver_decompose(polytope_solver* handle, const double* w, double* accuracy,
                                           char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		size_t n = (size_t)s->A.n;
		require(n == 0 || w != nullptr, "w is NULL");
		LaneBuffer wb(n);
		wb.load(w);
		Tx2 ret = s->decompose(wb.get());
		if (accuracy != nullptr)
			for (size_t l = 0; l < chol_k; l++)
				accuracy[l] = get(ret, l);
	});
}

POLYTOPE_API int polytope_solver_solve(polytope_solver* handle, const double* b, double* out, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		size_t m = (size_t)s->A.m;
		require(m == 0 || (b != nullptr && out != nullptr), "b or out is NULL");
		LaneBuffer bb(m), ob(m);
		bb.load(b);
		s->solve(bb.get(), ob.get());
		ob.store(out);
	});
}

POLYTOPE_API int polytope_solver_leverage_score_complement(polytope_solver* handle, int64_t sketch_size, double* out,
                                                           char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		size_t n = (size_t)s->A.n;
		require(sketch_size >= 0, "sketch_size is negative");
		require(n == 0 || out != nullptr, "out is NULL");
		LaneBuffer ob(n);
		if (sketch_size == 0)
			s->leverageScoreComplement(ob.get());
		else
			s->leverageScoreComplementJL(ob.get(), (size_t)sketch_size);
		ob.store(out);
	});
}

POLYTOPE_API int polytope_solver_logdet(polytope_solver* handle, double* out, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		require(out != nullptr, "out is NULL");
		Tx2 ret = s->logdet();
		for (size_t l = 0; l < chol_k; l++)
			out[l] = get(ret, l);
	});
}

POLYTOPE_API int polytope_solver_diag_l(polytope_solver* handle, double* out, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		size_t m = (size_t)s->A.m;
		require(m == 0 || out != nullptr, "out is NULL");
		LaneBuffer ob(m);
		s->diagL(ob.get());
		ob.store(out);
	});
}

POLYTOPE_API int polytope_solver_l_nnz(polytope_solver* handle, int64_t* nnz, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		require(nnz != nullptr, "nnz is NULL");
		pcs_assert(s->decomposed, "L: Need to call decompose first.");
		*nnz = s->L.nnz();
	});
}

POLYTOPE_API int polytope_solver_get_l(polytope_solver* handle, int64_t lane, int64_t* col_ptr, int64_t* row_idx,
                                       double* values, char* err, size_t err_len)
{
	return guarded(err, err_len, [&]() {
		CholObj* s = solverOf(handle);
		require(lane >= 0 && lane < (int64_t)chol_k, "lane is outside 0..lanes-1");
		require(col_ptr != nullptr && row_idx != nullptr && values != nullptr, "an output pointer is NULL");
		SparseMatrix<double, Index> L = s->getL((Index)lane);
		Index nz = L.nnz();
		std::copy(L.p.get(), L.p.get() + L.n + 1, col_ptr);
		std::copy(L.i.get(), L.i.get() + nz, row_idx);
		std::copy(L.x.get(), L.x.get() + nz, values);
	});
}

POLYTOPE_API int polytope_solver_get_decompose_count(polytope_solver* handle, int64_t* counts)
{
	return guarded(nullptr, 0, [&]() {
		CholObj* s = solverOf(handle);
		require(counts != nullptr, "counts is NULL");
		for (size_t l = 0; l <= chol_k; l++)
			counts[l] = (int64_t)s->numExact[l];
	});
}

POLYTOPE_API int polytope_solver_set_threads(polytope_solver* handle, int threads)
{
	return guarded(nullptr, 0, [&]() {
		CholObj* s = solverOf(handle);
#ifdef _OPENMP
		s->threads = threads >= 1 ? (threads < (int)chol_k ? threads : (int)chol_k) : 1;
#else
		(void)threads;
		s->threads = 1;
#endif
	});
}

POLYTOPE_API int polytope_solver_get_threads(const polytope_solver* handle, int* threads)
{
	return guarded(nullptr, 0, [&]() {
		const CholObj* s = reinterpret_cast<const CholObj*>(handle);
		require(s != nullptr && threads != nullptr, "a pointer is NULL");
		*threads = s->threads;
	});
}

}
