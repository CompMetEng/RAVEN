// Fill-reducing orders for the Cholesky factor of a symmetric sparse matrix (see polytope_solver_c.h):
// approximate minimum degree (SuiteSparse AMD) and nested dissection (METIS). They are the orders that
// MATLAB's amd and dissect give to Polytope.reorder in the PolytopeSampler package. The sources of both
// are in order/ (licences in order/amd/COPYING and order/metis/COPYING).
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <exception>
#include <new>
#include <string>
#include <vector>
#include "polytope_solver_c.h"
#include "order/amd/amd.h"
#include "order/metis/include/metis.h"

namespace
{
void setMessage(char* err, size_t err_len, const char* msg)
{
	if (err == nullptr || err_len == 0) return;
	std::strncpy(err, msg, err_len - 1);
	err[err_len - 1] = '\0';
}

// Symmetric adjacency structure without the diagonal, entries sorted and unique per vertex.
void adjacency(int64_t n, const int64_t* col_ptr, const int64_t* row_idx, std::vector<idx_t>& xadj, std::vector<idx_t>& adj)
{
	std::vector<int64_t> deg(n + 1, 0);
	for (int64_t j = 0; j < n; ++j)
		for (int64_t p = col_ptr[j]; p < col_ptr[j + 1]; ++p)
		{
			int64_t i = row_idx[p];
			if (i != j) { ++deg[i]; ++deg[j]; }
		}
	std::vector<int64_t> start(n + 1, 0);
	for (int64_t v = 0; v < n; ++v) start[v + 1] = start[v] + deg[v];
	std::vector<idx_t> tmp(start[n]);
	std::vector<int64_t> fill(start.begin(), start.end() - 1);
	for (int64_t j = 0; j < n; ++j)
		for (int64_t p = col_ptr[j]; p < col_ptr[j + 1]; ++p)
		{
			int64_t i = row_idx[p];
			if (i != j) { tmp[fill[i]++] = (idx_t)j; tmp[fill[j]++] = (idx_t)i; }
		}
	xadj.assign(n + 1, 0);
	adj.clear();
	adj.reserve(tmp.size());
	for (int64_t v = 0; v < n; ++v)
	{
		auto b = tmp.begin() + start[v], e = tmp.begin() + start[v + 1];
		std::sort(b, e);
		e = std::unique(b, e);
		adj.insert(adj.end(), b, e);
		xadj[v + 1] = (idx_t)adj.size();
	}
}
}

extern "C"
{

POLYTOPE_API int polytope_order(int64_t n, const int64_t* col_ptr, const int64_t* row_idx, int method,
                                const int64_t* metis_options, int64_t* perm, char* err, size_t err_len)
{
	if (err != nullptr && err_len > 0) err[0] = '\0';
	try
	{
		if (n < 0 || (n > 0 && (col_ptr == nullptr || perm == nullptr)) || (n > 0 && col_ptr[n] > 0 && row_idx == nullptr))
		{
			setMessage(err, err_len, "invalid argument: null pointer or negative size");
			return POLYTOPE_ERR_ARGUMENT;
		}
		if (n == 0) return POLYTOPE_OK;
		if (col_ptr[0] != 0)
		{
			setMessage(err, err_len, "invalid argument: col_ptr[0] must be 0");
			return POLYTOPE_ERR_ARGUMENT;
		}
		for (int64_t j = 0; j < n; ++j)
		{
			if (col_ptr[j + 1] < col_ptr[j])
			{
				setMessage(err, err_len, "invalid argument: col_ptr must not decrease");
				return POLYTOPE_ERR_ARGUMENT;
			}
			for (int64_t p = col_ptr[j]; p < col_ptr[j + 1]; ++p)
				if (row_idx[p] < 0 || row_idx[p] >= n)
				{
					setMessage(err, err_len, "invalid argument: row index out of range");
					return POLYTOPE_ERR_ARGUMENT;
				}
		}
		if (method == POLYTOPE_ORDER_AMD)
		{
			// the pattern of A + A' is used by AMD; control and info are the defaults of MATLAB's amd
			std::vector<int64_t> p(n);
			int status = amd_l_order((int64_t)n, (const int64_t*)col_ptr, (const int64_t*)row_idx, (int64_t*)p.data(), nullptr, nullptr);
			if (status == AMD_OUT_OF_MEMORY) { setMessage(err, err_len, "out of memory"); return POLYTOPE_ERR_MEMORY; }
			if (status < 0) { setMessage(err, err_len, "AMD rejected the matrix"); return POLYTOPE_ERR_ARGUMENT; }
			std::copy(p.begin(), p.end(), perm);
			return POLYTOPE_OK;
		}
		if (method == POLYTOPE_ORDER_METIS)
		{
			std::vector<idx_t> xadj, adj;
			adjacency(n, col_ptr, row_idx, xadj, adj);
			idx_t nv = (idx_t)n;
			idx_t options[METIS_NOPTIONS];
			METIS_SetDefaultOptions(options);
			if (metis_options != nullptr)
				for (int k = 0; k < METIS_NOPTIONS; ++k)
					if (metis_options[k] >= 0) options[k] = (idx_t)metis_options[k];
			std::vector<idx_t> p(n), ip(n);
			int status = METIS_NodeND(&nv, xadj.data(), adj.empty() ? nullptr : adj.data(), nullptr, options, p.data(), ip.data());
			if (status == METIS_ERROR_MEMORY) { setMessage(err, err_len, "out of memory"); return POLYTOPE_ERR_MEMORY; }
			if (status != METIS_OK) { setMessage(err, err_len, "METIS failed"); return POLYTOPE_ERR_INTERNAL; }
			for (int64_t k = 0; k < n; ++k) perm[k] = p[k];  // METIS perm[k] is the vertex placed at position k (iperm is its inverse)
			return POLYTOPE_OK;
		}
		setMessage(err, err_len, "invalid argument: unknown ordering method");
		return POLYTOPE_ERR_ARGUMENT;
	}
	catch (const std::bad_alloc&)
	{
		setMessage(err, err_len, "out of memory");
		return POLYTOPE_ERR_MEMORY;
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

}
