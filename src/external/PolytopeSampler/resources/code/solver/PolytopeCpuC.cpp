// Processor feature detection of the shared-library build (see polytope_solver_c.h). This file
// is compiled without AVX flags in every build, so that it can run on a processor without AVX.
#include <cstdint>
#include "polytope_solver_c.h"

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386) || defined(_M_IX86)
#include "FeatureDetector/cpu_x86.h"
#include "FeatureDetector/cpu_x86.cpp"
#define POLYTOPE_X86 1
#endif

extern "C"
{

POLYTOPE_API uint32_t polytope_cpu_features(void)
{
#ifdef POLYTOPE_X86
	try
	{
		FeatureDetector::cpu_x86 f;
		f.detect_host();
		uint32_t bits = 0;
		if (f.HW_SSE) bits |= POLYTOPE_CPU_SSE;
		if (f.HW_SSE2) bits |= POLYTOPE_CPU_SSE2;
		if (f.HW_SSE3) bits |= POLYTOPE_CPU_SSE3;
		if (f.HW_SSE41) bits |= POLYTOPE_CPU_SSE41;
		if (f.HW_SSE42) bits |= POLYTOPE_CPU_SSE42;
		if (f.HW_AVX) bits |= POLYTOPE_CPU_AVX;
		if (f.HW_AVX2) bits |= POLYTOPE_CPU_AVX2;
		if (f.HW_FMA3) bits |= POLYTOPE_CPU_FMA;
		if (f.HW_AVX512_F) bits |= POLYTOPE_CPU_AVX512F;
		if (f.OS_AVX) bits |= POLYTOPE_CPU_OS_AVX;
		if (f.OS_AVX512) bits |= POLYTOPE_CPU_OS_AVX512;
		return bits;
	}
	catch (...)
	{
		return 0;
	}
#else
	return 0;
#endif
}

POLYTOPE_API int polytope_cpu_supports_avx2(void)
{
	const uint32_t need = POLYTOPE_CPU_AVX2 | POLYTOPE_CPU_FMA | POLYTOPE_CPU_OS_AVX;
	return (polytope_cpu_features() & need) == need ? 1 : 0;
}

}
