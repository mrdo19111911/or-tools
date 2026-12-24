// Fragment of routing_ils.cc (textual include), outside of the namespaces:
// [d25m] compiler intrinsics of the fast path. Needs nothing before it.
#include <bit>
#include <cstdint>
#if defined(_MSC_VER)
#include <intrin.h>
#elif defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

// Number of bits set.
#if defined(_MSC_VER) && !defined(__clang__) && defined(_M_X64)
#define ORT_FAST_POPCOUNT(x) static_cast<int>(__popcnt64(x))
#else
#define ORT_FAST_POPCOUNT(x) std::popcount(static_cast<uint64_t>(x))
#endif

// Prefetch, time stamp counter (0: none).
#if defined(_M_X64) || defined(__x86_64__)
#define ORT_FAST_PREFETCH(p) \
  _mm_prefetch(reinterpret_cast<const char*>(p), _MM_HINT_T0)
#define ORT_FAST_TSC() static_cast<uint64_t>(__rdtsc())
#else
#define ORT_FAST_PREFETCH(p) static_cast<void>(p)
#define ORT_FAST_TSC() uint64_t{0}
#endif
