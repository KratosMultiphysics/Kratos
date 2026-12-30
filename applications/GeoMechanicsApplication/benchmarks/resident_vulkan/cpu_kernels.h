// The reference executable uses OpenMP work sharing. All FE arithmetic and
// material history use the requested scalar type. There is no Vulkan device.
#pragma once
#include "model.h"
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <omp.h>
#include "kernel_types.h"

namespace Resident::Cpu
{
using namespace Numerics;

inline Layout           m;
inline int*             ids;
inline R*               v;
inline thread_local int invocation;

int index1() { return invocation; }

bool finite_number(R x) { return std::isfinite(x); }

R sq(R x) { return x * x; }

void atomicOr(int& dest, int x) { std::atomic_ref<int>(dest).fetch_or(x); }

void atomicMax(int& dest, int x)
{
    std::atomic_ref<int> ref(dest);
    int                  old = ref.load();
    while (old < x && !ref.compare_exchange_weak(old, x)) {
    }
}

// Exact exponent arithmetic without a library call for normal results.
inline double frexp(double x, int& e)
{
    const auto bits   = std::bit_cast<std::uint64_t>(x);
    const int  biased = int(bits >> 52 & 2047);
    if (biased == 0 || biased == 2047) return std::frexp(x, &e);
    e = biased - 1022;
    return std::bit_cast<double>((bits & ~(std::uint64_t(2047) << 52)) | (std::uint64_t(1022) << 52));
}

inline double ldexp(double x, int e)
{
    if (e < -1000 || e > 1000) return std::ldexp(x, e);
    return x * std::bit_cast<double>(std::uint64_t(e + 1023) << 52);
}

// Internal linkage lets the compiler inline and specialise the kernels.
namespace
{
#include "cpu_kernels.inc"
}
} // namespace Resident::Cpu
