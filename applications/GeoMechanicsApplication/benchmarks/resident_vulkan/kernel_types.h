// GLSL scalar and tensor types for the OpenMP and CUDA kernels.
#pragma once
#include <limits>
#define GLM_FORCE_SWIZZLE
#include <glm/glm.hpp>

#ifdef __CUDACC__
#define FEM_INLINE __device__ __forceinline__
#else
#define FEM_INLINE inline
#endif

namespace Resident::Numerics
{
#ifdef FP64
using R = double;
#else
using R = float;
#endif
using R2 = glm::vec<2, R>;
using R3 = glm::vec<3, R>;
using R4 = glm::vec<4, R>;
using M2 = glm::mat<2, 2, R>;
using M3 = glm::mat<3, 3, R>;
using M4 = glm::mat<4, 4, R>;
using glm::abs;
using glm::any;
using glm::ceil;
using glm::cross;
using glm::determinant;
using glm::dot;
using glm::exp;
using glm::frexp;
using glm::inverse;
using glm::isinf;
using glm::isnan;
using glm::ldexp;
using glm::length;
using glm::log;
using glm::max;
using glm::min;
using glm::mix;
using glm::pow;
using glm::round;
using glm::sqrt;
using glm::transpose;
using glm::uvec4;
using uint         = unsigned;
constexpr R EPS    = std::numeric_limits<R>::epsilon();
constexpr R TWO_PI = R(6.28318530717958647693);

template <int N>
FEM_INLINE glm::vec<N, R> operator*(int a, const glm::vec<N, R>& v)
{
    return R(a) * v;
}

template <int N>
FEM_INLINE glm::vec<N, R> operator*(const glm::vec<N, R>& v, int a)
{
    return v * R(a);
}

template <int N>
FEM_INLINE glm::vec<N, R> operator/(const glm::vec<N, R>& v, int a)
{
    return v / R(a);
}
} // namespace Resident::Numerics
#undef FEM_INLINE
