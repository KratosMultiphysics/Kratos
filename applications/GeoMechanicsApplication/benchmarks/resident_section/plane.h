// Plane strain equations for the Singapore Section A-A benchmark.
// Compression is positive. Shear components here are physical tensor values.
#pragma once

#include <cmath>
#include <limits>

namespace Section
{
#ifdef __CUDACC__
#define SG __host__ __device__ inline
#else
#define SG inline
#endif
#ifdef SG_FP32
using Real = float;
#else
using Real = double;
#endif
constexpr Real epsilon        = std::numeric_limits<Real>::epsilon();
constexpr Real nu             = Real(.2);
constexpr Real floor_pressure = Real(.01);

struct Card {
    Real e50, eur, k0, sin_phi, shift, strength, alpha, aspect, href, ratio, g0;
};

template <class T>
struct Triple {
    T x, y, z;

    SG T& operator[](int j) { return j == 0 ? x : (j == 1 ? y : z); }

    SG const T& operator[](int j) const { return j == 0 ? x : (j == 1 ? y : z); }
};

using Vec = Triple<Real>;

SG Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }

SG Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }

SG Vec operator*(Real k, Vec a) { return {k * a.x, k * a.y, k * a.z}; }

SG Vec cross(Vec a, Vec b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

SG Real dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

SG Real largest(Vec a) { return fmax(fabs(a.x), fmax(fabs(a.y), fabs(a.z))); }

// Three simultaneous directional derivatives, first used for the local
// Jacobian, then for the total derivative including substep history.
struct Jet {
    Real v;
    Vec  d;

    SG Jet(Real value = 0) : v(value), d{} {}

    SG Jet(Real value, Vec derivative) : v(value), d(derivative) {}
};

SG Jet operator+(Jet a, Jet b) { return {a.v + b.v, a.d + b.d}; }

SG Jet operator-(Jet a, Jet b) { return {a.v - b.v, a.d - b.d}; }

SG Jet operator-(Jet a) { return {-a.v, Real(-1) * a.d}; }

SG Jet operator*(Jet a, Jet b) { return {a.v * b.v, b.v * a.d + a.v * b.d}; }

SG Jet operator/(Jet a, Jet b)
{
    const Real v = a.v / b.v;
    return {v, (Real(1) / b.v) * (a.d - v * b.d)};
}

SG Real value(Real a) { return a; }

SG Real value(Jet a) { return a.v; }

template <class T>
SG T sq(T a)
{
    return a * a;
}

template <class T>
SG T positive(T a)
{
    return value(a) > 0 ? a : T(0);
}

template <class T>
SG T higher(T a, T b)
{
    return value(a) > value(b) ? a : b;
}

template <class T>
SG T lower(T a, T b)
{
    return value(a) <= value(b) ? a : b;
}

SG Real root(Real a) { return sqrt(a); }

SG Jet root(Jet a)
{
    if (a.v <= 0) return Jet(0);
    const Real s = sqrt(a.v);
    return {s, (Real(.5) / s) * a.d};
}

SG Real power(Real a, Real b) { return pow(a, b); }

SG Jet power(Jet a, Real b)
{
    const Real y = pow(a.v, b);
    return {y, (b * y / a.v) * a.d};
}

SG Real logarithm(Real a) { return log1p(a); }

SG Jet logarithm(Jet a) { return {log1p(a.v), (1 / (1 + a.v)) * a.d}; }

SG Real exponential(Real a) { return expm1(a); }

SG Jet exponential(Jet a) { return {expm1(a.v), exp(a.v) * a.d}; }

template <class T>
struct Tensor {
    T x, y, z, s;

    SG Tensor scaled(T k) const { return {k * x, k * y, k * z, k * s}; }

    SG T norm2() const { return x * x + y * y + z * z + 2 * s * s; }
};

template <class T>
SG Tensor<T> operator+(Tensor<T> a, Tensor<T> b)
{
    return {a.x + b.x, a.y + b.y, a.z + b.z, a.s + b.s};
}

template <class T>
SG Tensor<Real> scalar(Tensor<T> a)
{
    return {value(a.x), value(a.y), value(a.z), value(a.s)};
}

template <class T>
struct State {
    Tensor<T> stress, history;
    T         kappa, cap, minor, minimum;
};

template <class T>
SG State<Real> scalar(State<T> a)
{
    return {scalar(a.stress), scalar(a.history), value(a.kappa),
            value(a.cap),     value(a.minor),    value(a.minimum)};
}

template <class T>
SG Tensor<T> lift(Tensor<Real> a)
{
    return {a.x, a.y, a.z, a.s};
}

template <class T>
SG State<T> lift(State<Real> a)
{
    return {lift<T>(a.stress), lift<T>(a.history), a.kappa, a.cap, a.minor, a.minimum};
}

template <class T>
struct Rotation {
    T c, s; // cosine and sine of twice the rotation angle

    SG Tensor<T> rotate(Tensor<T> a) const
    {
        const T half = (a.x - a.y) * Real(.5);
        const T mean = (a.x + a.y) * Real(.5);
        const T gap  = half * c + a.s * s;
        return {mean + gap, mean - gap, a.z, a.s * c - half * s};
    }

    SG Tensor<T> restore(Tensor<T> a) const { return Rotation{c, -s}.rotate(a); }
};

template <class T>
SG Rotation<T> axes(Tensor<T> a)
{
    const T x = a.x - a.y, y = 2 * a.s;
    if (value(x) == 0 && value(y) == 0) return {1, 0};
    const T r = root(x * x + y * y);
    return {x / r, y / r};
}

template <class T>
struct Spectrum {
    Rotation<T> basis;
    Triple<T>   p;
    int         out;

    SG Tensor<T> restore(Triple<T> v) const
    {
        return basis.restore({out == 0 ? v.y : v.x, out == 2 ? v.y : v.z, v[out], 0});
    }
};

template <class T>
SG Spectrum<T> spectrum(Tensor<T> a)
{
    const auto frame = axes(a);
    const auto b     = frame.rotate(a);
    if (value(b.z) > value(b.x)) return {frame, {b.z, b.x, b.y}, 0};
    if (value(b.z) < value(b.y)) return {frame, {b.x, b.y, b.z}, 2};
    return {frame, {b.x, b.z, b.y}, 1};
}

template <class T>
SG Tensor<T> elastic(Tensor<T> a)
{
    const T common = nu / (1 - 2 * nu) * (a.x + a.y + a.z);
    return Tensor<T>{a.x + common, a.y + common, a.z + common, a.s}.scaled(Real(1) / (1 + nu));
}

template <class T>
SG T pressure(T b, const Card& m)
{
    return power((higher(b, T(floor_pressure)) + m.shift) / (100 + m.shift), Real(.8));
}

// The m=0.8 primitive is evaluated as a divided difference, including its
// equal-argument derivative. A crossing of the stiffness floor is split.
template <class T>
SG T mean_factor(T a, T b, const Card& m)
{
    const T hi = higher(a, b), lo = lower(a, b), first = higher(lo, T(floor_pressure));
    if (value(hi) <= floor_pressure) return pressure(first, m);
    const T x    = (hi - first) / (first + m.shift);
    const T corr = value(x) < Real(.0003) ? 1 + x * (Real(-.4) + x * (Real(.24) - Real(.168) * x))
                                          : exponential(Real(.2) * logarithm(x)) / (Real(.2) * x);
    if (value(lo) >= floor_pressure) return pressure(first, m) / corr;
    return pressure(first, m) * (hi - lo) / ((first - lo) + (hi - first) * corr);
}

template <class T>
SG T cap_radius(Triple<T> p, const Card& m)
{
    const T mean = (p.x + p.y + p.z) / 3;
    const T d    = (p.x - p.y + m.alpha * (p.y - p.z)) / m.aspect;
    return mean + sq(d) / (root(sq(mean + m.shift) + sq(d)) + mean + m.shift);
}

template <class T>
SG T shear(T q, T b, const Card& m)
{
    if (value(b) + m.shift <= 0) return 0;
    const Real a     = m.g0 > 0 ? 2 * m.ratio / m.eur : Real(1.1) / m.e50;
    const T    limit = m.strength * (b + m.shift);
    q                = lower(q, limit);
    return positive(q * (a / (1 - Real(.9) * q / limit) - 2 / m.eur) / pressure(b, m));
}

SG State<Real> initial(const Card& m, Real depth, bool upper)
{
    const Real  v = 10 * depth, k = m.k0 * (upper ? pow(Real(1.5), 1 - m.k0) : 1), h = k * v;
    State<Real> s = {{h, v, h, 0}, {}, shear(v - h, h, m), cap_radius(Vec{v, h, h}, m), h, m.g0};
    if (upper) {
        const Real a = Real(1.5) * v, b = m.k0 * a;
        s.kappa = higher(s.kappa, shear(a - b, b, m));
        s.cap   = higher(s.cap, cap_radius(Vec{a, b, b}, m));
    }
    return s;
}

template <class T>
struct Overlay {
    Tensor<T> h;
    T         minimum, stiffness, hard;
    bool      refine;
};

template <class T>
SG T projection(Tensor<T> d, Tensor<T> h)
{
    return root(3 * (sq(d.x * h.x) + sq(d.y * h.y) + sq(d.z * h.z) + (sq(d.x) + sq(d.y)) * sq(h.s)));
}

template <class T>
SG T reset(T d, T& h, Real threshold)
{
    if (fabs(value(d)) > 128 * epsilon && fabs(value(h)) > threshold && value(d) * value(h) < 0) {
        const T factor = 1 / root(1 + h);
        h              = 0;
        return factor;
    }
    return 1;
}

template <class T>
SG Overlay<T> overlay(const State<T>& old, Tensor<T> e, const Card& m)
{
    if (m.g0 == 0) return {{}, 0, 1, 1, false};
    const T         mean = (e.x + e.y + e.z) / 3;
    const Tensor<T> dev  = {e.x - mean, e.y - mean, e.z - mean, e.s};
    const T         n    = root(dev.norm2());
    const Real      tiny = sizeof(Real) == 8 ? Real(7.106e-15) : Real(1.e-12);
    if (value(n) <= tiny) {
        const T g = root(Real(1.5) * old.history.norm2());
        return {old.history, old.minimum, higher(T(1), m.g0 / sq(1 + 1925 * g)),
                power(old.minimum, 1 + m.ratio), false};
    }
    const auto d     = dev.scaled(1 / n);
    auto       frame = axes(d);
    if (fabs(value(d.x) - value(d.y)) + 2 * fabs(value(d.s)) <= 128 * epsilon)
        frame = axes(old.history);
    const auto dir   = frame.rotate(d);
    auto       start = frame.rotate(old.history);
    const Real tol   = 128 * epsilon * sqrt(value(old.history.norm2()));
    const T    rx = reset(dir.x, start.x, tol), ry = reset(dir.y, start.y, tol);
    reset(dir.z, start.z, tol);
    start.s        = start.s * rx * ry;
    const auto end = start + dir.scaled(n);
    const T    g = projection(dir, start), t = projection(dir, end);
    const T    x      = 1 + 1925 * g;
    const Real cutoff = (sqrt(m.g0) - 1) / 1925;
    T          stiff  = 1;
    if (value(g) < cutoff) {
        if (value(t) <= cutoff) stiff = m.g0 / (x * (1 + 1925 * t));
        else stiff = 1 + 1925 * sq(cutoff - g) / ((t - g) * x);
    }
    const T a = lower(old.minimum, higher(T(1), m.g0 / sq(1 + 3850 * g)));
    const T b = lower(a, higher(T(1), m.g0 / sq(1 + 3850 * t)));
    return {frame.restore(end), b, stiff, power(a * b, Real(.5) * (1 + m.ratio)),
            value(a) > Real(1.1) * value(b)};
}
} // namespace Section
