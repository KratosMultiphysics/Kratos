// Singapore plane-strain return map. Unknowns are the slip-augmented
// major stress, intermediate stress and minor confinement.
#pragma once
#include "plane.h"

namespace Section
{
enum Branch { Open, Low, High, OneOpen, OneHigh, TwoOpen, Released };

template <class T>
struct System {
    Tensor<T> stress, load;
    T         kappa, cap, minor, ratio;
};

template <class T>
SG System<T> system_for(const State<T>& old, Tensor<T> e, const Overlay<T>& law)
{
    return {old.stress, elastic(e).scaled(law.hard), old.kappa, old.cap,
            old.minor,  law.stiffness / law.hard};
}

template <class T>
SG System<Real> scalar(const System<T>& a)
{
    return {scalar(a.stress), scalar(a.load), value(a.kappa),
            value(a.cap),     value(a.minor), value(a.ratio)};
}

SG System<Jet> jets(const System<Real>& a)
{
    return {lift<Jet>(a.stress), lift<Jet>(a.load), a.kappa, a.cap, a.minor, a.ratio};
}

template <class T>
struct Evaluation {
    Spectrum<T> trial;
    Triple<T>   stress, f;
    T           kappa, cap, margin;
    bool        plastic;
};

template <class T>
SG Evaluation<T> evaluate(const System<T>& a, const Card& m, Triple<T> z, int branch, Real scale)
{
    const bool upper = branch == High || branch == OneHigh, low = branch == Low, tension = branch >= OneOpen;
    const T    b        = tension ? T(0) : z.z;
    const T    factor   = mean_factor(a.minor, b, m);
    const T    modulus  = a.ratio * m.eur * factor;
    const auto trial    = spectrum(a.stress + a.load.scaled(modulus));
    const T    shifted  = b + m.shift;
    const T    strength = m.strength * shifted;
    T          q = z.x - b, slip = 0;
    if (value(q) >= value(strength) || value(shear(q, b, m)) > value(a.kappa)) {
        const T peak = shear(strength, b, m);
        if (value(q) >= value(strength + scale * positive(peak - a.kappa))) q = strength;
        else {
            const T y = q + scale * a.kappa;
            const T h = Real(.9) * y / strength;
            const T k = scale / (m.eur * pressure(b, m));
            const T e = 1 - 2 * k;
            const T d = e + (m.g0 > 0 ? 2 * m.ratio : Real(1.1) * m.eur / m.e50) * k + h;
            q         = lower(strength, 2 * y / (d + root(positive(d * d - 4 * e * h))));
        }
        slip = positive((z.x - b - q) / scale);
    }
    const T         major = b + q;
    const T         mid   = upper ? major : ((low || branch == TwoOpen) ? b : z.y);
    const Triple<T> p{major, mid, b};
    const T         kappa    = higher(a.kappa, shear(q, b, m));
    T               dilation = 0;
    if (m.g0 > 0 && value(slip) > 0 && value(q) < value(strength)) {
        const T    u     = q / (q + 2 * shifted);
        const Real w     = m.sin_phi;
        const T    ratio = (3 - w) * (1 - u) / ((3 - u) * (1 - w));
        const T    slope = Real(.6) * (u / (3 - u) - w / (3 - w) * power(ratio, Real(1) / 15));
        dilation         = slope / root(1 + sq(slope));
    }
    const T   pc          = cap_radius(p, m);
    const T   growth      = positive(pc - a.cap);
    const T   volume      = m.g0 > 0 ? growth / (m.href * factor)
                                     : growth / (m.href * mean_factor(a.cap, higher(a.cap, pc), m));
    const T   d           = major - mid + m.alpha * (mid - b);
    const T   slope       = d / (sq(m.aspect) * ((major + mid + b) / 3 + m.shift));
    const T   cap         = volume * slope;
    const T   extension   = Real(.5) * (1 + dilation) * slip;
    const T   compression = Real(.5) * (1 - dilation) * slip;
    const Vec gradient    = upper ? Vec{m.alpha / 2, m.alpha / 2, -m.alpha}
                                  : ((low || branch == TwoOpen) ? Vec{1, -Real(.5), -Real(.5)}
                                                                : Vec{1, m.alpha - 1, -m.alpha});
    const Triple<T> plastic{volume / 3 + cap * gradient.x + compression,
                            volume / 3 + cap * gradient.y, volume / 3 + cap * gradient.z - extension};
    const Triple<T> residual{major - trial.p.x, mid - trial.p.y, b - trial.p.z};
    const T         shift = nu * (residual.x + residual.y + residual.z);
    Triple<T>       f;
    for (int i = 0; i < 3; ++i)
        f[i] = (1 + nu) * residual[i] - shift + modulus * plastic[i];
    T margin = 0;
    if (branch == TwoOpen) {
        margin = lower(f.y + f.z, f.y + modulus * cap * (m.alpha - Real(.5)));
        f.y    = z.y;
        f.z    = z.z;
    } else if (tension) {
        margin = f.z;
        f.z    = z.z;
    }
    if (low) {
        margin = modulus * (extension + (2 * m.alpha - 1) * cap) - (1 + nu) * (trial.p.y - trial.p.z);
        f.z = (f.y + f.z) / 2;
        f.y = z.y - z.z;
    } else if (upper) {
        const T free_gap =
            modulus * (compression + (2 - m.alpha) * cap) - (1 + nu) * (trial.p.x - trial.p.y);
        margin = tension ? lower(margin, free_gap) : free_gap;
        f.x    = (f.x + f.y) / 2;
        f.y    = z.y - z.x;
    }
    return {trial,
            p,
            f,
            kappa,
            higher(a.cap, pc),
            margin,
            value(slip) > 0 || value(growth) > 0 || tension};
}

SG Triple<Jet> independent(Vec v) { return {{v.x, {1, 0, 0}}, {v.y, {0, 1, 0}}, {v.z, {0, 0, 1}}}; }

SG Vec values(Triple<Jet> a) { return {a.x.v, a.y.v, a.z.v}; }

struct Inverse {
    Vec a, b, c;

    SG Vec solve(Vec v) const { return v.x * a + v.y * b + v.z * c; }
};

SG Inverse inverse(Triple<Jet> f)
{
    const Vec  x = f.x.d, y = f.y.d, z = f.z.d;
    const Vec  a = cross(y, z), b = cross(z, x), c = cross(x, y);
    const Real k = 1 / dot(x, a);
    return {k * a, k * b, k * c};
}

struct Solution {
    Vec     z;
    Inverse inv;
    Real    scale;
    int     branch;
    bool    plastic;
};

SG bool find_solution(const System<Real>& a, const Card& m, Solution& result)
{
    const Real scale = m.eur * a.ratio * pressure(a.minor, m);
    const Vec  trial = spectrum(a.stress + a.load.scaled(scale)).p;
    const Real magnitude =
        higher(Real(1), higher(largest(trial), largest({a.stress.x, a.stress.y, a.stress.z})));
    const Real tol   = (sizeof(Real) == 8 ? Real(1.e-12) : Real(1.5e-6)) * magnitude;
    const auto input = jets(a);
    for (int branch = Open; branch <= (m.g0 > 0 ? TwoOpen : High); ++branch) {
        if (branch >= OneOpen && m.shift == 0) break;
        const Real b = branch >= OneOpen ? 0 : positive(trial.z);
        Vec        z = {higher(b, trial.x), higher(b, trial.y), b};
        if (branch == High || branch == OneHigh) z.y = z.x;
        if (branch == Low || branch == TwoOpen) z.y = b;
        for (int k = 0; k < 24; ++k) {
            const auto point = evaluate(input, m, independent(z), branch, scale);
            const Vec  f     = values(point.f);
            const Real err   = largest(f);
            if (!std::isfinite(f.x + f.y + f.z)) break;
            if (err <= tol) {
                const Vec s = values(point.stress);
                if (s.z >= 0 && s.y + tol >= s.z && s.x + tol >= s.y && point.margin.v >= -tol) {
                    result = {z, inverse(point.f), scale, branch, point.plastic};
                    return true;
                }
                break;
            }
            const Vec delta    = inverse(point.f).solve(f);
            bool      improved = false;
            for (Real length = 1; length >= Real(1. / 256.); length *= Real(.5)) {
                Vec t = z - length * delta;
                if (branch >= OneOpen) t.z = 0;
                if (branch == TwoOpen) t.y = 0;
                if (t.z < 0 && t.z >= -tol) t.z = 0;
                if (t.z < 0 || t.x < t.z - tol || t.y < -m.shift) continue;
                const auto candidate = evaluate(a, m, t, branch, scale);
                if (largest(candidate.f) < err) {
                    z        = t;
                    improved = true;
                    break;
                }
            }
            if (!improved) break;
        }
    }
    if (m.g0 > 0) {
        const auto t =
            spectrum(a.stress + a.load.scaled(a.ratio * m.eur * mean_factor(a.minor, Real(0), m))).p;
        if ((m.shift == 0 && t.x + t.y + t.z <= 0) || (m.shift > 0 && t.x <= nu * (t.y + t.z))) {
            result = {{}, {}, scale, Released, true};
            return true;
        }
    }
    return false;
}

SG Triple<Jet> corrected(const System<Jet>& a, const Card& m, const Solution& sol)
{
    Triple<Jet> z = {sol.z.x, sol.z.y, sol.z.z};
    const auto  t = evaluate(a, m, z, sol.branch, sol.scale);
    for (int j = 0; j < 3; ++j) {
        const Vec col = sol.inv.solve({-t.f.x.d[j], -t.f.y.d[j], -t.f.z.d[j]});
        for (int i = 0; i < 3; ++i)
            z[i].d[j] = col[i];
    }
    return z;
}

SG Vec corrected(const System<Real>&, const Card&, const Solution& sol) { return sol.z; }

template <class T>
SG bool advance(State<T>& state, Tensor<T> strain, const Card& m, bool allow_split, Tensor<Real>& change)
{
    const Overlay<T> law     = overlay(state, strain, m);
    const auto       problem = system_for(state, strain, law);
    Solution         sol{};
    if (!find_solution(scalar(problem), m, sol)) return false;
    if (allow_split && law.refine && sol.plastic) return false;
    const auto h = scalar(law.h);
    if (m.g0 > 0 && !(h.z > -1 && h.x > -1 && (1 + h.x) * (1 + h.y) > h.s * h.s)) return false;
    if (sol.branch == Released) {
        change       = change + scalar(state.stress).scaled(-1);
        state.stress = {};
        state.minor  = 0;
    } else {
        const auto z = corrected(problem, m, sol);
        const auto p = evaluate(problem, m, z, sol.branch, sol.scale);
        if constexpr (sizeof(Real) == 4) {
            // Preserve the small stress change before rounding the large
            // in-situ stress. Include the plastic corrector in the trial frame.
            const auto k     = problem.ratio * m.eur * mean_factor(problem.minor, p.stress.z, m);
            auto       delta = problem.load.scaled(k);
            if (sol.plastic) {
                const auto t = p.trial.p;
                delta = delta + p.trial.restore({p.stress.x - t.x, p.stress.y - t.y, p.stress.z - t.z});
            }
            change       = change + scalar(delta);
            state.stress = state.stress + delta;
        } else state.stress = p.trial.restore(p.stress);
        state.kappa = p.kappa;
        state.cap   = p.cap;
        state.minor = p.stress.z;
    }
    state.history = law.h;
    state.minimum = law.minimum;
    return true;
}

// Largest differences between a full step and two half steps, relative to
// the same scales as HardeningSoilIntegrator::NeedsErrorControl in Kratos.
template <class T>
SG bool needs_split(const State<T>& old, const State<T>& coarse, const State<T>& fine, const Card& m)
{
    const auto size = [](const Tensor<Real>& t) { return higher(largest({t.x, t.y, t.z}), fabs(t.s)); };
    const auto a = scalar(old.stress), b = scalar(coarse.stress), c = scalar(fine.stress);
    const Real scale = higher(size(a), size(b)) + m.shift + floor_pressure;
    const Real shear = higher(value(coarse.kappa), scale / m.e50);
    const Real cap   = higher(scale, value(coarse.cap) + m.shift);
    const Real tol   = Real(1.e-3);
    return size(c + b.scaled(-1)) > tol * scale ||
           fabs(value(fine.kappa) - value(coarse.kappa)) > tol * shear ||
           fabs(value(fine.cap) - value(coarse.cap)) > tol * cap;
}

template <class T>
SG bool integrate(State<T>& state, Tensor<T> e, const Card& m, Tensor<Real>& change, int& level)
{
    change = {};
    if (value(e.x) == 0 && value(e.y) == 0 && value(e.s) == 0) {
        const auto law = overlay(state, e, m);
        state.stress = state.stress + elastic(e).scaled(law.stiffness * m.eur * pressure(state.minor, m));
        return true;
    }
    // Depth-first bisection without a per-thread stack of material states.
    constexpr int total = 1 << 12;
    const auto    start = state;
    int           pos = 0, len = total >> level;
    while (pos < total) {
        auto next = state;
        auto step = change;
        if (!advance(next, e.scaled(Real(len) / total), m, len > 1, step)) {
            if (len == 1) return false;
            len /= 2;
            continue;
        }
        if (len > total / 64) {
            auto       fine = state;
            auto       skip = change;
            const auto half = e.scaled(Real(len) / (2 * total));
            if (advance(fine, half, m, false, skip) && advance(fine, half, m, false, skip) &&
                needs_split(state, next, fine, m)) {
                // Restart at the finer level. Repeating the trial at the
                // stored level then gives the same result.
                len /= 2;
                while ((total >> level) > len) ++level;
                state  = start;
                change = {};
                pos    = 0;
                continue;
            }
        }
        state  = next;
        change = step;
        pos += len;
        len = lower(pos & -pos, total >> level);
    }
    return true;
}
} // namespace Section
