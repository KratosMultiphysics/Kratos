// Compression-positive Hardening Soil point update for the drained Texas card.
// See custom_constitutive/hardening_soil/README.md. Shear order is yz, xz, xy.
// The caller supplies engineering shear strain. Stress uses physical shear.
#ifndef __METAL_VERSION__
#pragma once
#endif

#if defined(__METAL_VERSION__)
#define FUNC inline
#define LOCAL thread
#define PARAM constant
#define BUFFER device
#elif defined(__CUDACC__)
#define FUNC __device__ inline
#define LOCAL
#define PARAM const
#define BUFFER
#else
#define FUNC inline
#define LOCAL
#define PARAM const
#define BUFFER
#endif

#ifdef FP64
#define LOCAL_TOL 2.0e-12
#define EPS 2.220446049250313e-16
#else
#define LOCAL_TOL 1.8e-6f
#define EPS 1.1920928955078125e-7f
#endif

struct Vec {
    Real x, y, z;
};

struct Frame {
    Vec x, y, z;
}; // columns

struct Tensor {
    Vec d, o;
};

struct History {
    Tensor stress;
    Real   gamma, cap, minor;
};

FUNC Real high(Real a, Real b) { return a > b ? a : b; }

FUNC Real low(Real a, Real b) { return a < b ? a : b; }

FUNC Real square(Real x) { return x * x; }

FUNC Vec uniform_vec(Real x) { return {x, x, x}; }

FUNC Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }

FUNC Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }

FUNC Vec operator*(Real s, Vec a) { return {s * a.x, s * a.y, s * a.z}; }

FUNC Real inner(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

FUNC Vec cross3(Vec a, Vec b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

FUNC Real sum3(Vec a) { return a.x + a.y + a.z; }

FUNC Real largest(Vec a) { return high(fabs(a.x), high(fabs(a.y), fabs(a.z))); }

FUNC Vec mul(Frame a, Vec b) { return b.x * a.x + b.y * a.y + b.z * a.z; }

FUNC Frame transpose3(Frame a)
{
    return {{a.x.x, a.y.x, a.z.x}, {a.x.y, a.y.y, a.z.y}, {a.x.z, a.y.z, a.z.z}};
}

FUNC Vec mul_sym(Tensor a, Vec v)
{
    return {a.d.x * v.x + a.o.z * v.y + a.o.y * v.z, a.o.z * v.x + a.d.y * v.y + a.o.x * v.z,
            a.o.y * v.x + a.o.x * v.y + a.d.z * v.z};
}

FUNC Tensor rotate(Tensor a, Frame axes)
{
    const Vec x = mul_sym(a, axes.x), y = mul_sym(a, axes.y), z = mul_sym(a, axes.z);
    return {{inner(x, axes.x), inner(y, axes.y), inner(z, axes.z)},
            {inner(y, axes.z), inner(x, axes.z), inner(x, axes.y)}};
}

FUNC Tensor add_scaled(Tensor a, Real s, Tensor b) { return {a.d + s * b.d, a.o + s * b.o}; }

FUNC Vec normal_elasticity(Vec strain, Real nu)
{
    return (1 / (1 + nu)) * (strain + uniform_vec(nu / (1 - 2 * nu) * sum3(strain)));
}

FUNC Tensor elastic(Tensor strain, Real nu)
{
    return {normal_elasticity(strain.d, nu), (Real(0.5) / (1 + nu)) * strain.o};
}

FUNC Frame inverse3(Frame j)
{
    const Vec  a = cross3(j.y, j.z), b = cross3(j.z, j.x), c = cross3(j.x, j.y);
    const Real scale = 1 / inner(j.x, a);
    return transpose3({scale * a, scale * b, scale * c});
}

// A plane rotation on a symmetric tensor, with matching basis columns.
FUNC void plane_rotation(
    LOCAL Real& a, LOCAL Real& b, LOCAL Real& ab, LOCAL Real& ac, LOCAL Real& bc, LOCAL Vec& x, LOCAL Vec& y)
{
    const Real diff    = (b - a) * Real(0.5);
    const Real tangent = ab / (diff + copysign(sqrt(diff * diff + ab * ab), diff));
    const Real co = 1 / sqrt(1 + tangent * tangent), si = co * tangent;
    a -= tangent * ab;
    b += tangent * ab;
    ab              = 0;
    const Real temp = co * ac - si * bc;
    bc              = si * ac + co * bc;
    ac              = temp;
    const Vec old   = x;
    x               = co * x - si * y;
    y               = si * old + co * y;
}

FUNC void order_pair(LOCAL Real& a, LOCAL Real& b, LOCAL Vec& x, LOCAL Vec& y)
{
    if (a < b) {
        const Real v  = a;
        a             = b;
        b             = v;
        const Vec old = x;
        x             = y;
        y             = old;
    }
}

FUNC Vec diagonalize(Tensor a, LOCAL Frame& axes)
{
    axes           = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const Real tol = EPS * high(largest(a.d), largest(a.o)) * Real(0.25);
    for (int k = 0; k < 14; ++k) {
        const Real xy = fabs(a.o.z), xz = fabs(a.o.y), yz = fabs(a.o.x);
        if (high(xy, high(xz, yz)) <= tol) break;
        if (xy >= xz && xy >= yz) plane_rotation(a.d.x, a.d.y, a.o.z, a.o.y, a.o.x, axes.x, axes.y);
        else if (xz >= yz) plane_rotation(a.d.x, a.d.z, a.o.y, a.o.z, a.o.x, axes.x, axes.z);
        else plane_rotation(a.d.y, a.d.z, a.o.x, a.o.z, a.o.y, axes.y, axes.z);
    }
    order_pair(a.d.x, a.d.y, axes.x, axes.y);
    order_pair(a.d.y, a.d.z, axes.y, axes.z);
    order_pair(a.d.x, a.d.y, axes.x, axes.y);
    return a.d;
}

FUNC Real pressure_factor(Real b, PARAM Sand& m)
{
    return sqrt((high(b, m.pmin) + m.shift) / (m.pref + m.shift));
}

// For m = 1/2, integration of compliance gives the arithmetic mean of the
// endpoint moduli above the stiffness floor. Split intervals crossing it.
FUNC Real mean_stiffness(Real b0, Real b, PARAM Sand& m, LOCAL Real& derivative)
{
    const Real f0 = pressure_factor(b0, m), f = pressure_factor(b, m);
    const Real a = low(b0, b), h = high(b0, b);
    if (a >= m.pmin) {
        derivative = Real(0.25) * m.eur * f / (b + m.shift);
        return Real(0.5) * m.eur * (f0 + f);
    }
    if (h <= m.pmin) {
        derivative = 0;
        return m.eur * f;
    }
    const Real length = h - a;
    const Real mean   = m.eur * length / ((m.pmin - a) / low(f0, f) + 2 * (h - m.pmin) / (f0 + f));
    derivative        = mean * (1 - mean / (m.eur * f)) / (b - b0);
    return mean;
}

FUNC Real shear_history(Real q, Real b, PARAM Sand& m)
{
    const Real d = 1 - m.failure * q / (m.strength * (b + m.shift));
    return q * ((2 - m.failure) / (d * m.e50) - 2 / m.eur) / pressure_factor(b, m);
}

FUNC Real cap_radius(Vec s, PARAM Sand& m)
{
    return sqrt(square(sum3(s) / 3 + m.shift) + m.inv_m2 * square(s.x - s.y + m.alpha * (s.y - s.z)));
}

struct ReturnPoint {
    Frame axes, jac, ds;
    Vec   trial, stress, plastic, residual;
    Real  modulus, slope, gamma, cap;
    int   edge;
};

// z.x = major + kappa * slip. Invert the hyperbola analytically so the
// elastic, shear-hardening and peak branches use three unknowns throughout.
FUNC ReturnPoint evaluate_point(History old, Tensor load, PARAM Sand& m, Vec z, int edge, Real kappa)
{
    ReturnPoint r;
    r.edge       = edge;
    const Real b = z.z, shifted = b + m.shift, limit = m.strength * shifted;
    r.modulus          = mean_stiffness(old.minor, b, m, r.slope);
    r.trial            = diagonalize(add_scaled(old.stress, r.modulus, load), r.axes);
    const Vec  loading = rotate(load, r.axes).d;
    const Real factor  = pressure_factor(b, m);
    const Real c1 = (2 - m.failure) / (factor * m.e50), c2 = 2 / (factor * m.eur);
    Real       q = z.x - b, slip = 0, dqdx = 1, da_db = 0;
    r.gamma = old.gamma;
    if (q >= limit || q * (c1 / (1 - m.failure * q / limit) - c2) > old.gamma) {
        const Real peak = limit * (c1 / (1 - m.failure) - c2);
        if (q >= limit + kappa * high(0, peak - old.gamma)) {
            q       = limit;
            dqdx    = 0;
            da_db   = 1 + m.strength;
            r.gamma = high(old.gamma, peak);
        } else {
            const Real y = q + kappa * old.gamma, h = m.failure * y / limit;
            const Real a = 1 - kappa * c2, d = a + kappa * c1 + h;
            q              = low(limit, 2 * y / (d + sqrt(high(0, d * d - 4 * a * h))));
            const Real den = 1 - m.failure * q / limit;
            const Real B   = q * (c1 / den - c2);
            const Real Bq  = c1 / (den * den) - c2;
            const Real Bb  = (((b > m.pmin ? Real(0.5) : Real(1)) * B - q * Bq) / shifted) - Bq;
            dqdx           = 1 / (1 + kappa * Bq);
            da_db          = -kappa * Bb * dqdx;
            r.gamma        = high(old.gamma, B);
        }
        slip = high(0, (z.x - b - q) / kappa);
    }
    const Real major = b + q;
    r.stress         = {major, edge == 1 ? major : (edge == 2 ? b : z.y), b};
    r.ds             = {{dqdx, edge == 1 ? dqdx : Real(0), 0},
                        {0, edge == 0 ? Real(1) : Real(0), 0},
                        {da_db, edge == 1 ? da_db : (edge == 2 ? Real(1) : Real(0)), 1}};
    const Real u     = q / (q + 2 * shifted);
    const Real dil   = high(0, (u - m.critical) / (1 - u * m.critical));
    const Real dd =
        dil > 0 ? (1 - square(m.critical)) / (square(1 - u * m.critical) * (q + 2 * shifted)) : 0;
    const Vec  flow     = {Real(0.5) * (1 - dil), 0, -Real(0.5) * (1 + dil)};
    const Real p        = sum3(r.stress) / 3 + m.shift;
    const Vec  grad     = {1, m.alpha - 1, -m.alpha};
    const Real Q        = inner(grad, r.stress);
    const Real pc       = sqrt(p * p + m.inv_m2 * Q * Q);
    const Real slope    = m.inv_m2 * Q / p;
    const Vec  normal   = uniform_vec(Real(1) / 3) + slope * grad;
    r.cap               = high(old.cap, pc);
    const Real sqrt_ref = sqrt(m.pref + m.shift);
    const Real volume = 2 * sqrt_ref * (r.cap - old.cap) / (m.href * (sqrt(r.cap) + sqrt(old.cap)));
    r.plastic         = normal_elasticity(slip * flow + volume * normal, m.nu);
    const Vec residual = r.stress - r.trial + r.modulus * r.plastic;
    r.residual         = residual;
    if (edge == 1) r.residual = {Real(0.5) * (residual.x + residual.y), z.y - z.x, residual.z};
    if (edge == 2) r.residual = {residual.x, z.y - z.z, Real(0.5) * (residual.y + residual.z)};
    for (int j = 0; j < 3; ++j) {
        const Vec  ds    = j == 0 ? r.ds.x : (j == 1 ? r.ds.y : r.ds.z);
        const Real dslip = ((j == 0 ? 1 : 0) - ds.x) / kappa;
        const Real ddil  = dd * ((1 - u) * ds.x - (1 + u) * ds.z);
        const Real dv = pc > old.cap ? sqrt_ref * p * inner(normal, ds) / (m.href * pc * sqrt(pc)) : 0;
        const Real dslope = (m.inv_m2 * inner(grad, ds) - slope * sum3(ds) / 3) / p;
        const Vec  dh     = dslip * flow - (Real(0.5) * slip * ddil) * Vec{1, 0, 1} + dv * normal +
                            (volume * dslope) * grad;
        Vec        col    = ds + r.modulus * normal_elasticity(dh, m.nu);
        if (j == 2) col = col + r.slope * (r.plastic - loading);
        if (edge == 1) col = {Real(0.5) * (col.x + col.y), Real(j == 1) - Real(j == 0), col.z};
        if (edge == 2) col = {col.x, Real(j == 1) - Real(j == 2), Real(0.5) * (col.y + col.z)};
        if (j == 0) r.jac.x = col;
        if (j == 1) r.jac.y = col;
        if (j == 2) r.jac.z = col;
    }
    return r;
}

FUNC bool valid_return(LOCAL const ReturnPoint& r, Real tol)
{
    if (!(r.stress.z >= 0 && r.stress.x + tol >= r.stress.y && r.stress.y + tol >= r.stress.z))
        return false;
    // The omitted stress difference on a tied edge must be attainable by
    // a nonnegative partition of the shear and cap flows.
    if (r.edge == 1 && r.trial.x - r.trial.y > r.modulus * (r.plastic.x - r.plastic.y) + tol)
        return false;
    if (r.edge == 2 && r.trial.y - r.trial.z > r.modulus * (r.plastic.y - r.plastic.z) + tol)
        return false;
    return true;
}

FUNC bool solve_point(History old, Tensor load, PARAM Sand& m, LOCAL ReturnPoint& r)
{
    const Real kappa = m.eur * pressure_factor(old.minor, m);
    Frame      axes;
    const Vec  trial = diagonalize(add_scaled(old.stress, kappa, load), axes);
    const Real scale = high(high(largest(old.stress.d), largest(trial)), m.pmin);
    const Real tol   = LOCAL_TOL * scale;
    const Real start = high(0, trial.z);
    const Vec  seed  = {high(start, trial.x), high(start, trial.y), start};
    // Open sector, lower edge, upper edge. The second seed starts near
    // the incoming state when a low-pressure predictor crosses the floor.
    for (int branch = 0; branch < 6; ++branch) {
        const int edge = (branch % 3 == 0) ? 0 : ((branch % 3 == 1) ? 2 : 1);
        Vec       z    = seed;
        if (branch >= 3) {
            z.z = old.minor;
            z.x = high(seed.x, z.z);
            z.y = high(seed.y, z.z);
        }
        if (edge != 0) z.y = edge == 1 ? z.x : z.z;
        r = evaluate_point(old, load, m, z, edge, kappa);
        for (int iter = 0; iter < 25; ++iter) {
            const Real err = largest(r.residual);
            if (err <= tol && isfinite(sum3(r.residual))) {
                if (valid_return(r, tol)) return true;
                break;
            }
            const Vec delta    = mul(inverse3(r.jac), r.residual);
            bool      improved = false;
            Real      alpha    = 1;
            for (int back = 0; back < 9; ++back) {
                const Vec next = z - alpha * delta;
                if (next.z > -Real(0.95) * m.shift && next.x >= next.z && next.y > -m.shift) {
                    const ReturnPoint candidate = evaluate_point(old, load, m, next, edge, kappa);
                    if (largest(candidate.residual) < err) {
                        z        = next;
                        r        = candidate;
                        improved = true;
                        break;
                    }
                }
                alpha *= Real(0.5);
            }
            if (!improved) break;
        }
    }
    return false;
}

FUNC Vec projected(Vec v, int edge)
{
    if (edge == 1) v.x = v.y = Real(0.5) * (v.x + v.y);
    if (edge == 2) v.y = v.z = Real(0.5) * (v.y + v.z);
    return v;
}

FUNC Real spectral_ratio(Real gap, Real returned, Real tol, bool tied)
{
    if (tied) return 0;
    return gap > tol ? returned / gap : 1;
}

// Implicit derivative of the same local solve, including the rotating axes.
FUNC Tensor tangent_column(LOCAL const ReturnPoint& r, Frame inv, Tensor load, Tensor basis)
{
    const Tensor d   = rotate(basis, r.axes);
    Vec          rhs = r.modulus * projected(d.d, r.edge);
    if (r.edge) rhs.y = 0;
    const Vec  dz = mul(inv, rhs);
    const Vec  ds = mul(r.ds, dz);
    const Vec  t = r.trial, s = r.stress;
    const Vec  off     = r.modulus * d.o + (r.slope * dz.z) * load.o;
    const Real tol     = 8 * EPS * largest(t);
    const Vec  rotated = {off.x * spectral_ratio(t.y - t.z, s.y - s.z, tol, r.edge == 2),
                          off.y * spectral_ratio(t.x - t.z, s.x - s.z, tol, false),
                          off.z * spectral_ratio(t.x - t.y, s.x - s.y, tol, r.edge == 1)};
    return rotate({ds, rotated}, transpose3(r.axes));
}
