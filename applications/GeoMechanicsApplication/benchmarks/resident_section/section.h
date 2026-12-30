// Structured plane-strain Section A-A. Coordinates and vertical displacement
// point down. The seven stages follow the original Case C, round 1 study.
#pragma once
#include "return_map.h"

namespace Section
{
enum Phase { Begin, Reset, Correct, Linear, Search, Commit, Change, Done, Failed };

struct Controller {
#ifdef RESIDENT_GRAPH
    int evaluations;
#endif
    int  phase, stage, iteration, accepted, retries, corrections, fault, last_fault;
    Real fraction, goal, df, scale, norm, length, best_score, best_length, lock[4], predictor;
};

struct Record {
    Real fraction, norm, scale, base, applied, side, bar[4];
    int  steps, retries, corrections;
};

struct Element {
    Real inv_x, inv_z, area, storage;
    int  layer, first, retired;
};

struct Local {
    Real f[8], k[64];
};

struct Tangent {
    Real k[9];
};

struct Grid {
    int           div, nx, nz, wall_a, wall_b, toe, ndof, cells, nnz;
    Real          nominal;
    Card*         layers;
    Real *        x, *z, *u, *du, *test, *direction, *boundary, *release, *rhs, *values, *profile;
    int *         rows, *cols, *invalid;
    State<Real>*  states;
    Real *        excess, *accepted_force, *trial_force, *wall_delta, *volume_delta;
    Tensor<Real>* change;
    Element*      elements;
    Tangent*      tangent;
    Local*        locals;
    Controller*   control;
    Record*       stages;

    SG int node(int i, int j) const { return 2 * (i + j * nx); }

    SG int rot(int side, int j) const { return 2 * nx * nz + side * (toe + 1) + j; }

    SG int offset(int corner) const { return 2 * ((corner & 1) + nx * (corner >> 1)); }

    SG int strut(int i) const { return (1 + 3 * i) * div; }

    SG bool free_dof(int a) const
    {
        if (a >= 2 * nx * nz) {
            if constexpr (sizeof(Real) == 8) return control->stage >= 2;
            const int j = (a - 2 * nx * nz) % (toe + 1);
            return control->stage >= 2 && j > 0 && j < toe;
        }
        const int i = (a / 2) % nx, j = a / (2 * nx);
        if (j == nz - 1 || (!(a & 1) && (i == 0 || i == nx - 1))) return false;
        return i <= wall_a || i >= wall_b || j >= cut();
    }

    SG int cut() const
    {
        const int s = control->stage;
        return (s < 3 ? 0 : s == 7 ? 16 : 2 + (s - 3) * 3) * div;
    }

    SG State<Real>* state(bool trial) const
    {
        return states + 4 * cells * ((control->accepted & 1) ^ int(trial));
    }

    SG Real* pressure_buffer(bool trial) const
    {
        return excess + cells * ((control->accepted & 1) ^ int(trial));
    }

    SG Real current(int a) const { return u[a] + test[a]; }

    SG Real stiffness(int r) const { return (r == 3 ? Real(35.e6) : Real(22.4e6)) / Real(171); }

    SG Real compression(int r, bool trial) const
    {
        const int  a = node(wall_a, strut(r)), b = node(wall_b, strut(r));
        const Real dx = trial ? current(a) - current(b) : u[a] - u[b];
        return stiffness(r) * (dx - control->lock[r]);
    }
};

SG void initialize_element(const Grid& g, int i)
{
    const int   ix = i % (g.nx - 1), j = i / (g.nx - 1);
    const Real  dx = g.x[ix + 1] - g.x[ix], dz = g.z[j + 1] - g.z[j];
    const int   layer   = j < 13 * g.div ? 0 : (j < 20 * g.div ? 1 : (j < 24 * g.div ? 2 : 3));
    const auto& m       = g.layers[layer];
    const Real  gur     = m.eur / (2 * (1 + nu));
    const Real  storage = Real(2) * gur / 3 * (Real(149.5) - (1 + nu) / (1 - 2 * nu));
    int         retired = 8;
    if (ix >= g.wall_a && ix < g.wall_b) {
        const int n = g.div;
        retired     = j < 2 * n    ? 3
                      : j < 5 * n  ? 4
                      : j < 8 * n  ? 5
                      : j < 11 * n ? 6
                      : j < 16 * n ? 7
                                   : 8;
    }
    g.elements[i] = {1 / dx, 1 / dz, dx * dz / 4, storage, layer, g.node(ix, j), retired};
    for (int q = 0; q < 4; ++q) {
        const Real depth    = g.z[j] + Real(.5) * dz * (1 + Real((q & 2) ? 1 : -1) / sqrt(Real(3)));
        g.states[4 * i + q] = initial(m, depth, layer == 0);
    }
}

SG void prepare(const Grid& g, int i)
{
    auto& c = *g.control;
    if (c.phase == Begin && c.stage == 2) g.u[i] = 0;
    if (c.phase == Reset || c.phase == Begin) {
        // Only reuse the last accepted increment within the same stage.
        g.du[i] = c.phase == Reset && c.predictor > 0 ? c.predictor * g.du[i] : 0;
    }
    if (c.phase == Correct) g.du[i] += c.best_length * g.direction[i];
    if (c.phase == Begin && i == 0 && c.stage >= 4) {
        const int r = c.stage - 4;
        c.lock[r]   = g.u[g.node(g.wall_a, g.strut(r))] - g.u[g.node(g.wall_b, g.strut(r))];
    }
    g.test[i] = g.du[i] + ((c.phase == Linear || c.phase == Search) ? c.length * g.direction[i] : 0);
}

SG void gradient(const Element& e, int v, int q, Real& x, Real& y)
{
    const Real w = Real(1) / sqrt(Real(3));
    x            = ((v & 1) ? Real(.5) : Real(-.5)) * e.inv_x * (1 + ((v ^ q) & 2 ? -w : w));
    y            = ((v & 2) ? Real(.5) : Real(-.5)) * e.inv_z * (1 + ((v ^ q) & 1 ? -w : w));
}

template <bool WithTangent>
SG void point(const Grid& g, int i)
{
    const Element& e = g.elements[i / 4];
    // Bit 0 marks a failure. The rest is the bisection level of this load step.
    int level    = g.control->phase == Reset ? 0 : g.invalid[i] >> 1;
    g.invalid[i] = 0;
    if (e.retired <= g.control->stage) return;
    Real x = 0, y = 0, s = 0;
    for (int j = 0; j < 4; ++j) {
        Real a, b;
        gradient(e, j, i % 4, a, b);
        const int u = e.first + g.offset(j);
        x -= a * g.test[u];
        y -= b * g.test[u + 1];
        s -= b * g.test[u] + a * g.test[u + 1];
    }
    const auto  old  = g.state(false)[i];
    const Card& card = g.layers[e.layer];
    if constexpr (WithTangent) {
        State<Jet>  p      = lift<Jet>(old);
        Tensor<Jet> strain = {{x, {1, 0, 0}}, {y, {0, 1, 0}}, 0, {s / 2, {0, 0, Real(.5)}}};
        if (!integrate(p, strain, card, g.change[i], level)) {
            g.invalid[i] = 1 + 2 * level;
            return;
        }
        g.state(true)[i] = scalar(p);
        for (int j = 0; j < 3; ++j) {
            g.tangent[i].k[j]     = p.stress.x.d[j];
            g.tangent[i].k[j + 3] = p.stress.y.d[j];
            g.tangent[i].k[j + 6] = p.stress.s.d[j];
        }
    } else {
        State<Real> p = old;
        if (!integrate(p, Tensor<Real>{x, y, 0, s / 2}, card, g.change[i], level)) {
            g.invalid[i] = 1 + 2 * level;
            return;
        }
        g.state(true)[i] = p;
    }
    g.invalid[i] = 2 * level;
}

// Integrate the volume change from the current Newton correction. Reusing
// rounded trial displacements here can discard a small pore-pressure change.
// Opposite-face differences cancel rigid translation before scaling by 1/h.
SG Real incremental_volume(const Grid& g, int i)
{
    const auto& c = *g.control;
    Real& sum = g.volume_delta[i];
    if (c.phase == Reset) {
        sum = c.predictor > 0 ? c.predictor * sum : 0;
        return sum;
    }
    const auto& e = g.elements[i];
    const Real* d = g.direction + e.first;
    const int r = 2 * g.nx;
    const Real x = (d[2] - d[0]) + (d[r + 2] - d[r]);
    const Real z = (d[r + 1] - d[1]) + (d[r + 3] - d[3]);
    const Real correction = Real(.5) * (e.inv_x * x + e.inv_z * z);
    if (c.phase == Correct) {
        sum += c.best_length * correction;
        return sum;
    }
    return sum + c.length * correction;
}

template <bool WithTangent>
SG void element(const Grid& g, int i)
{
    const auto& e = g.elements[i];
    if (e.retired <= g.control->stage) return;
    auto&      a           = g.locals[i];
    const bool first       = g.control->phase == Begin;
    const bool incremental = sizeof(Real) == 4 && !first;
    const Real storage     = g.control->stage >= 2 ? e.storage : 0;
    Real       b[8], div = 0;
    for (int k = 0; k < 8; ++k) {
        const Real sign = ((k / 2) & (1 << (k % 2))) ? Real(.5) : Real(-.5);
        b[k]            = sign * ((k & 1) ? e.inv_z : e.inv_x);
        if constexpr (sizeof(Real) == 8)
            div += b[k] * g.test[e.first + g.offset(k / 2) + (k % 2)];
        a.f[k] = !incremental && (k % 2) ? -20 : 0;
    }
    if constexpr (sizeof(Real) == 4) {
        if (!first && g.control->stage >= 2) div = incremental_volume(g, i);
    }
    const Real pw              = g.pressure_buffer(false)[i] - storage * div;
    g.pressure_buffer(true)[i] = pw;
    bool invalid               = false;
    if (!first)
        for (int q = 0; q < 4; ++q)
            invalid |= (g.invalid[4 * i + q] & 1) != 0;
    if constexpr (WithTangent)
        for (int j = 0; j < 8; ++j)
            for (int k = 0; k < 8; ++k)
                a.k[8 * j + k] = 4 * storage * b[j] * b[k];
    if (invalid) return;
    const Real top = g.z[i / (g.nx - 1)];
    for (int q = 0; q < 4; ++q) {
        const int  ip    = 4 * i + q;
        const auto s     = incremental ? g.change[ip] : g.state(!first)[ip].stress;
        const Real depth = top + Real(.5) * (1 + Real(q & 2 ? 1 : -1) / sqrt(Real(3))) / e.inv_z;
        const Real water = incremental ? -storage * div : 10 * depth + pw;
        Real       dx[4], dz[4];
        for (int j = 0; j < 4; ++j) {
            gradient(e, j, q, dx[j], dz[j]);
            a.f[2 * j] -= dx[j] * (s.x + water) + dz[j] * s.s;
            a.f[2 * j + 1] -= dz[j] * (s.y + water) + dx[j] * s.s;
        }
        if constexpr (WithTangent) {
            const Real* d = g.tangent[ip].k;
            for (int k = 0; k < 8; ++k) {
                const int  r = k / 2;
                const Real u = (k & 1) ? dz[r] : dx[r], v = (k & 1) ? dx[r] : dz[r];
                const Real xx = d[k % 2] * u + d[2] * v;
                const Real zz = d[3 + k % 2] * u + d[5] * v;
                const Real xz = d[6 + k % 2] * u + d[8] * v;
                for (int j = 0; j < 4; ++j) {
                    a.k[16 * j + k] += dx[j] * xx + dz[j] * xz;
                    a.k[16 * j + 8 + k] += dz[j] * zz + dx[j] * xz;
                }
            }
        }
    }
}

SG void add(const Grid& g, int row, int col, Real value)
{
    if (!g.free_dof(col)) return;
    for (int k = g.rows[row]; k < g.rows[row + 1]; ++k)
        if (g.cols[k] == col) {
            g.values[k] += value;
            return;
        }
}

SG Real surface(const Grid& g, int col)
{
    Real load = 0;
    for (int k = 0; k < 2; ++k) {
        const int i = col - k;
        if (i < 0 || i >= g.nx - 1) continue;
        const Real q = g.control->stage > 1 && (i < g.wall_a || i >= g.wall_b) ? 10 : 0;
        const Real a = q + 57 * lower(Real(1), positive(-g.x[i] / 18));
        const Real b = q + 57 * lower(Real(1), positive(-g.x[i + 1] / 18));
        load += (g.x[i + 1] - g.x[i]) * (a + b + (k ? b : a)) / 6;
    }
    return load;
}

// In FP32 eliminate Euler–Bernoulli rotations using continuity at each joint.
// Unknowns in the rotation slots are now section moments divided by S.
// Equating the adjacent end slopes gives the same cubic elastic beam
// without cancellation between large terms proportional to EI/L^3.
// End moments are zero. Axial displacement is unchanged.
SG Real beam_entry(int r, int c, Real l)
{
    if (r >= 4 || c >= 4) return (r >= 4 && c >= 4) ? (r == c ? 1 : -1) * Real(26.5e6) / l : 0;
    // FP64 retains the original displacement and rotation formulation.
    if constexpr (sizeof(Real) == 8) {
        const Real k = Real(2.48e6) / (l * l * l);
        if ((r & 1) && (c & 1)) return k * l * l * (r == c ? 4 : 2);
        if ((r & 1) || (c & 1)) return k * l * ((r & 1 ? c : r) == 0 ? 6 : -6);
        return k * (r == c ? 12 : -12);
    }
    constexpr Real scale = Real(100000);
    if ((r & 1) && (c & 1)) return -scale * scale * l * (r == c ? 2 : 1) / Real(6 * 2.48e6);
    if ((r & 1) || (c & 1)) return ((r / 2) == (c / 2) ? -scale : scale) / l;
    return 0;
}

template <bool WithTangent>
SG void assemble(const Grid& g, int i)
{
    const bool freed     = g.free_dof(i);
    const bool rotation  = i >= 2 * g.nx * g.nz;
    const int  index     = i - 2 * g.nx * g.nz;
    const int  col       = rotation ? (index <= g.toe ? g.wall_a : g.wall_b) : (i / 2) % g.nx;
    const int  row       = rotation ? index % (g.toe + 1) : i / (2 * g.nx);
    const int  component = rotation ? 2 : i % 2;
    const bool update    = WithTangent && freed;
    if constexpr (WithTangent) {
        for (int k = g.rows[i]; k < g.rows[i + 1]; ++k)
            g.values[k] = (!freed && g.cols[k] == i) ? 1 : 0;
    }
    // In single precision form the change about the accepted state.
    // Rebuild the full residual on every change of active set.
    const bool incremental = sizeof(Real) == 4 && g.control->phase != Begin;
    Real f = incremental ? g.accepted_force[i] : ((component == 1 && row == 0) ? -surface(g, col) : 0);
    if (!rotation) {
        for (int v = 0; v < 4; ++v) {
            const int x = col - (v & 1), z = row - (v >> 1);
            if (x < 0 || z < 0 || x >= g.nx - 1 || z >= g.nz - 1) continue;
            const int   e = x + z * (g.nx - 1);
            const auto& c = g.elements[e];
            if (c.retired <= g.control->stage) continue;
            const auto& local = g.locals[e];
            const int   j     = 2 * v + component;
            f += c.area * local.f[j];
            if (update)
                for (int k = 0; k < 8; ++k)
                    add(g, i, c.first + g.offset(k / 2) + k % 2, c.area * local.k[8 * j + k]);
        }
    }
    if (g.control->stage >= 2 && (col == g.wall_a || col == g.wall_b) && row <= g.toe) {
        const int side = col == g.wall_b ? 1 : 0;
        Real wall_force = 0;
        for (int v = 0; v < 2; ++v) {
            const int j = row - v;
            if (j < 0 || j >= g.toe) continue;
            const int a = g.node(col, j), b = g.node(col, j + 1);
            const int dofs[6] = {a, g.rot(side, j), b, g.rot(side, j + 1), a + 1, b + 1};
            const int r       = component == 1 ? 4 + v : 2 * v + (component == 2);
            const Real length = g.z[j + 1] - g.z[j];
            if constexpr (sizeof(Real) == 4) {
                // Compute force changes from the correction itself. Multiplying
                // the accumulated translations by EA/L first loses small
                // corrections in rigid body motion on fine wall meshes.
                const Real* d = incremental ? g.direction : g.u;
                if (g.control->phase != Reset) {
                    if (r >= 4) {
                        wall_force += beam_entry(r, 4, length) * (d[a + 1] - d[b + 1]);
                    } else if (r & 1) {
                        wall_force += beam_entry(r, 0, length) * (d[a] - d[b])
                                    + beam_entry(r, 1, length) * d[dofs[1]]
                                    + beam_entry(r, 3, length) * d[dofs[3]];
                    } else {
                        wall_force += beam_entry(r, 1, length) * (d[dofs[1]] - d[dofs[3]]);
                    }
                }
            }
            for (int k = 0; k < 6; ++k) {
                const Real s = beam_entry(r, k, length);
                if constexpr (sizeof(Real) == 8) f += s * g.current(dofs[k]);
                if (update) add(g, i, dofs[k], s);
            }
        }
        if constexpr (sizeof(Real) == 4) {
            const auto& c = *g.control;
            Real& delta = g.wall_delta[3 * (side * (g.toe + 1) + row) + component];
            if (c.phase == Reset) delta = c.predictor > 0 ? c.predictor * delta : 0;
            if (c.phase == Correct) delta += c.best_length * wall_force;
            if (c.phase == Linear || c.phase == Search) f += delta + c.length * wall_force;
            else f += incremental ? delta : wall_force;
        }
        if (component == 0)
            for (int r = 0; r < g.control->stage - 3; ++r) {
                if (row != g.strut(r)) continue;
                const Real delta = g.test[g.node(g.wall_a, row)] - g.test[g.node(g.wall_b, row)];
                f += (side ? -1 : 1) * (incremental ? g.stiffness(r) * delta : g.compression(r, true));
                if (update) {
                    add(g, i, i, g.stiffness(r));
                    add(g, i, g.node(side ? g.wall_a : g.wall_b, row), -g.stiffness(r));
                }
            }
    }
    if (g.control->phase == Begin) {
        g.release[i]        = freed ? f : 0;
        g.accepted_force[i] = f;
    }
    g.trial_force[i] = f;
    const Real ext   = g.control->phase == Begin ? 0 : (1 - g.control->goal) * g.release[i];
    g.rhs[i]         = freed ? ext - f : 0;
    if (!rotation && component == 1 && row == g.nz - 1) g.boundary[i] = -f;
    if (!rotation && component == 0 && !freed) g.boundary[i] = f;
}
} // namespace Section
