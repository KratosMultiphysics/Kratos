#pragma once
#include "section.h"

namespace Section
{
SG void begin(const Grid& g, int)
{
    auto& c = *g.control;
    c.phase = Begin;
    c.stage = 1;
}

SG void retry(const Grid& g, int reason)
{
    auto& c = *g.control;
    ++c.retries;
    c.predictor = 0;
    c.last_fault = reason;
    c.df *= Real(.5);
    c.goal      = lower(Real(1), c.fraction + c.df);
    c.iteration = 0;
    c.phase     = c.df < Real(1. / 131072.) ? Failed : Reset;
}

SG void decide(const Grid& g, Vec sums, int failure)
{
    auto&      c    = *g.control;
    const Real norm = sqrt(sums.x);
    if (c.phase == Begin) {
        c.predictor = 0;
        c.scale     = higher(Real(1), norm);
        c.fraction  = 0;
        c.df        = g.nominal;
        c.goal      = c.df;
        c.iteration = 0;
        c.phase     = Reset;
        return;
    }
    if (!std::isfinite(norm)) failure = -1;
    if (failure) c.fault = failure;
    if (c.phase == Linear || c.phase == Search) {
        if (!failure && norm < c.best_score) {
            c.best_score  = norm;
            c.best_length = c.length;
        }
        if ((!failure && norm < Real(.8) * c.norm) || c.length <= Real(1. / 256.)) {
            if (c.best_length == 0 || (c.best_score >= Real(1.1) * c.norm && c.iteration > 8) || ++c.iteration >= 50)
                retry(g, c.best_length == 0 ? 1 : 2);
            else c.phase = Correct;
        } else {
            c.length *= Real(.5);
            c.phase = Search;
        }
        return;
    }
    if (failure) {
        retry(g, 1);
        return;
    }
    c.norm              = norm;
    const Real fraction = lower(Real(.00015), Real(.005) * (c.goal - c.fraction));
    const Real tol = sizeof(Real) == 8 ? Real(1.e-7) * c.scale : higher(Real(.001), fraction * c.scale);
    if (norm > tol) {
        c.length      = 1;
        c.best_score  = Real(1e30);
        c.best_length = 0;
        ++c.corrections;
        c.phase = Linear;
        return;
    }
    // Extrapolate the next FP32 screening increment on the same load
    // segment. Always test equilibrium and the material validity checks.
    const Real accepted_step = c.goal - c.fraction;
    ++c.accepted;
    c.fraction  = c.goal;
    c.iteration = 0;
    c.df        = lower(g.nominal, Real(1.5) * c.df);
    c.goal      = lower(Real(1), c.fraction + c.df);
    c.phase     = c.fraction == 1 ? Change : Commit;
    if constexpr (sizeof(Real) == 4)
        c.predictor = (c.goal - c.fraction) / accepted_step;
    if (c.phase == Change) {
        auto& r    = g.stages[c.stage - 1];
        r.fraction = c.fraction;
        r.norm     = norm;
        r.scale    = c.scale;
        r.base     = sums.y;
        r.applied = Real(249000) + Real(57 * 56.5) + (c.stage >= 2 ? 1310 : 0) - Real(380) * g.z[g.cut()];
        r.side = sums.z;
        for (int i = 0; i < 4; ++i)
            r.bar[i] = c.stage >= 4 + i ? g.compression(i, true) : 0;
        r.steps                  = c.accepted;
        r.retries                = c.retries;
        r.corrections            = c.corrections;
        const Real balance_limit = (sizeof(Real) == 8 ? Real(1e-6) : Real(.0001)) * r.applied;
        if (fabs(r.applied - r.base) > balance_limit || fabs(r.side) > balance_limit) {
            c.phase      = Failed;
            c.last_fault = 3;
        }
    }
}

SG Vec accumulate(const Grid& g, int start, int stride, int& failure)
{
    Vec sum{};
    for (int i = start; i < g.ndof; i += stride) {
        sum.x += sq(g.rhs[i]);
        if (i < 2 * g.nx * g.nz && !g.free_dof(i)) {
            if (i % 2 == 0) sum.z += g.boundary[i];
            else if (i >= 2 * g.nx * (g.nz - 1)) sum.y += g.boundary[i];
        }
    }
    if (g.control->phase != Begin)
        for (int i = start; i < 4 * g.cells; i += stride)
            if (g.invalid[i] & 1) failure = i + 1;
    return sum;
}

SG void commit(const Grid& g, int i)
{
    g.u[i] += g.du[i];
    g.accepted_force[i] = g.trial_force[i];
}

SG void record_wall(const Grid& g, int i)
{
    const int n = g.toe + 1, side = i / n;
    const int a      = g.node(side ? g.wall_b : g.wall_a, i % n);
    const int j      = 4 * (g.control->stage - 1) * n + 2 * i;
    g.profile[j]     = (side ? -1000 : 1000) * g.u[a];
    g.profile[j + 1] = 1000 * g.u[a + 1];
}

SG void next_phase(const Grid& g, int)
{
    auto& c = *g.control;
    if (c.phase == Change) {
        if (c.stage == 7) c.phase = Done;
        else {
            ++c.stage;
            c.phase = Begin;
        }
    } else c.phase = Reset;
}
} // namespace Section
