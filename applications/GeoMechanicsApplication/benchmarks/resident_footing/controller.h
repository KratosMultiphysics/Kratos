// The device is the only writer of the nonlinear state machine.
// One ticket can evaluate a Newton trial and issue a block of linear iterations.
// Long solves resume in place. CUDA conditional graphs can run the whole sequence.
#ifndef __METAL_VERSION__
#pragma once
#endif

FUNC int slot_for(BUFFER const Real* a, int even, int odd)
{
    return (int(a[StepCount]) & 1) ? odd : even;
}

FUNC Real phase_end(int phase) { return phase == Grade ? 4 : (phase == Excavate ? 8 : 16); }

KERNEL(begin_case)
{
    INDEX;
    BUFFER Real* row    = a + c.records;
    row[Phase]          = K0;
    row[StagePosition]  = 1;
    row[StepLength]     = 1;
    row[CentrePressure] = a[c.accepted + 2 * c.points + 4];
    row[CentreLateral]  = a[c.accepted + 4];
    a[Stage]            = c.grading > 0 ? Grade : Excavate;
    a[LinearStatus]     = 1;
    a[Dt]               = 1;
    a[Action]           = Predict;
}

FUNC void retry_step(BUFFER Real* a, PARAM Layout& c, int reason)
{
    a[LinearStatus] = 1;
    a[Dt] *= Real(0.5);
    a[Cuts] += 1;
    a[Retries] += 1;
    a[StepNewton]      = 0;
    const Real minimum = Real(0.001) * (a[Stage] == Load ? c.step : Real(1));
    if (a[Cuts] > 10 || a[Dt] < minimum) {
        a[ErrorCode] = Real(reason);
        a[Action]    = Aborted;
    } else {
        // Neither material history nor nodal buffers swap on a failed trial.
        a[Action] = Predict;
    }
}

FUNC void equilibrium_decision(BUFFER Real* a, PARAM Layout& c, Vec totals, int failure)
{
    a[Residual2] = totals.x;
    a[Reaction]  = totals.y;
    a[Support]   = totals.z;
    a[Invalid]   = Real(failure);
    if (failure || !isfinite(sum3(totals))) {
        retry_step(a, c, 1);
        return;
    }
    if (a[Action] == Predict) a[InitialNorm2] = totals.x;
#ifdef FP64
    const Real target = high(1.e-16, a[InitialNorm2] * square(1.e-7));
#else
    const Real target = high(square(0.0002f), a[InitialNorm2] * square(0.00015f));
#endif
    if (totals.x > target) {
        if (a[StepNewton] >= 25) {
            retry_step(a, c, 2);
            return;
        }
        a[StepNewton] += 1;
        a[NewtonCount] += 1;
        a[Action] = Assemble;
        return;
    }
    if (a[StepCount] >= c.capacity) {
        a[Action]    = Aborted;
        a[ErrorCode] = 4;
        return;
    }

    const int  stage = int(a[Stage]);
    const int  index = int(a[Station]);
    const Real goal  = stage == Load ? a[c.stations + index] : floor(a[Position]) + 1;
    Real       time  = a[Position] + a[Dt];
    if (time >= goal - 4 * EPS * high(1, goal)) time = goal;
    if (stage == Load && index == 0) a[Datum] = totals.y;

    // Reaction and support are changes from the equilibrated K0 column.
    // Only loading-stage rows have a jack load. Positive displacement is down.
    const int    trial   = slot_for(a, c.trial, c.accepted);
    BUFFER Real* row     = a + c.records + (int(a[StepCount]) + 1) * RecordSize;
    row[Phase]           = a[Stage];
    row[StagePosition]   = time;
    row[LoadValue]       = stage == Load ? 4 * (totals.y - a[Datum]) : 0;
    row[Imbalance]       = stage == Load ? 4 * (totals.z + c.total_area * c.grading -
                                                c.bed_area * (c.concrete - c.cover) - totals.y)
                                         : 0;
    row[NormValue]       = sqrt(totals.x);
    row[Updates]         = a[StepNewton];
    row[IterationsSoFar] = a[KrylovCount];
    row[TotalCuts]       = a[Retries];
    // Kratos numbers the bottom face first. Our z axis points down.
    row[CentrePressure] = a[trial + 2 * c.points + 4];
    row[CentreLateral]  = a[trial + 4];
    row[StepLength]     = a[Dt];

    // StepCount parity flips all accepted/trial roles together.
    a[StepCount] += 1;
    a[Action]       = Predict;
    a[LastDt]       = a[Dt];
    const Real next = a[Dt] * (a[StepNewton] < 7 ? 2 : 1);
    a[StepNewton]   = 0;
    a[Cuts]         = 0;
    a[Position]     = time;
    if (stage == Load) {
        if (time == goal) a[Station] += 1;
        if (a[Station] >= c.station_count) {
            a[Action] = Finished;
            return;
        }
        const Real remaining = a[c.stations + int(a[Station])] - time;
        a[Dt]                = index == 0 ? remaining : low(next, remaining);
    } else if (time >= phase_end(stage)) {
        a[Stage] += 1;
        a[Position] = 0;
        a[Dt]       = stage == Place ? 0 : 1;
    } else {
        a[Dt] = low(next, floor(time) + 1 - time);
    }
}

FUNC void linear_decision(BUFFER Real* a, PARAM Layout& c, int mode, Vec totals)
{
    if (mode == InitialNorm) {
        a[Rho]             = totals.x;
        a[LinearResidual2] = totals.x;
        a[Target2]         = totals.x * square(c.tolerance);
        a[Iterations]      = 0;
        a[LinearStatus]    = 0;
        a[Action]          = Iterate;
        if (!(totals.x > 0 && isfinite(totals.x))) retry_step(a, c, 3);
    } else if (mode == Projection) {
        a[Alpha] = a[Rho] / totals.x;
        if (!isfinite(a[Alpha])) retry_step(a, c, 3);
    } else if (mode == MinimalResidual) {
        a[Omega] = totals.z <= a[Target2] ? 0 : totals.x / totals.y;
        if (!isfinite(a[Omega])) retry_step(a, c, 3);
    } else {
        a[Iterations] += 1;
        a[KrylovCount] += 1;
        a[LinearResidual2] = totals.y;
        if (totals.y <= a[Target2]) {
            a[LinearStatus] = 1;
            a[Action]       = Correct;
        } else if (a[Iterations] >= c.linear_limit) {
            retry_step(a, c, 3);
        } else {
            a[Beta] = (totals.x / a[Rho]) * (a[Alpha] / a[Omega]);
            a[Rho]  = totals.x;
            if (!isfinite(a[Beta])) retry_step(a, c, 3);
        }
    }
}
