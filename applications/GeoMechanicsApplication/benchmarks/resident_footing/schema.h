// North footing kernel ABI. Flat scalar fields give identical offsets in C++, CUDA and Metal.
#ifndef __METAL_VERSION__
#pragma once
#endif

#ifdef FP64
using Real = double;
#else
using Real = float;
#endif

struct Sand {
    Real eur, e50, nu, shift, strength, failure, critical, alpha, inv_m2, href, pref, pmin, k0;
};

struct Layout {
    int  nx, nz, bed, water, clay, nodes, cells, points;
    int  xy, depth, geometry, accepted, trial, stress_change, tangent, invalid;
    int  area, predictor, increment, previous, balance, residual, stiffness, scale;
    int  x, r, shadow, p, v, s, t, stations, station_count, records, capacity;
    int  linear_limit;
    Real natural, submerged, deep, cover, concrete, grading;
    Real clay_e, clay_nu, clay_k0, bed_area, total_area, tolerance, step;
    Sand sand;
};

enum ActionCode { Predict, Correct, Assemble, Iterate, Finished, Aborted };

enum StageCode { K0 = -1, Grade, Excavate, Place, Load };

enum Control {
    Action,
    Stage,
    StepCount,
    NewtonCount,
    KrylovCount,
    Retries,
    ErrorCode,
    Position,
    Station,
    Dt,
    LastDt,
    Datum,
    StepNewton,
    Cuts,
    InitialNorm2,
    Residual2,
    Reaction,
    Support,
    Invalid,
    LinearStatus,
    Iterations,
    Target2,
    Rho,
    Alpha,
    Omega,
    Beta,
    LinearResidual2,
    TicketCount,
    ControlSize
};

enum Record {
    Phase,
    StagePosition,
    LoadValue,
    Imbalance,
    NormValue,
    Updates,
    IterationsSoFar,
    TotalCuts,
    CentrePressure,
    CentreLateral,
    StepLength,
    RecordSize
};
