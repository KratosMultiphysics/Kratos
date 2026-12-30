// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt

#pragma once

#include "includes/default_interface.h"

namespace Kratos::Geo::SoftSoil
{

enum class Model { RateIndependent, Creep };

struct Material {
    Model  Type;
    double Kappa;
    double Lambda;
    double Nu;
    double SinPhi;
    double SinPsi;
    double Shift;
    double M2;
    double Mu;
    double ReferenceTime;
    int    MaxSubsteps;
};

struct Response {
    Vector Stress;
    Matrix Tangent;
    double Compaction;
};

double EquivalentPressure(const Material& rMaterial, const Vector& rStress);

Response Integrate(const Material& rMaterial,
                   const Vector&   rStress,
                   const Vector&   rStrainIncrement,
                   double          CapPressure,
                   double          DeltaTime,
                   bool            ComputeTangent);

} // namespace Kratos::Geo::SoftSoil
