// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/mohr_coulomb_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"

#include <benchmark/benchmark.h>

namespace
{

using namespace Kratos;

Properties CreatePropertiesForMohrCoulombLawBenchmark()
{
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    return properties;
}

void RunMohrCoulombLawBenchmark(benchmark::State& rState, const Vector& rInitialStressVector)
{
    auto       law        = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    const auto properties = CreatePropertiesForMohrCoulombLawBenchmark();
    law.InitializeMaterial(properties, Geometry<Node>{}, Vector{});

    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    auto strain_vector = Vector{ZeroVector(4)};
    auto stress_vector = Vector{rInitialStressVector};
    parameters.SetStrainVector(strain_vector);
    parameters.SetStressVector(stress_vector);
    parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);

    const auto process_info = ProcessInfo{};
    for (auto _ : rState) {
        // Reset the state so that every iteration starts from the same stress
        law.SetValue(CAUCHY_STRESS_VECTOR, rInitialStressVector, process_info);
        law.FinalizeMaterialResponseCauchy(parameters);
        law.CalculateMaterialResponseCauchy(parameters);
        benchmark::DoNotOptimize(stress_vector);
    }
}

} // namespace

namespace Kratos
{

void benchmarkMohrCoulombLawElasticResponse(benchmark::State& rState)
{
    RunMohrCoulombLawBenchmark(rState, UblasUtilities::CreateVector({6.0, 0.0, -10.0, 0.0}));
}

void benchmarkMohrCoulombLawRegularFailureResponse(benchmark::State& rState)
{
    RunMohrCoulombLawBenchmark(rState, UblasUtilities::CreateVector({8.0, 0.0, -12.0, 0.0}));
}

void benchmarkMohrCoulombLawTensionCutOffResponse(benchmark::State& rState)
{
    RunMohrCoulombLawBenchmark(rState, UblasUtilities::CreateVector({12.0, 10.0, -16.0, 0.0}));
}

BENCHMARK(benchmarkMohrCoulombLawElasticResponse);
BENCHMARK(benchmarkMohrCoulombLawRegularFailureResponse);
BENCHMARK(benchmarkMohrCoulombLawTensionCutOffResponse);

} // namespace Kratos

BENCHMARK_MAIN();
