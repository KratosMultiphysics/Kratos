// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/hardening_soil/hardening_soil_integrator.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/ublas_utilities.h"
#include "hardening_soil_test_utilities.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace Kratos::Testing
{
namespace
{
struct TriaxialSample {
    double mDeviator      = 0.;
    double mVolume        = 0.;
    double mPressureRatio = 0.;
};

using StressPath = std::array<TriaxialSample, 5>;

StressPath CompressSample(const ConstitutiveLawDimension& rDimension,
                          double                          CellPressure,
                          bool                            Sealed,
                          int                             StepsPerPercent,
                          const std::array<double, 5>&    rTargets = {0.5, 1., 2., 5., 12.})
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), rDimension};
    const auto size       = rDimension.GetStrainSize();
    Vector     initial    = ZeroVector(size);
    initial[0] = initial[1] = initial[2] = -CellPressure;
    auto         state                   = integrator.Initialize(initial);
    const double axial                   = 0.01 / StepsPerPercent;
    Vector       increment               = ZeroVector(size);
    increment[0]                         = -axial;
    double      lateral                  = (Sealed ? 0.5 : 0.2) * axial;
    double      volume                   = 0.;
    auto        path                     = StressPath{};
    std::size_t index                    = 0;
    int         completed                = 0;
    for (const double target : rTargets) {
        const int steps = static_cast<int>(target * StepsPerPercent);
        for (; completed < steps; ++completed) {
            auto trial = state;
            for (int iteration = 0; iteration < 12; ++iteration) {
                increment[1] = increment[2] = lateral;
                auto tangent                = Matrix{};
                trial = integrator.Integrate(state, increment, Sealed ? nullptr : &tangent);
                if (Sealed) break;
                const double residual = trial.mStressVector[1] + CellPressure;
                if (std::abs(residual) <= 1.e-9 * CellPressure) break;
                lateral -= residual / (tangent(1, 1) + tangent(1, 2));
            }
            if (!Sealed) {
                KRATOS_EXPECT_NEAR(trial.mStressVector[1], -CellPressure, 1.e-9 * CellPressure);
            }
            KRATOS_EXPECT_NEAR(trial.mStressVector[1], trial.mStressVector[2], 1.e-8);
            KRATOS_EXPECT_TRUE(trial.mPlasticShearStrain >= state.mPlasticShearStrain);
            KRATOS_EXPECT_TRUE(trial.mPreconsolidationStress >= state.mPreconsolidationStress);
            state = trial;
            volume += axial - 2. * increment[1];
        }
        const auto& r_stress = state.mStressVector;
        path[index++]        = {r_stress[1] - r_stress[0], volume, 1. + r_stress[1] / CellPressure};
    }
    return path;
}

void CheckTriaxialPath(double CellPressure, bool Sealed, const StressPath& rReference)
{
    const auto coarse  = CompressSample(PlaneStrain{}, CellPressure, Sealed, 50);
    const auto spatial = CompressSample(ThreeDimensional{}, CellPressure, Sealed, 50);
    const auto fine    = CompressSample(ThreeDimensional{}, CellPressure, Sealed, 100);
    for (std::size_t i = 0; i < fine.size(); ++i) {
        // Independent path criteria of #15130, kPa and strain fractions.
        const double scale = std::max(10., std::abs(rReference[i].mDeviator));
        KRATOS_EXPECT_NEAR(fine[i].mDeviator, rReference[i].mDeviator, 0.01 * scale);
        KRATOS_EXPECT_NEAR(fine[i].mVolume, rReference[i].mVolume, 2.e-4);
        KRATOS_EXPECT_NEAR(fine[i].mPressureRatio, rReference[i].mPressureRatio, 0.01);
        KRATOS_EXPECT_NEAR(spatial[i].mDeviator, coarse[i].mDeviator, 1.e-8 * scale);
        KRATOS_EXPECT_NEAR(spatial[i].mVolume, coarse[i].mVolume, 1.e-10);
        KRATOS_EXPECT_NEAR(spatial[i].mPressureRatio, coarse[i].mPressureRatio, 1.e-8);
        KRATOS_EXPECT_NEAR(fine[i].mDeviator, spatial[i].mDeviator, 0.0025 * scale);
        KRATOS_EXPECT_NEAR(fine[i].mVolume, spatial[i].mVolume, 0.0025 * 0.01);
        KRATOS_EXPECT_NEAR(fine[i].mPressureRatio, spatial[i].mPressureRatio, 0.0025);
    }
}
} // namespace

// reference_paths.py, limited Rowe, exact secant, nominal cells in kPa.
// The last row extends the first failure point by isochoric perfect sliding.
KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DrainedTriaxial, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    CheckTriaxialPath(300., false,
                      {{{222.36080, 0.00277437, 0.},
                        {352.84229, 0.00453732, 0.},
                        {505.63387, 0.00654674, 0.},
                        {676.37053, 0.00868355, 0.},
                        {761.13961, 0.00970192, 0.}}});
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsochoricTriaxial, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    CheckTriaxialPath(300., true,
                      {{{208.13022, 0., 0.30772224},
                        {264.71762, 0., 0.41252185},
                        {303.56879, 0., 0.48719616},
                        {331.58145, 0., 0.54165017},
                        {338.54862, 0., 0.55520824}}});
    CheckTriaxialPath(600., true,
                      {{{370.88117, 0., 0.26762532},
                        {493.50902, 0., 0.37862466},
                        {584.03118, 0., 0.46484313},
                        {652.28427, 0., 0.53106366},
                        {677.09725, 0., 0.55520824}}});
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LargeStepFailure, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // One percent axial strain per step puts the elastic trial past the asymptote.
    // Equilibrate the cell throughout, including two consecutive sliding steps.
    const auto   path = CompressSample(PlaneStrain{}, 300., false, 1, {1., 2., 3., 14., 15.});
    const double sine = std::sin(MathUtils<>::DegreesToRadians(34.));
    const double peak = 600. * sine / (1. - sine);
    KRATOS_EXPECT_NEAR(path[3].mDeviator, peak, 1.e-6);
    KRATOS_EXPECT_NEAR(path[4].mDeviator, peak, 1.e-6);
    KRATOS_EXPECT_NEAR(path[4].mVolume, path[3].mVolume, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OedometerAtSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Eq. 37 gives the axial shortening on the virgin K0 ray from 80 to
    // 100 kPa. The mobilized friction stays on the flow discontinuity.
    const double         axial = 100. / 16000. * (1. - std::pow(0.8, 0.35)) / 0.35;
    constexpr std::array angles{std::pair{34., -3.}, std::pair{34., 20.}, std::pair{0.1, -3.}};
    for (const auto& [phi, angle] : angles) {
        const double threshold = 0.75 * std::sin(MathUtils<>::DegreesToRadians(phi));
        const double k         = (1. - threshold) / (1. + threshold);
        for (const double scale : {1., 1000., 0.001, 1.e-6}) {
            auto properties = MakeHostunProperties(scale);
            properties.SetValue(GEO_FRICTION_ANGLE, phi);
            properties.SetValue(GEO_DILATANCY_ANGLE, angle);
            properties.SetValue(K0_NC, k);
            const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
            const double vertical   = 80. * scale;
            const double lateral    = vertical * k;
            const auto   stress = UblasUtilities::CreateVector({-vertical, -lateral, -lateral, 0.});
            for (const int steps : {1, 16, 64}) {
                auto       state     = integrator.Initialize(stress);
                auto       tangent   = Matrix{};
                const auto increment = UblasUtilities::CreateVector({-axial / steps, 0., 0., 0.});
                for (int i = 0; i < steps; ++i) {
                    state = integrator.Integrate(state, increment, &tangent);
                }
                // As for the regular constrained ray, allow for local solve error.
                KRATOS_EXPECT_NEAR(state.mStressVector[0] / scale, -100., 1.e-6);
                KRATOS_EXPECT_NEAR(state.mStressVector[1] / state.mStressVector[0], k, 1.e-8);
                KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, 16000., 1.e-3);
            }
        }
    }
}

} // namespace Kratos::Testing
