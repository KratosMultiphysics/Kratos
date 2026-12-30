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
#include "custom_utilities/math_utilities.hpp"
#include "custom_utilities/ublas_utilities.h"
#include "hardening_soil_test_utilities.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <cmath>
#include <limits>

namespace Kratos::Testing
{
namespace
{
using Material       = HardeningSoilMaterial;
using Integrator     = HardeningSoilIntegrator;
constexpr auto small = Material::Model::SmallStrain;

Properties DenseSand()
{
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_E50_REF, 30000.);
    props.SetValue(GEO_HS_EOED_REF, 30000.);
    props.SetValue(GEO_HS_EUR_REF, 90000.);
    props.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.55);
    props.SetValue(GEO_FRICTION_ANGLE, 42.);
    props.SetValue(GEO_DILATANCY_ANGLE, 16.);
    props.SetValue(K0_NC, 0.4);
    props.SetValue(GEO_HS_G0_REF, 108000.);
    return props;
}

Vector Isotropic(double Pressure, std::size_t Size = 4)
{
    Vector result = ZeroVector(Size);
    result[0] = result[1] = result[2] = -Pressure;
    return result;
}

auto ElasticState(const Integrator& rIntegrator, std::size_t Size = 4)
{
    auto state                    = rIntegrator.Initialize(Isotropic(100.0, Size));
    state.mPlasticShearStrain     = 0.1;
    state.mPreconsolidationStress = 500.0;
    return state;
}

void CheckTangent(const Integrator& rIntegrator, const Integrator::MaterialState& rState, const Vector& rStep)
{
    Matrix     tangent;
    const auto result = rIntegrator.Integrate(rState, rStep, &tangent);
    const auto stress = rIntegrator.Integrate(rState, rStep).mStressVector;
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, stress, 0.0);
    const auto size = rStep.size();
    for (std::size_t j = 0; j <= size; ++j) {
        Vector direction = ZeroVector(size);
        if (j < size) direction[j] = 1.0;
        else {
            for (std::size_t i = 0; i < size; ++i)
                direction[i] = (i % 2 == 0 ? 1.0 : -1.0) / (i + 1);
        }
        const Vector analytic = prod(tangent, direction);
        for (const double relative : {1.e-5, 2.e-6}) {
            const double h          = relative * norm_2(rStep);
            const auto   plus       = rIntegrator.Integrate(rState, rStep + h * direction);
            const auto   minus      = rIntegrator.Integrate(rState, rStep - h * direction);
            const Vector difference = (plus.mStressVector - minus.mStressVector) / (2.0 * h);
            SCOPED_TRACE(::testing::Message() << "Column " << j << ", step " << h);
            if (norm_2(difference) == 0.0) {
                KRATOS_EXPECT_EQ(norm_2(analytic), 0.0);
            } else {
                KRATOS_EXPECT_LT(norm_2(analytic - difference) / norm_2(difference), 1.e-4);
            }
        }
    }
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_MaterialChecks, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto props = MakeHostunProperties();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_G0_REF");
    props.SetValue(GEO_HS_G0_REF, 68000.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_GAMMA_0_7");
    for (const double invalid :
         {-1.0, 0.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        props = MakeHostunSmallStrainProperties();
        props.SetValue(GEO_HS_GAMMA_0_7, invalid);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_GAMMA_0_7");
        props = MakeHostunSmallStrainProperties();
        props.SetValue(GEO_HS_G0_REF, invalid);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_G0_REF");
    }
    props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_G0_REF, 23999.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_G0_REF");
    KRATOS_EXPECT_FALSE(Material{props}.HasSmallStrain());
    props.SetValue(GEO_HS_G0_REF, std::numeric_limits<double>::max());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}), "GEO_HS_G0_REF");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_Calibration, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Independent stress-controlled integration in small_strain_reference.py.
    for (const double scale : {0.001, 1.0, 1000.0}) {
        const auto material = Material{MakeHostunSmallStrainProperties(scale), small};
        KRATOS_EXPECT_NEAR(material.StiffnessRatio(), 2.8, 1.e-14);
        KRATOS_EXPECT_NEAR(material.ReferenceEur() / material.InitialModulusRatio() / scale,
                           25279.37571079, 1.e-5);
        KRATOS_EXPECT_NEAR(material.CapAspectRatio(), 1.504193215195, 1.e-9);
        KRATOS_EXPECT_NEAR(material.ReferenceCapModulus() / scale, 42095.81678858, 1.e-5);
        KRATOS_EXPECT_NEAR(material.E50(100.0 * scale) / scale, 12000.0, 1.e-8);
        KRATOS_EXPECT_LT(material.CalculateShear(120. * scale, 100. * scale).mDilatancy, 0.0);
    }
    const auto dense = Material{DenseSand(), small};
    KRATOS_EXPECT_NEAR(dense.CapAspectRatio(), 1.45301718714, 1.e-9);
    KRATOS_EXPECT_GT(dense.CalculateShear(380., 100.).mDilatancy, 0.0);
    KRATOS_EXPECT_NEAR(dense.CalculateShear(600., 100.).mDilatancy,
                       std::sin(MathUtils<>::DegreesToRadians(16.)), 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_CohesiveCalibration, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Benz (2007), D.2 limestone. Independent quadrature along the shifted
    // K0 path gives the same constants for any cohesion at fixed K0_NC.
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_E50_REF, 190000.);
    props.SetValue(GEO_HS_EOED_REF, 190000.);
    props.SetValue(GEO_HS_EUR_REF, 575000.);
    props.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.3);
    props.SetValue(POISSON_UNLOADING_RELOADING, 0.2);
    props.SetValue(GEO_FRICTION_ANGLE, 35.);
    props.SetValue(K0_NC, 0.43);
    props.SetValue(GEO_HS_G0_REF, 1.e6);
    props.SetValue(GEO_HS_GAMMA_0_7, 5.e-5);
    for (const double cohesion : {0., 200.}) {
        props.SetValue(GEO_COHESION, cohesion);
        const auto material = Material{props, small};
        KRATOS_EXPECT_NEAR(material.ReferenceEur() / material.InitialModulusRatio(), 441506.8192864, 1.e-5);
        KRATOS_EXPECT_NEAR(material.CapAspectRatio(), 1.38262938551, 1.e-9);
        KRATOS_EXPECT_NEAR(material.ReferenceCapModulus(), 363641.544817, 1.e-5);
        const double peak = cohesion == 0. ? 269.017233214 : 1037.410084003;
        KRATOS_EXPECT_NEAR(material.FailureDeviator(100.), peak, 1.e-8);
    }
    props.SetValue(K0_NC, 0.25);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((Material{props, small}),
                                      "K0_NC reaches Mohr-Coulomb failure");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_CutoffAndReversal, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // In simple shear gamma_hist = sqrt(3)/2 times engineering shear.
    // Integrate pressure and tangent degradation on opposite sides of
    // d tau / L(100-tau) = Gur_ref * multiplier * d gamma.
    const auto   integrator = Integrator{MakeHostunSmallStrainProperties(), PlaneStrain{}, small};
    const auto   initial    = ElasticState(integrator);
    const double slope      = 0.385 * std::sqrt(3.0) / (4.0 * 0.0001);
    const double cutoff     = (std::sqrt(2.8) - 1.0) / slope;
    for (const double gamma : {1.e-8, 0.0001, cutoff, 0.00075}) {
        const double t         = std::min(gamma, cutoff);
        const double integral  = 67200. * t / (1.0 + slope * t) + 24000. * (gamma - t);
        const double expected  = 100. * (1. - std::pow(1. - 0.25 * integral / 100., 4));
        const Vector increment = gamma * UnitVector(4, 3);
        Matrix       tangent;
        const auto   loaded = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(loaded.mStressVector[3], expected, 1.e-8);
        KRATOS_EXPECT_NEAR(loaded.mSmallStrain.mTensor[3], -0.5 * gamma, 1.e-15);
        const double modulus = std::pow(1.0 - expected / 100.0, 0.75) *
                               std::max(24000., 67200. / std::pow(1. + slope * gamma, 2));
        KRATOS_EXPECT_NEAR(tangent(3, 3), modulus, 1.e-5);
        const auto back = integrator.Integrate(loaded, -increment);
        KRATOS_EXPECT_VECTOR_NEAR(back.mStressVector, initial.mStressVector, 1.e-7);
        KRATOS_EXPECT_NEAR(back.mSmallStrain.mTensor[3], 0.5 * gamma, 1.e-15);
        KRATOS_EXPECT_NEAR(back.mSmallStrain.mMinimum, loaded.mSmallStrain.mMinimum, 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_HydrostaticAndZero, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto   props      = MakeHostunSmallStrainProperties();
    const auto   material   = Material{props, small};
    const auto   integrator = Integrator{props, PlaneStrain{}, small};
    const auto   initial    = integrator.Initialize(Isotropic(100.));
    const double hardening  = std::pow(2.8, 1. + material.InitialModulusRatio());
    const double compliance = 0.5 / 168000. + 1. / (3. * hardening * material.ReferenceCapModulus());
    const double axial = 400. * (std::pow(1.2, 0.25) - 1.) * compliance;
    const auto   state = integrator.Integrate(initial, Isotropic(axial));
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, Isotropic(120.), 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 120., 1.e-7);
    KRATOS_EXPECT_VECTOR_NEAR(state.mSmallStrain.mTensor, ZeroVector(4), 0.);
    const auto loaded = integrator.Integrate(ElasticState(integrator), 0.0002 * UnitVector(4, 3));
    Matrix     tangent;
    const auto zero = integrator.Integrate(loaded, ZeroVector(4), &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(zero.mSmallStrain.mTensor, loaded.mSmallStrain.mTensor, 0.);
    KRATOS_EXPECT_VECTOR_NEAR(zero.mStressVector, loaded.mStressVector, 0.);
    const auto drift = integrator.Integrate(loaded, -2.e-16 * UnitVector(4, 3));
    KRATOS_EXPECT_VECTOR_NEAR(drift.mSmallStrain.mTensor, loaded.mSmallStrain.mTensor, 0.);
    const auto reverse = integrator.Integrate(loaded, -1.e-12 * UnitVector(4, 3));
    KRATOS_EXPECT_NEAR(reverse.mSmallStrain.mTensor[3], 5.e-13, 1.e-18);
    const auto next = integrator.Integrate(zero, 1.e-10 * UnitVector(4, 3));
    KRATOS_EXPECT_NEAR((next.mStressVector[3] - zero.mStressVector[3]) / 1.e-10, tangent(3, 3), 0.1);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_FullProductAndPartialReversal, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto               material = Material{MakeHostunSmallStrainProperties(), small};
    const SmallStrainHistory history{UblasUtilities::CreateVector({3.e-5, -3.e-5, 0., 4.e-5}), 2.0};
    const auto               step = UblasUtilities::CreateVector({1.e-5, -1.e-5, 0., 0.});
    const SmallStrainOverlay response(material, history, step, Matrix{}, nullptr);
    const double             a     = std::sqrt(3.) * 5.e-5;
    const double             b     = std::sqrt(3.) * std::hypot(4.e-5, 4.e-5);
    const double             slope = 0.385 / 0.0002;
    KRATOS_EXPECT_NEAR(response.mStiffness, 2.8 / ((1. + slope * a) * (1. + slope * b)), 1.e-12);
    const auto               reverse = UblasUtilities::CreateVector({-1.e-5, -1.e-5, 2.e-5, 0.});
    const SmallStrainHistory diagonal{UblasUtilities::CreateVector({3.e-5, -3.e-5, 0., 0.}), 2.0};
    const SmallStrainOverlay partial(material, diagonal, reverse, Matrix{}, nullptr);
    KRATOS_EXPECT_VECTOR_NEAR(partial.mHistory.mTensor,
                              UblasUtilities::CreateVector({-1.e-5, -4.e-5, 2.e-5, 0.}), 1.e-15);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ElasticAndPlasticTangents, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    const auto step = UblasUtilities::CreateVector({-6.e-5, -9.e-6, 2.e-5, 1.e-5, 2.e-5, 2.7e-5});
    const auto elastic = ElasticState(integrator, 6);
    CheckTangent(integrator, elastic, step);
    auto state = integrator.Initialize(elastic.mStressVector);
    CheckTangent(integrator, state, step);
    state = integrator.Integrate(state, step);
    KRATOS_EXPECT_GT(state.mPlasticShearStrain, 0.);
    KRATOS_EXPECT_GT(state.mPreconsolidationStress, 100.);
    const auto changed = UblasUtilities::CreateVector({1.e-5, -3.e-5, 2.e-5, -3.e-5, 1.e-5, 2.e-5});
    CheckTangent(integrator, state, changed);
    CheckTangent(integrator, integrator.Integrate(elastic, step), changed);
    CheckTangent(integrator, elastic, 14. * step);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_StressControlledReference, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe the independent triaxial path's endpoint in strain space.
    // Reconstruct a proportional path to the 1 kPa point where the change
    // of radial/axial ratio is very small.
    const auto   integrator = Integrator{MakeHostunSmallStrainProperties(), PlaneStrain{}, small};
    auto         state      = integrator.Initialize(Isotropic(100.));
    const double axial      = 7.060061285985594e-6;
    const double radial     = -1.765077711857360e-6;
    const auto   strain     = UblasUtilities::CreateVector({-axial, -radial, -radial, 0.});
    for (unsigned int i = 0; i < 128; ++i)
        state = integrator.Integrate(state, strain / 128.);
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector,
                              UblasUtilities::CreateVector({-101., -100., -100., 0.}), 2.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_RotatedHistory, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate all three axes by pi about (1,2,2). The second and third
    // increments have repeated principal values, including a partial reset.
    const auto   axis     = UblasUtilities::CreateVector({1., 2., 2.});
    const Matrix rotation = (2. / 9.) * outer_prod(axis, axis) - IdentityMatrix(3);
    const auto   rotate   = [&](const Vector& rTensor) {
        return MathUtils<>::StressTensorToVector(GeoMechanicsMathUtilities::RotateSecondOrderTensor(
                                                     MathUtils<>::StressVectorToTensor(rTensor), rotation),
                                                 6);
    };
    const auto model    = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    auto       original = model.Initialize(Isotropic(100., 6));
    auto       rotated  = original;
    for (const Vector& r_step : {UblasUtilities::CreateVector({-3.e-5, 3.e-5, 0., -8.e-5, 0., 0.}),
                                 UblasUtilities::CreateVector({1.e-5, 1.e-5, -2.e-5, 0., 0., 0.}),
                                 UblasUtilities::CreateVector({-1.e-5, -1.e-5, 2.e-5, 0., 0., 0.}),
                                 UblasUtilities::CreateVector({-8.e-5, 3.e-5, 1.e-5, 4.e-5, 9.e-6, -3.e-6})}) {
        const auto step = MathUtils<>::StrainTensorToVector(GeoMechanicsMathUtilities::RotateSecondOrderTensor(
            MathUtils<>::StrainVectorToTensor(r_step), rotation));
        original = model.Integrate(original, r_step);
        rotated  = model.Integrate(rotated, step);
        KRATOS_EXPECT_VECTOR_NEAR(rotated.mStressVector, rotate(original.mStressVector), 1.e-8);
        KRATOS_EXPECT_VECTOR_NEAR(rotated.mSmallStrain.mTensor, rotate(original.mSmallStrain.mTensor), 1.e-13);
        KRATOS_EXPECT_NEAR(rotated.mSmallStrain.mMinimum, original.mSmallStrain.mMinimum, 1.e-10);
        KRATOS_EXPECT_NEAR(rotated.mPlasticShearStrain, original.mPlasticShearStrain, 1.e-12);
        KRATOS_EXPECT_NEAR(rotated.mPreconsolidationStress, original.mPreconsolidationStress, 1.e-8);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ElasticLimit, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto step = UblasUtilities::CreateVector({-4.e-5, -6.e-6, 1.e-5, 3.e-5});
    // On the elastic interior, the only difference from conventional HS
    // is the overlay. It vanishes for G0 = Gur.
    auto       props    = MakeHostunProperties();
    const auto standard = Integrator{props, PlaneStrain{}};
    const auto gur      = props[GEO_HS_EUR_REF] / (2. * (1. + props[POISSON_UNLOADING_RELOADING]));
    props.SetValue(GEO_HS_GAMMA_0_7, 1.e-4);
    Matrix     stiffness;
    const auto expected = standard.Integrate(ElasticState(standard), step, &stiffness);
    for (const double factor : {1., 1. + 1.e-12}) {
        props.SetValue(GEO_HS_G0_REF, factor * gur);
        const auto model = Integrator{props, PlaneStrain{}, small};
        Matrix     tangent;
        const auto result = model.Integrate(ElasticState(model), step, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected.mStressVector, 1.e-10);
        KRATOS_EXPECT_MATRIX_NEAR(tangent, stiffness, 1.e-6);
        KRATOS_EXPECT_NEAR(result.mSmallStrain.mMinimum, 1., 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_Clay, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Kaolin, Benz (2007), Table D.1. Ei exceeds Eur so the shear
    // mechanism first activates at a finite positive deviator.
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_E50_REF, 2150.);
    props.SetValue(GEO_HS_EOED_REF, 1050.);
    props.SetValue(GEO_HS_EUR_REF, 11500.);
    props.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.8);
    props.SetValue(POISSON_UNLOADING_RELOADING, 0.2);
    props.SetValue(GEO_FRICTION_ANGLE, 20.);
    props.SetValue(K0_NC, 0.66);
    props.SetValue(GEO_HS_G0_REF, 80000. / 2.4);
    props.SetValue(GEO_HS_GAMMA_0_7, 0.0002);
    const auto clay = Material{props, small};
    KRATOS_EXPECT_NEAR(clay.ReferenceEur() / clay.InitialModulusRatio(), 15382.2357382, 1.e-5);
    KRATOS_EXPECT_NEAR(clay.CapAspectRatio(), 0.75827597356, 1.e-9);
    KRATOS_EXPECT_NEAR(clay.ReferenceCapModulus(), 1591.01424372, 1.e-6);
    KRATOS_EXPECT_EQ(clay.CalculateShear(110., 100.).mHardening, 0.);
    KRATOS_EXPECT_GT(clay.CalculateShear(140., 100.).mHardening, 0.);
    const auto integrator = Integrator{props, PlaneStrain{}, small};
    const auto state      = integrator.Initialize(Isotropic(100.));
    CheckTangent(integrator, state, UblasUtilities::CreateVector({-5.e-5, 1.e-5, 2.e-5, 8.e-6}));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_PeakEdgeAndApex, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At a lower Mohr-Coulomb edge the two active shear faces divide
    // the radial extension equally. More slip must not move the peak.
    const auto   props      = DenseSand();
    const auto   integrator = Integrator{props, PlaneStrain{}, small};
    auto         stress     = Isotropic(100.);
    const double friction   = std::sin(MathUtils<>::DegreesToRadians(42.));
    const double dilation   = std::sin(MathUtils<>::DegreesToRadians(16.));
    stress[0] *= (1. + friction) / (1. - friction);
    auto       state   = integrator.Initialize(stress);
    const auto initial = state;
    const auto slip    = UblasUtilities::CreateVector(
        {-0.5 * (1. - dilation), 0.25 * (1. + dilation), 0.25 * (1. + dilation), 0.});
    for (const double amount : {1.e-5, 0.00025, 0.0003}) {
        state = integrator.Integrate(state, amount * slip);
        KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, stress, 1.e-8);
        KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, initial.mPlasticShearStrain, 1.e-11);
        KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, initial.mPreconsolidationStress, 1.e-8);
    }
    KRATOS_EXPECT_LT(state.mSmallStrain.mMinimum, initial.mSmallStrain.mMinimum);
    Matrix     tangent;
    const auto low      = integrator.Initialize(Isotropic(0.002));
    const auto released = integrator.Integrate(low, Isotropic(-1.e-5), &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(released.mStressVector, ZeroVector(4), 1.e-12);
    KRATOS_EXPECT_MATRIX_NEAR(tangent, ZeroMatrix(4, 4), 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ConfinementFloor, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto props      = MakeHostunSmallStrainProperties();
    const auto material   = Material{props, small};
    const auto integrator = Integrator{props, PlaneStrain{}, small};
    // Release isotropically across the 0.01 kPa stiffness floor.
    const double compliance = std::pow(100., 0.75) * (4. * (std::pow(0.02, 0.25) - std::pow(0.01, 0.25)) +
                                                      0.005 / std::pow(0.01, 0.75));
    const auto initial  = integrator.Initialize(Isotropic(0.02));
    const auto released = integrator.Integrate(initial, Isotropic(-0.5 * compliance / 168000.));
    KRATOS_EXPECT_VECTOR_NEAR(released.mStressVector, Isotropic(0.005), 1.e-10);
    KRATOS_EXPECT_NEAR(released.mPreconsolidationStress, 0.02, 1.e-12);
    KRATOS_EXPECT_NEAR(material.Eur(0.), 60., 1.e-10);
    KRATOS_EXPECT_EQ(material.FailureDeviator(0.), 0.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_SignedFlowAndVoidLimit, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = Material{DenseSand(), small};
    using enum Material::Dilatancy;
    KRATOS_EXPECT_LT(material.CalculateShear(110., 100., Suppressed).mDilatancy, 0.);
    KRATOS_EXPECT_EQ(material.CalculateShear(380., 100., Suppressed).mDilatancy, 0.);
    auto props = DenseSand();
    props.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.8);
    props.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 0.80001);
    const auto integrator = Integrator{props, ThreeDimensional{}, small};
    const auto state      = integrator.Initialize(Isotropic(100., 6));
    const Vector increment = -0.00017 * UblasUtilities::CreateVector({-0.6, 0.1, 0.15, 0.82, 0.03, -0.6});
    const auto result = integrator.Integrate(state, increment);
    KRATOS_EXPECT_NEAR(result.mVoidRatio, 1.8 * std::exp(0.35 * 0.00017) - 1., 1.e-14);
    CheckTangent(integrator, state, increment);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ChangeOfDirectionAtStart, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = Material{MakeHostunSmallStrainProperties(), small};
    // A partial reversal can leave nonzero trace and off-diagonal terms.
    // Infinitesimal steps in a new direction must not keep requesting
    // subdivision solely because the newly projected history is larger.
    const SmallStrainHistory old{
        UblasUtilities::CreateVector({4.615e-5, -3.824e-5, -2.935e-5, -1.659e-5, -2.581e-5, 1.508e-5}), 1.666};
    const Vector turn =
        1.e-10 * UblasUtilities::CreateVector({-0.405, 0.411, -0.360, -1.010, -0.128, -1.285});
    const SmallStrainOverlay overlay(material, old, turn, Matrix{}, nullptr);
    KRATOS_EXPECT_LT(1.1 * overlay.mHistory.mMinimum, old.mMinimum);
    KRATOS_EXPECT_FALSE(overlay.mNeedsRefinement);
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    auto state         = integrator.Initialize(Isotropic(100., 6));
    state.mSmallStrain = old;
    CheckTangent(integrator, state, -1.e5 * turn);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_TensionStrength, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto props = MakeHostunSmallStrainProperties();
    for (const double invalid :
         {-1., .01, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        props.SetValue(GEO_TENSILE_STRENGTH, invalid);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((Integrator{props, PlaneStrain{}, small}),
                                          "GEO_TENSILE_STRENGTH");
    }
    props.SetValue(GEO_COHESION, 4.);
    props.SetValue(GEO_TENSILE_STRENGTH, 1.);
    const auto integrator = Integrator{props, PlaneStrain{}, small};
    const auto tension    = Isotropic(-1.);
    const auto state      = integrator.Initialize(tension);
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, tension, 0.);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 0., 1.e-14);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)integrator.Initialize(Isotropic(-1.01)),
                                      "Inadmissible initial effective stress");

    props.SetValue(GEO_PRECONSOLIDATION_STRESS, 4.);
    const auto overconsolidated = Integrator{props, PlaneStrain{}, small};
    KRATOS_EXPECT_NEAR(overconsolidated.Initialize(Isotropic(2.)).mPreconsolidationStress, 4., 1.e-14);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)overconsolidated.Initialize(Isotropic(10.)),
                                      "is 4 but must be at least 10");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_TensionPlanes, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe the elastic strain that produces the desired stress, then
    // add extension normal to each active cutoff plane. The minor stress
    // remains below the stiffness floor, so the modulus is constant.
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_G0_REF, 24000.);
    props.SetValue(GEO_COHESION, 4.);
    const auto   modulus = Material{props, small}.Eur(0.);
    const double nu      = props[POISSON_UNLOADING_RELOADING];
    for (const double strength : {0., 1.}) {
        props.SetValue(GEO_TENSILE_STRENGTH, strength);
        const auto integrator         = Integrator{props, ThreeDimensional{}, small};
        auto       state              = integrator.Initialize(Isotropic(0., 6));
        state.mPreconsolidationStress = 500.;
        state.mPlasticShearStrain     = .3;
        for (const std::size_t count : {1u, 2u, 3u}) {
            Vector target = Isotropic(-strength, 6);
            for (std::size_t i = 0; i < 3 - count; ++i)
                target[i] = static_cast<double>(i) - 3.;
            Vector step = ZeroVector(6);
            for (std::size_t i = 0; i < 3; ++i) {
                step[i] = ((1. + nu) * target[i] - nu * sum(target)) / modulus;
                if (i >= 3 - count) step[i] += .0002 * (1. + i);
            }
            Matrix     tangent;
            const auto result = integrator.Integrate(state, step, &tangent);
            KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, target, 1.e-9);
            KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 500., 1.e-10);
            KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, .3, 1.e-12);
            KRATOS_EXPECT_NEAR(tangent(2, 2), 0., 1.e-10);
            if (count == 1) {
                KRATOS_EXPECT_NEAR(tangent(0, 0), modulus / (1. - nu * nu), 1.e-7);
                KRATOS_EXPECT_NEAR(tangent(1, 0), nu * modulus / (1. - nu * nu), 1.e-7);
            } else if (count == 2) {
                KRATOS_EXPECT_NEAR(tangent(0, 0), modulus, 1.e-7);
            } else {
                KRATOS_EXPECT_MATRIX_NEAR(tangent, ZeroMatrix(6, 6), 1.e-10);
            }
            CheckTangent(integrator, state, step);
            const auto restored   = integrator.Initialize(result.mStressVector, &result);
            const auto compressed = integrator.Integrate(restored, Isotropic(1.e-6, 6));
            KRATOS_EXPECT_LT(compressed.mStressVector[2], strength);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ZeroDilationRelease, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto props      = MakeHostunSmallStrainProperties();
    const auto integrator = Integrator{props, PlaneStrain{}, small};
    auto       state      = integrator.Initialize(Isotropic(.002));
    Matrix     tangent;
    for (int i = 0; i < 2; ++i) {
        const auto step = UblasUtilities::CreateVector({.0001, .00008, .00009, -1.e-6});
        state           = integrator.Integrate(state, step, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, ZeroVector(4), 1.e-12);
        KRATOS_EXPECT_MATRIX_NEAR(tangent, ZeroMatrix(4, 4), 1.e-10);
        KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, .002, 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_TensionWithShearAndCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Inverse test. Prescribe an admissible stress with an active tension
    // plane and construct the total strain from the three flow components.
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(GEO_HS_G0_REF, 24000.);
    props.SetValue(GEO_COHESION, 4.);
    const auto material   = Material{props, small};
    const auto integrator = Integrator{props, PlaneStrain{}, small, false};
    const auto state      = integrator.Initialize(Isotropic(0.));
    const auto modulus    = material.Eur(0.);
    const auto nu         = material.PoissonRatio();
    for (const auto& stress :
         {Geo::PrincipalStresses{2., .8, 0.}.Values(), Geo::PrincipalStresses{2., 2., 0.}.Values(),
          Geo::PrincipalStresses{2., 0., 0.}.Values()}) {
        const auto   shear = material.CalculateShear(stress[0], 0.);
        const auto   cap   = material.CalculateCap(stress);
        const double volume =
            cap.mPressure * material.ReferenceEur() / (modulus * material.ReferenceCapModulus());
        auto direction = shear.FlowDirection();
        if (stress[0] == stress[1]) direction[0] = direction[1] = direction[0] / 2.;
        if (stress[1] == stress[2]) direction[1] = direction[2] = direction[2] / 2.;
        Vector step = ZeroVector(4);
        for (std::size_t i = 0; i < 3; ++i) {
            step[i] = (nu * sum(stress) - (1. + nu) * stress[i]) / modulus -
                      shear.mHardening * direction[i] - volume * cap.mNormal[i];
            if (stress[i] == 0.) step[i] += .0004;
        }
        const auto result = integrator.Integrate(state, step);
        for (std::size_t i = 0; i < 3; ++i)
            KRATOS_EXPECT_NEAR(result.mStressVector[i], -stress[i], 1.e-8);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, shear.mHardening, 1.e-11);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, cap.mPressure, 1.e-8);
        if (stress[0] != stress[1] && stress[1] != stress[2]) CheckTangent(integrator, state, step);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_ClosePrincipalStrains, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A resolved pair separated by 4.25e-14 of the deviator norm. The
    // stored components are for the displayed binary64 inputs, diagonalized
    // at 75 decimal digits before the directional reset.
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    auto state                 = ElasticState(integrator, 6);
    state.mSmallStrain.mTensor = UblasUtilities::CreateVector(
        {1.7430334340824046e-05, -1.3450438474440845e-05, -3.979895866383188e-06,
         3.233153488351545e-05, 5.18673140526364e-05, -1.463449262167193e-05});
    const Vector increment = UblasUtilities::CreateVector(
        {-8.612760354730534e-06, 6.139161625403386e-06, 2.4735987293271456e-06,
         1.695415694568446e-05, -1.0781135162574486e-05, 2.3671679550430193e-05});
    const Vector expected = UblasUtilities::CreateVector(
        {3.865649639385922e-06, -2.999600261372666e-06, 3.1590533271006456e-05,
         3.929458654432538e-05, 2.6683099803784942e-05, 2.195027967296011e-05});
    Matrix     tangent;
    const auto result = integrator.Integrate(state, -increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(result.mSmallStrain.mTensor, expected, 1.e-14);
    KRATOS_EXPECT_NEAR(result.mSmallStrain.mMinimum, 1.7606298377535314, 1.e-10);
    KRATOS_EXPECT_NEAR(result.mStressVector[0], -99.08644340905616, 1.e-8);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_HistoryDomain, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), PlaneStrain{}, small};
    auto       state      = ElasticState(integrator);
    state.mSmallStrain.mTensor[3] = 0.99999;
    state.mSmallStrain.mMinimum   = 1.;
    const auto initial            = integrator.Initialize(state.mStressVector, &state);
    // For pure tensor shear h, the minimum eigenvalue of I + H is 1 - |h|.
    // An accepted increment must leave a state that can be restarted.
    const Vector step = UblasUtilities::CreateVector({0., 0., 0., -4.e-5});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(integrator.Integrate(initial, step)),
                                      "Invalid HS-Small strain history");
    const auto retry    = integrator.Integrate(initial, 0.25 * step);
    const auto restored = integrator.Initialize(retry.mStressVector, &retry);
    KRATOS_EXPECT_NEAR(restored.mSmallStrain.mTensor[3], 0.999995, 1.e-15);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_RestartCorrection, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A displacement reset in a 3D footing leaves this oblique equilibrium
    // correction (deviator norm 1.94e-15). Its direction is numerical noise.
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    auto state = ElasticState(integrator, 6);
    state.mSmallStrain.mTensor =
        UblasUtilities::CreateVector({-3.0866e-4, 2.3635e-4, 7.3628e-5, -4.1380e-5, -2.1509e-5, -3.0384e-4});
    state.mSmallStrain.mMinimum = 1.;
    const Vector increment      = UblasUtilities::CreateVector(
        {-1.8502e-16, 1.3402e-15, -1.0093e-15, 2.9398e-16, 1.0941e-15, -7.4427e-16});
    Matrix     tangent;
    const auto hold = integrator.Integrate(state, increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(hold.mSmallStrain.mTensor, state.mSmallStrain.mTensor, 0.);
    KRATOS_EXPECT_EQ(hold.mSmallStrain.mMinimum, state.mSmallStrain.mMinimum);
    // The stress still responds to the small correction.
    const Vector expected = state.mStressVector + prod(tangent, increment);
    KRATOS_EXPECT_VECTOR_NEAR(hold.mStressVector, expected, 1.e-12);
    KRATOS_EXPECT_GT(norm_2(hold.mStressVector - state.mStressVector), 1.e-11);
    const auto resolved = integrator.Integrate(state, 1000. * increment);
    KRATOS_EXPECT_GT(norm_2(resolved.mSmallStrain.mTensor - state.mSmallStrain.mTensor), 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_NearlyHydrostatic, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A shear perturbation below the history resolution can still split
    // the elastic principal stresses. The derivative of the pressure
    // integral follows the minor principal direction.
    const auto integrator = Integrator{MakeHostunSmallStrainProperties(), ThreeDimensional{}, small};
    auto state                 = ElasticState(integrator, 6);
    state.mSmallStrain.mTensor = 1.e-5 * UblasUtilities::CreateVector({4., -6., 2., 3., -2., 1.});
    for (const double shear : {1.e-17, 2.e-15}) {
        const Vector increment =
            UblasUtilities::CreateVector({1.e-5, 1.e-5, 1.e-5, shear, -.4 * shear, .6 * shear});
        Matrix     tangent;
        const auto result = integrator.Integrate(state, -increment, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(result.mSmallStrain.mTensor, state.mSmallStrain.mTensor, 0.);
        KRATOS_EXPECT_NEAR(tangent(0, 3), -306.49471351, 1.e-5);
        KRATOS_EXPECT_NEAR(tangent(3, 3), 45829.27120817, 1.e-5);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_SmallTrace, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Sum the represented input strains before scaling by h. A lost bit
    // in the trace is multiplied by the large bulk modulus. For m = 3/4
    // the elastic minor pressure is the fourth power of a linear function
    // of the minor principal elastic predictor.
    auto props = MakeHostunSmallStrainProperties();
    props.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999999999);
    props.SetValue(GEO_HS_G0_REF, 168000. / (2. * (1. + props[POISSON_UNLOADING_RELOADING])));
    const auto integrator      = Integrator{props, ThreeDimensional{}, small};
    auto       state           = ElasticState(integrator, 6);
    state.mSmallStrain.mTensor = 1.e-5 * UblasUtilities::CreateVector({4., -6., 2., 3., -2., 1.});
    const Vector increment     = UblasUtilities::CreateVector(
        {3.2000000000001e-05, -4.8999999999998996e-05, 1.7000000000001e-05, -2.1e-05, 1.2e-05, 1.6e-05});
    const Vector expected =
        UblasUtilities::CreateVector({102.74871235846231, 97.11425444705692, 101.70529422672058,
                                      -0.7303926922192182, 0.41736725269669617, 0.5564896702622615});
    Matrix     tangent;
    const auto result = integrator.Integrate(state, -increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, (-expected), 1.e-8);
    // A shear perturbation has zero physical trace, including the
    // dependence of the hardening factor on the increment.
    for (std::size_t j = 3; j < 6; ++j) {
        const Vector delta      = 1.e-10 * UnitVector(6, j);
        const auto   plus       = integrator.Integrate(state, -increment + delta);
        const auto   minus      = integrator.Integrate(state, -increment - delta);
        const Vector difference = (plus.mStressVector - minus.mStressVector) / 2.e-10;
        KRATOS_EXPECT_LT(norm_2(column(tangent, j) - difference) / norm_2(difference), 1.e-4);
    }
}
} // namespace Kratos::Testing
