// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/cam_clay.h"
#include "custom_utilities/stress_strain_utilities.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/mat_variables.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <array>
#include <cmath>
#include <limits>

namespace Kratos::Testing
{
namespace
{
using Geo::CamClay;
using Surface           = CamClay::Surface;
constexpr auto surfaces = {Surface::Original, Surface::Modified};

Properties make_properties(double Scale = 1.0, bool ConstantNu = false)
{
    auto result = Properties{1};
    result.SetValue(CRITICAL_STATE_LINE, 1.2);
    result.SetValue(NORMAL_COMPRESSION_SLOPE, 0.04);
    result.SetValue(SWELLING_SLOPE, 0.01);
    if (ConstantNu) {
        result.SetValue(POISSON_RATIO, 0.3);
    } else {
        result.SetValue(SHEAR_MODULUS, 5000.0 * Scale);
    }
    return result;
}

Vector hydro(double Value)
{
    return UblasUtilities::CreateVector({Value, Value, Value, 0., 0., 0.});
}

double pressure(const CamClay::State& rState)
{
    return -StressStrainUtilities::CalculateMeanStress(rState.Stress);
}

double q(const CamClay::State& rState)
{
    return StressStrainUtilities::CalculateVonMisesStress(rState.Stress);
}

double cap(Surface Type, double P, double Q)
{
    const auto r = Q / (1.2 * P);
    return P * (Type == Surface::Original ? std::exp(r) : 1 + r * r);
}

void check_derivative(const CamClay& rModel, const CamClay::State& rStart, const Vector& rStrain)
{
    const auto result = rModel.Integrate(rStart, rStrain);
    for (std::size_t j = 0; j < 6; ++j) {
        for (const auto step : {1.e-6, 1.e-7, 1.e-8}) {
            auto plus  = rStrain;
            auto minus = rStrain;
            plus[j] += step;
            minus[j] -= step;
            const auto   forward  = rModel.Integrate(rStart, plus).UpdatedState.Stress;
            const auto   backward = rModel.Integrate(rStart, minus).UpdatedState.Stress;
            const Vector diff     = (forward - backward) / (2 * step);
            for (std::size_t i = 0; i < 6; ++i) {
                KRATOS_EXPECT_NEAR(result.Tangent(i, j), diff[i], 2.e-4 + 1.e-8 * std::abs(diff[i]));
            }
        }
    }
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(CamClay_HydrostaticInterceptCornerAndOneSidedLimits, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    for (const auto surface : surfaces) {
        const CamClay        model(make_properties(), surface);
        const CamClay::State start{hydro(-100.), 100.};
        const auto           inc    = hydro(-.04 * std::log(1.5) / 3.);
        const auto           loaded = model.Integrate(start, inc);
        KRATOS_EXPECT_VECTOR_NEAR(loaded.UpdatedState.Stress, hydro(-150.), 1.e-10);
        KRATOS_EXPECT_NEAR(loaded.UpdatedState.PreconsolidationPressure, 150., 1.e-10);
        if (surface == Surface::Original) {
            KRATOS_EXPECT_NEAR(loaded.Tangent(3, 3), 0., 1.e-12);
            auto inside_cone = inc;
            inside_cone[3]   = .0001;
            KRATOS_EXPECT_VECTOR_NEAR(model.Integrate(start, inside_cone).UpdatedState.Stress,
                                      hydro(-150.), 1.e-10);
        }
        check_derivative(model, start, inc);
        const auto unloaded = model.Integrate(loaded.UpdatedState, hydro(.01 * std::log(1.5) / 3.)).UpdatedState;
        KRATOS_EXPECT_NEAR(pressure(unloaded), 100., 1.e-10);
        const auto reloaded = model.Integrate(unloaded, hydro(-.01 * std::log(1.25) / 3.)).UpdatedState;
        KRATOS_EXPECT_NEAR(pressure(reloaded), 125., 1.e-10);
        KRATOS_EXPECT_NEAR(reloaded.PreconsolidationPressure, 150., 1.e-10);
        constexpr auto delta = 1.e-8;
        const auto     right = model.Integrate(start, hydro(-delta / 3.)).UpdatedState;
        const auto     left  = model.Integrate(start, hydro(delta / 3.)).UpdatedState;
        KRATOS_EXPECT_NEAR((pressure(right) - 100.) / delta, 2500., .001);
        KRATOS_EXPECT_NEAR((100. - pressure(left)) / delta, 10000., .006);
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_LogarithmAndEllipseAreDistinct, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Elastic trial p=100, pc=200, q=0.4 M pc=96.
    const auto           shear = UblasUtilities::CreateVector({-.0064, .0032, .0032, 0., 0., 0.});
    const CamClay::State start{hydro(-100.), 200.};
    const auto cc = CamClay(make_properties(), Surface::Original).Integrate(start, shear).UpdatedState;
    const auto mcc = CamClay(make_properties(), Surface::Modified).Integrate(start, shear).UpdatedState;
    KRATOS_EXPECT_LT(q(cc), 96.);
    KRATOS_EXPECT_GT(cc.PreconsolidationPressure, 200.);
    KRATOS_EXPECT_NEAR(pressure(mcc), 100., 1.e-12);
    KRATOS_EXPECT_NEAR(q(mcc), 96., 1.e-12);
    KRATOS_EXPECT_NEAR(mcc.PreconsolidationPressure, 200., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_CriticalStateWetAndDryUndrainedPaths, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    for (const auto surface : surfaces) {
        const CamClay model(make_properties(), surface);
        const auto    critical_ocr = surface == Surface::Original ? std::exp(1.) : 2.;
        for (const auto ocr : {1., 1.6, 2., critical_ocr, 4., 8.}) {
            auto       state = CamClay::State{hydro(-100.), 100. * ocr};
            const auto inc   = UblasUtilities::CreateVector({-.001, .0005, .0005, 0., 0., 0.});
            for (int i = 0; i < 300; ++i) {
                state         = model.Integrate(state, inc).UpdatedState;
                const auto p  = pressure(state);
                const auto pc = state.PreconsolidationPressure;
                KRATOS_EXPECT_LE(cap(surface, p, q(state)), pc + 1.e-9);
                KRATOS_EXPECT_NEAR(.01 * std::log(p / 100.) + .03 * std::log(pc / (100. * ocr)), 0., 1.e-12);
            }
            const auto p_critical = 100. * std::pow(ocr / critical_ocr, .75);
            KRATOS_EXPECT_NEAR(pressure(state), p_critical, 1.e-7);
            KRATOS_EXPECT_NEAR(q(state), 1.2 * p_critical, 1.e-7);
            KRATOS_EXPECT_NEAR(state.PreconsolidationPressure, critical_ocr * p_critical, 1.e-7);
            check_derivative(model, state, inc);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_DrainedTriaxialInverseFlow, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Constant radial effective stress 100. Invert the endpoint flow at p=115, q=45.
    for (const auto surface : surfaces) {
        const CamClay model(make_properties(), surface);
        const auto    pc             = cap(surface, 115., 45.);
        const auto    plastic_volume = .03 * std::log(pc / 120.);
        const auto    volume         = .01 * std::log(1.15) + plastic_volume;
        const auto    eta            = 45. / 115.;
        const auto    shear =
            45. / 15000. +
            plastic_volume / (surface == Surface::Original ? 1.2 - eta : (1.44 - eta * eta) / (2 * eta));
        auto inc = hydro(-volume / 3. + shear / 2.);
        inc[0] -= 1.5 * shear;
        const auto result = model.Integrate({hydro(-100.), 120.}, inc).UpdatedState;
        KRATOS_EXPECT_NEAR(pressure(result), 115., 1.e-9);
        KRATOS_EXPECT_NEAR(q(result), 45., 1.e-9);
        KRATOS_EXPECT_NEAR(result.PreconsolidationPressure, pc, 1.e-9);
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_MixedIncrementsAndTangents, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto elastic = UblasUtilities::CreateVector({-.001, .0001, .0002, .001, -.002, .001});
    const auto plastic = UblasUtilities::CreateVector({-.012, .004, .003, .032, -.005, .007});
    const auto change  = UblasUtilities::CreateVector({.002, -.006, .003, 0., .005, .016});
    const CamClay::State start{hydro(-100.), 150.};
    for (const auto surface : surfaces) {
        const CamClay model(make_properties(), surface);
        const auto    wet = model.Integrate(start, plastic).UpdatedState;
        const auto    dry = model.Integrate({start.Stress, 500.}, plastic).UpdatedState;
        // Independent simultaneous solution in (p,q,pc,plastic shear).
        KRATOS_EXPECT_NEAR(wet.PreconsolidationPressure,
                           surface == Surface::Original ? 183.02355559981726 : 173.30082314579553, 1.e-9);
        KRATOS_EXPECT_NEAR(dry.PreconsolidationPressure,
                           surface == Surface::Original ? 492.6985164406374 : 484.6004121296712, 1.e-9);
        KRATOS_EXPECT_NEAR(wet.Stress[3], surface == Surface::Original ? 37.461393135509 : 49.578266707955, 1.e-9);
        check_derivative(model, start, elastic);
        check_derivative(model, start, plastic);
        check_derivative(model, {start.Stress, 500.}, plastic);
        check_derivative(model, wet, change);
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_SubstepCoverageAndSensitivity, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto           inc = UblasUtilities::CreateVector({-.049, .002, .001, .066, -.01, .008});
    const CamClay::State start{hydro(-100.), 150.};
    for (const auto surface : surfaces) {
        for (const auto constant_nu : {false, true}) {
            auto          props = make_properties(1., constant_nu);
            const CamClay model(props, surface);
            const auto    result = model.Integrate(start, inc).UpdatedState;
            auto          step   = start;
            for (int i = 0; i < 3; ++i)
                step = model.Integrate(step, inc / 3.).UpdatedState;
            KRATOS_EXPECT_VECTOR_NEAR(step.Stress, result.Stress, 1.e-9);
            KRATOS_EXPECT_NEAR(step.PreconsolidationPressure, result.PreconsolidationPressure, 1.e-9);
            check_derivative(model, start, inc);
            props.SetValue(GEO_MAX_NUMBER_OF_SUB_STEPS, 2);
            const CamClay limited(props, surface);
            KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)limited.Integrate(start, inc), "substeps");
            const auto retry = limited.Integrate(start, inc / 3.);
            KRATOS_EXPECT_VECTOR_NEAR(retry.UpdatedState.Stress,
                                      model.Integrate(start, inc / 3.).UpdatedState.Stress, 1.e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_ElasticShearDoesNotDependOnTheNumberOfPieces, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Proportional elastic path with a constant Poisson ratio. Integrating G ~ p along
    // p = p0 exp(volume/kappa) gives the shear stress in closed form.
    auto props = make_properties(1., true);
    props.SetValue(NORMAL_COMPRESSION_SLOPE, .1);
    const CamClay::State start{hydro(-100.), 2.e5};
    constexpr auto       shear = .005;
    for (const auto surface : surfaces) {
        const CamClay model(props, surface);
        for (const auto volume : {-.02000001, -.01999999, -.005, 1.e-9, .0009, .0011, .01999999,
                                  .02000001, .03999999, .04000001, .06}) {
            auto inc            = hydro(-volume / 3.);
            inc[3]              = shear;
            const auto result   = model.Integrate(start, inc).UpdatedState;
            const auto expected = 1.5 * .4 / 1.3 * shear * 100. * std::expm1(volume / .01) / volume;
            KRATOS_EXPECT_NEAR(result.Stress[3], expected, 1.e-10 * expected);
            KRATOS_EXPECT_NEAR(pressure(result), 100. * std::exp(volume / .01), 1.e-9);
            check_derivative(model, start, inc);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_PlasticStressIsNearlyContinuousAcrossPieceBoundaries,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A plastic increment is still a backward Euler step, so a change in the number of
    // pieces changes its error. Bound the jump at each boundary.
    auto props = make_properties(1., true);
    props.SetValue(NORMAL_COMPRESSION_SLOPE, .1);
    for (const auto surface : surfaces) {
        const CamClay        model(props, surface);
        const CamClay::State start{hydro(-100.), 110.};
        for (const auto volume : {.02, .04, .06}) {
            std::array<Vector, 2> stress;
            for (int i = 0; i < 2; ++i) {
                auto inc  = hydro(-(volume + (i == 0 ? -1.e-8 : 1.e-8)) / 3.);
                inc[3]    = .01;
                stress[i] = model.Integrate(start, inc).UpdatedState.Stress;
            }
            KRATOS_EXPECT_LT(norm_2(stress[1] - stress[0]), .02 * norm_2(stress[0]));
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_InvarianceAndLowPressure, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto inc      = UblasUtilities::CreateVector({-.012, .004, .003, .032, -.005, .007});
    const auto permuted = UblasUtilities::CreateVector({.004, .003, -.012, -.005, .007, .032});
    for (const auto surface : surfaces) {
        const CamClay        model(make_properties(), surface);
        const CamClay::State start{hydro(-100.), 150.};
        const auto           ref     = model.Integrate(start, inc);
        const auto           rotated = model.Integrate(start, permuted);
        const auto&          s       = ref.UpdatedState.Stress;
        const auto expected = UblasUtilities::CreateVector({s[1], s[2], s[0], s[4], s[5], s[3]});
        KRATOS_EXPECT_VECTOR_NEAR(rotated.UpdatedState.Stress, expected, 1.e-10);
        for (const auto scale : {1.e-10, 1.e3, 1.e6}) {
            const CamClay scaled(make_properties(scale), surface);
            const auto    result  = scaled.Integrate({hydro(-100. * scale), 150. * scale}, inc);
            const Vector  stress  = result.UpdatedState.Stress / scale;
            const Matrix  tangent = result.Tangent / scale;
            KRATOS_EXPECT_VECTOR_NEAR(stress, s, 1.e-9);
            KRATOS_EXPECT_MATRIX_NEAR(tangent, ref.Tangent, 1.e-8);
            KRATOS_EXPECT_NEAR(result.UpdatedState.PreconsolidationPressure / scale,
                               ref.UpdatedState.PreconsolidationPressure, 1.e-9);
        }
        const auto large_ocr = model.Integrate({start.Stress, 1.e8}, inc);
        KRATOS_EXPECT_NEAR(large_ocr.UpdatedState.PreconsolidationPressure, 1.e8, 1.e-6);
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_InvalidInputDoesNotChangeState, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const CamClay::State start{hydro(-100.), 120.};
    for (const auto surface : surfaces) {
        auto          props = make_properties();
        const CamClay model(props, surface);
        auto          invalid = hydro(0.);
        invalid[4]            = std::numeric_limits<double>::quiet_NaN();
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate(start, invalid), "finite");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({hydro(1.), 120.}, hydro(0.)),
                                          "positive mean");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({hydro(-121.), 120.}, hydro(0.)), "outside");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate(start, hydro(-10.)), "substeps");
        const auto result = model.Integrate(start, hydro(0.)).UpdatedState;
        KRATOS_EXPECT_VECTOR_EQ(result.Stress, start.Stress);
        KRATOS_EXPECT_EQ(result.PreconsolidationPressure, start.PreconsolidationPressure);
        props.SetValue(POISSON_RATIO, .3);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)CamClay(props, surface), "exactly one");
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_ModifiedDryReturnAtHighStressRatio, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Isotropic unloading with a nonzero initial shear. At the returned state q/(M p) > 23.
    // The reference also satisfies the separate backward Euler shear and cap equations.
    const CamClay        model(make_properties(), Surface::Modified);
    const CamClay::State initial{UblasUtilities::CreateVector({-1., -1., -1., 3.1, 0., 0.}), 100.};
    const auto           increment = hydro(.006);
    const auto           response  = model.Integrate(initial, increment);
    const auto&          result    = response.UpdatedState;
    KRATOS_EXPECT_NEAR(pressure(result), .172193371751001, 1.e-12);
    KRATOS_EXPECT_NEAR(result.Stress[3], 2.852933915482574, 1.e-11);
    KRATOS_EXPECT_NEAR(result.PreconsolidationPressure, 98.64714050222203, 1.e-10);
    // An orthogonal shear perturbation leaves q unchanged to first order.
    KRATOS_EXPECT_NEAR(response.Tangent(4, 4), 5000. * result.Stress[3] / initial.Stress[3], 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(CamClay_NearlyCriticalMccAfterElasticShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A few ulps of accumulated mean pressure drift can collapse the dry-side bracket.
    const CamClay model(make_properties(), Surface::Modified);
    const auto    inc = UblasUtilities::CreateVector({-.001, .0005, .0005, 0., 0., 0.});
    for (const auto delta : {-3.e-13, 0., 3.e-13}) {
        const CamClay::State initial{
            UblasUtilities::CreateVector({-176. + delta, -62. + delta, -62. + delta, 0., 0., 0.}), 200.};
        const auto result = model.Integrate(initial, inc).UpdatedState;
        KRATOS_EXPECT_NEAR(pressure(result), 100., 1.e-10);
        KRATOS_EXPECT_NEAR(q(result), 120., 1.e-10);
        KRATOS_EXPECT_NEAR(result.PreconsolidationPressure, 200., 1.e-10);
        check_derivative(model, initial, inc);
    }
}

} // namespace Kratos::Testing
