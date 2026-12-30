// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt

#include "custom_constitutive/soft_soil/soft_soil_law.h"
#include "geo_mechanics_application_variables.h"
#include "includes/stream_serializer.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include <limits>
#include <numbers>

namespace Kratos::Testing
{
namespace
{
using Model     = SoftSoilLaw::Model;
using Dimension = SoftSoilLaw::Dimension;

struct Point {
    SoftSoilLaw                 Law;
    Properties                  Props{1};
    ProcessInfo                 Info;
    ConstitutiveLaw::Parameters Values;
    Vector                      Stress  = ZeroVector(6);
    Vector                      Strain  = ZeroVector(6);
    Matrix                      Tangent = ZeroMatrix(6, 6);

    explicit Point(Model Type = Model::RateIndependent) : Law(Type, Dimension::ThreeD)
    {
        Props.SetValue(GEO_MODIFIED_COMPRESSION_INDEX, 0.105);
        Props.SetValue(GEO_MODIFIED_SWELLING_INDEX, 0.016);
        Props.SetValue(POISSON_RATIO, 0.25);
        Props.SetValue(GEO_COHESION, 0.);
        Props.SetValue(GEO_FRICTION_ANGLE, 30.);
        Props.SetValue(GEO_DILATANCY_ANGLE, 0.);
        Props.SetValue(GEO_COMPRESSION_CAP_SIZE, 1.65);
        if (Type == Model::Creep) {
            Props.SetValue(GEO_MODIFIED_CREEP_INDEX, 0.004);
            Props.SetValue(GEO_CREEP_REFERENCE_TIME, 1.);
        }
        Info.SetValue(DELTA_TIME, 1.);
        std::fill_n(Stress.begin(), 3, -100.);
        Values.SetMaterialProperties(Props);
        Values.SetProcessInfo(Info);
        Values.SetStrainVector(Strain);
        Values.SetStressVector(Stress);
        Values.SetConstitutiveMatrix(Tangent);
        Values.Set(ConstitutiveLaw::COMPUTE_STRESS);
        Values.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    }

    void Initialize() { Law.InitializeMaterialResponseCauchy(Values); }

    void Trial() { Law.CalculateMaterialResponseCauchy(Values); }

    void Commit()
    {
        Trial();
        Law.FinalizeMaterialResponseCauchy(Values);
    }

    double Read(const Variable<double>& rVariable)
    {
        double value = 0.;
        return Law.GetValue(rVariable, value);
    }
};
} // namespace

KRATOS_TEST_CASE_IN_SUITE(SoftSoilIsotropicVirginUnloadReload, KratosGeoMechanicsFastSuite)
{
    Point point;
    point.Initialize();
    std::fill_n(point.Strain.begin(), 3, -0.0035);
    point.Commit();
    const double pc = 100. * std::exp(0.1);
    KRATOS_EXPECT_NEAR(point.Stress[0], -pc, 1.e-10);
    KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE), pc, 1.e-10);
    KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CAP_STRAIN), 0.0089, 1.e-12);
    std::fill_n(point.Strain.begin(), 3, -0.0031);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -pc * std::exp(-0.075), 1.e-10);
    std::fill_n(point.Strain.begin(), 3, -0.0035);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -pc, 1.e-10);
    point.Info.SetValue(DELTA_TIME, 1.e8);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -pc, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilTriaxialCornersAndCombinedYield, KratosGeoMechanicsFastSuite)
{
    for (const double sign : {-1., 1.}) {
        Point point;
        point.Props.SetValue(GEO_PRECONSOLIDATION_STRESS, 500.);
        point.Initialize();
        point.Strain[0] = -sign * 0.04;
        point.Strain[1] = point.Strain[2] = sign * 0.02;
        point.Commit();
        const double q = 300. / (3. - sign * 0.5);
        KRATOS_EXPECT_NEAR(point.Stress[1] - point.Stress[0], sign * q, 1.e-9);
        KRATOS_EXPECT_NEAR(point.Stress[1], point.Stress[2], 1.e-10);
        KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CAP_STRAIN), 0., 1.e-13);
    }
    Point point;
    point.Stress[0] = -180.;
    point.Stress[1] = point.Stress[2] = -60.;
    point.Initialize();
    point.Strain[0] = -0.0043;
    point.Strain[1] = point.Strain[2] = 0.0017;
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -180. * std::exp(0.0009 / 0.105), 1.e-8);
    KRATOS_EXPECT_NEAR(point.Stress[0], 3. * point.Stress[1], 1.e-9);
    KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CAP_STRAIN), 0.0009 * 0.089 / 0.105, 1.e-11);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepTimeHistoryAndRetry, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Initialize();
    point.Strain[3] = 0.002;
    point.Trial();
    const auto first = point.Stress;
    point.Trial();
    KRATOS_EXPECT_VECTOR_NEAR(point.Stress, first, 1.e-12);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 0., 1.e-15);
    point.Strain[3] = 0.;
    point.Info.SetValue(DELTA_TIME, 0.);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -100., 1.e-12);
    point.Info.SetValue(DELTA_TIME, 0.25);
    Point clean(Model::Creep);
    clean.Initialize();
    clean.Info.SetValue(DELTA_TIME, 0.25);
    for (int i = 0; i < 4; ++i) {
        point.Commit();
        clean.Commit();
    }
    KRATOS_EXPECT_VECTOR_NEAR(point.Stress, clean.Stress, 1.e-12);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 1., 1.e-15);
    KRATOS_EXPECT_LT(-point.Stress[0], 100.);
    KRATOS_EXPECT_GT(point.Read(GEO_VOLUMETRIC_CREEP_STRAIN), 0.);
    point.Info.SetValue(DELTA_TIME, -1.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Commit(), "Invalid SSC DELTA_TIME");
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 1., 1.e-15);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepConstantStressAgeing, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Initialize();
    // Prescribe the exact strain for each short constant-stress interval.
    for (int i = 1; i <= 100; ++i) {
        point.Info.SetValue(DELTA_TIME, 0.02);
        std::fill_n(point.Strain.begin(), 3, -0.004 * std::log1p(i * 0.02) / 3.);
        point.Commit();
        KRATOS_EXPECT_NEAR(point.Stress[0], -100., 1.e-8);
    }
    KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE),
                       100. * std::pow(3., 0.004 / 0.089), 1.e-8);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 2., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepSerializationAndClone, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Initialize();
    point.Strain[4] = 0.002;
    point.Commit();
    auto             clone = point.Law.Clone();
    StreamSerializer serializer;
    serializer.save("Law", clone);
    ConstitutiveLaw::Pointer restored;
    serializer.load("Law", restored);
    KRATOS_EXPECT_EQ(restored->Info(), point.Law.Info());
    point.Strain[1] = -0.001;
    point.Commit();
    restored->CalculateMaterialResponseCauchy(point.Values);
    Vector stress;
    point.Law.GetValue(CAUCHY_STRESS_VECTOR, stress);
    KRATOS_EXPECT_VECTOR_NEAR(point.Stress, stress, 1.e-10);
    double time = 0.;
    KRATOS_EXPECT_NEAR(clone->GetValue(GEO_CREEP_TIME, time), 1., 1.e-12);
    KRATOS_EXPECT_NEAR(restored->GetValue(GEO_CREEP_TIME, time), 1., 1.e-12);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 2., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilRejectsInvalidHistoryAndIncompleteSteps, KratosGeoMechanicsFastSuite)
{
    Point point;
    point.Props.SetValue(OCR, 1.);
    point.Props.SetValue(POP, 0.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Initialize(), "Conflicting Soft Soil history inputs");
    Point limited(Model::Creep);
    limited.Props.SetValue(GEO_MAX_NUMBER_OF_SUB_STEPS, 1);
    limited.Initialize();
    limited.Strain[0] = -0.02;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(limited.Commit(), "substep limit");
    KRATOS_EXPECT_NEAR(limited.Read(GEO_CREEP_TIME), 0., 1.e-15);
    Point zero;
    zero.Stress = ZeroVector(6);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(zero.Initialize(),
                                      "positive initial effective mean compression");
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepHydrostaticRelaxation, KratosGeoMechanicsFastSuite)
{
    // Integrate dx/dt at fixed volume: p/p0=exp(-x/kappa), pc/pc0=exp(x/(lambda-kappa)).
    for (double days : {1.e-6, 1., 1000., 1.e6}) {
        for (double units : {1., 24., 86400.}) {
            Point point(Model::Creep);
            point.Props.SetValue(GEO_CREEP_REFERENCE_TIME, units);
            point.Info.SetValue(DELTA_TIME, days * units);
            point.Initialize();
            point.Commit();
            const double x = 0.004 * 0.016 / 0.105 * std::log1p(0.105 / 0.016 * days);
            KRATOS_EXPECT_NEAR(point.Stress[0], -100. * std::exp(-x / 0.016), 1.e-8);
            KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CREEP_STRAIN), x, 1.e-11);
            KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), days * units, 1.e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilK0AndVerticalHistory, KratosGeoMechanicsFastSuite)
{
    for (const double k : {0.43, 0.5, 0.55, 0.6}) {
        Point point;
        point.Props.Erase(GEO_COMPRESSION_CAP_SIZE);
        point.Props.SetValue(K0_NC, k);
        point.Stress[0] = point.Stress[2] = -100. * k;
        point.Initialize();
        point.Strain[1] = -0.021;
        point.Commit();
        KRATOS_EXPECT_NEAR(point.Stress[1], -100. * std::exp(0.2), 1.e-8);
        KRATOS_EXPECT_NEAR(point.Stress[0] / point.Stress[1], k, 1.e-10);
    }

    for (bool use_ocr : {true, false}) {
        Point point(Model::Creep);
        point.Props.Erase(GEO_COMPRESSION_CAP_SIZE);
        point.Props.SetValue(K0_NC, 0.5);
        point.Props.SetValue(K0_MAIN_DIRECTION, 1);
        point.Props.SetValue(use_ocr ? OCR : POP, use_ocr ? 1.4 : 40.);
        point.Stress[0] = point.Stress[2] = -50.;
        point.Initialize();
        // Previous NC stress (70,140,70) kPa. The cap intercept differs from 140.
        const double p = 280. / 3.;
        const double m = 1.6341342468849078;
        KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE), p + 4900. / (m * m * p), 1.e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilDiscreteTangentWithSubsteps, KratosGeoMechanicsFastSuite)
{
    for (auto type : {Model::RateIndependent, Model::Creep}) {
        Point point(type);
        point.Props.SetValue(GEO_DILATANCY_ANGLE, 3.);
        point.Info.SetValue(DELTA_TIME, 0.2);
        point.Initialize();
        // Mixed loading with rotating principal directions and active strength bound.
        const std::array<double, 6> strain{-0.023, -0.001, 0.018, -0.004, -0.003, 0.001};
        std::copy(strain.begin(), strain.end(), point.Strain.begin());
        point.Trial();
        const auto tangent = point.Tangent;
        point.Values.Reset(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        for (double h : {1.e-7, 1.e-8}) {
            for (std::size_t j = 0; j < 6; ++j) {
                point.Strain[j] = strain[j] + h;
                point.Trial();
                const auto plus = point.Stress;
                point.Strain[j] = strain[j] - h;
                point.Trial();
                for (std::size_t i = 0; i < 6; ++i) {
                    KRATOS_EXPECT_NEAR(tangent(i, j), (plus[i] - point.Stress[i]) / (2. * h), 2.e-4);
                }
                point.Strain[j] = strain[j];
            }
        }
        if (type == Model::Creep) {
            KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 0., 1.e-15);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilOneSidedHydrostaticCapSlopes, KratosGeoMechanicsFastSuite)
{
    Point point;
    point.Initialize();
    for (double volume : {-1.e-7, 1.e-7}) {
        std::fill_n(point.Strain.begin(), 3, -volume / 3.);
        point.Trial();
        const double slope = volume < 0. ? 0.016 : 0.105;
        KRATOS_EXPECT_NEAR(std::log(-point.Stress[0] / 100.) / volume, 1. / slope, 1.e-6);
        const double bulk = (point.Tangent(0, 0) + point.Tangent(0, 1) + point.Tangent(0, 2)) / 3.;
        KRATOS_EXPECT_NEAR(bulk, -point.Stress[0] / slope, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilNonCoaxialRateReference, KratosGeoMechanicsFastSuite)
{
    // Independent DOP853 integration of the continuous tensor rate equations (kPa, days).
    // SS remains on the cap, SSC evolves below the shear surface. Each path lasts two days.
    const std::array<std::array<double, 6>, 2> segments{
        {{0.003, 0.001, 0.001, 0.002, 0., 0.}, {0.001, 0.001, 0.002, 0., -0.0012, 0.0008}}};
    for (auto type : {Model::RateIndependent, Model::Creep}) {
        Point point(type);
        point.Initialize();
        constexpr int steps = 256;
        point.Info.SetValue(DELTA_TIME, 1. / steps);
        for (const auto& r_segment : segments) {
            for (int i = 0; i < steps; ++i) {
                for (std::size_t j = 0; j < 6; ++j)
                    point.Strain[j] -= r_segment[j] / steps;
                point.Commit();
            }
        }
        const std::array<double, 6> ss{112.471712306, 102.758796921, 109.710711370,
                                       4.856457692,   -4.171148669,  2.780765779};
        const std::array<double, 6> ssc{111.764814302, 102.140456184, 109.047586546,
                                        4.812179058,   -4.144278217,  2.762852145};
        const auto&                 r_reference = type == Model::Creep ? ssc : ss;
        for (std::size_t j = 0; j < 6; ++j) {
            KRATOS_EXPECT_NEAR(point.Stress[j], -r_reference[j], 0.005);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilValidatesInitializationAndStageHistory, KratosGeoMechanicsFastSuite)
{
    Point point;
    point.Props.SetValue(INITIAL_STRESS_VECTOR, point.Stress);
    point.Stress    = ZeroVector(6);
    point.Stress[1] = std::numeric_limits<double>::quiet_NaN();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Initialize(),
                                      "positive initial effective mean compression");
    point.Stress[1] = 0.;
    point.Strain[3] = std::numeric_limits<double>::infinity();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Initialize(), "Non-finite initial Soft Soil strain");
    point.Strain[3] = 0.;
    point.Initialize();
    KRATOS_EXPECT_NEAR(point.Stress[0], -100., 1.e-12);

    Vector state;
    point.Law.GetValue(STATE_VARIABLES, state);
    Point creep(Model::Creep);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(creep.Law.SetValue(STATE_VARIABLES, state, creep.Info),
                                      "Invalid Soft Soil stage history");
    creep.Props.SetValue(GEO_MODIFIED_CREEP_INDEX, 0.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(creep.Initialize(), "SSC creep index and reference time");
    point.Props.SetValue(GEO_MODIFIED_CREEP_INDEX, 0.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Trial(), "Creep properties are only valid for SSC");
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepResetAndTimeContract, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Initialize();
    point.Info.Erase(DELTA_TIME);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Trial(), "SSC requires DELTA_TIME");
    point.Info.SetValue(DELTA_TIME, 3.);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 3., 1.e-12);
    point.Law.ResetMaterial(point.Props, Geometry<Node>{}, Vector{});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Trial(), "Initialize Soft Soil");
    std::fill_n(point.Stress.begin(), 3, -70.);
    point.Initialize();
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 0., 1.e-14);
    KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CREEP_STRAIN), 0., 1.e-14);
    KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE), 70., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepResolvesRapidInitialRelaxation, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Props.SetValue(GEO_PRECONSOLIDATION_STRESS, 10.);
    point.Initialize();
    point.Commit();
    const double x = 0.004 * 0.016 / 0.105 * std::log1p(0.105 / 0.016 * std::pow(10., 0.089 / 0.004));
    KRATOS_EXPECT_NEAR(point.Stress[0], -100. * std::exp(-x / 0.016), 1.e-8);
    KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CREEP_STRAIN), x, 1.e-11);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 1., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepResolvesUnloadingRamp, KratosGeoMechanicsFastSuite)
{
    // An isotropic strain ramp from p = pc. Integration of the continuous
    // rate gives the relaxation solution with time multiplied by exprel(a).
    constexpr double volume = -0.004;
    constexpr double a      = (0.105 - 0.016) * volume / (0.004 * 0.016);
    const double x = 0.004 * 0.016 / 0.105 * std::log1p(0.105 / 0.016 * 5. * std::expm1(a) / a);
    const double expected_p  = 100. * std::exp((volume - x) / 0.016);
    const double expected_pc = 100. * std::exp(x / (0.105 - 0.016));
    for (const int steps : {1, 128}) {
        Point point(Model::Creep);
        point.Initialize();
        point.Info.SetValue(DELTA_TIME, 5. / steps);
        for (int i = 1; i <= steps; ++i) {
            std::fill_n(point.Strain.begin(), 3, -volume * i / (3. * steps));
            point.Commit();
        }
        const double tolerance = steps == 1 ? 0.2 : 0.001;
        KRATOS_EXPECT_NEAR(point.Stress[0], -expected_p, tolerance);
        KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE), expected_pc, tolerance);
        KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 5., 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilCreepStiffPowerDuringElasticReload, KratosGeoMechanicsFastSuite)
{
    Point point(Model::Creep);
    point.Props.SetValue(GEO_PRECONSOLIDATION_STRESS, 300.);
    point.Props.SetValue(GEO_MODIFIED_CREEP_INDEX, 4.e-7);
    point.Initialize();
    std::fill_n(point.Strain.begin(), 3, -0.0005);
    point.Commit();
    KRATOS_EXPECT_NEAR(point.Stress[0], -100. * std::exp(0.0015 / 0.016), 1.e-9);
    KRATOS_EXPECT_NEAR(point.Read(GEO_VOLUMETRIC_CREEP_STRAIN), 0., 1.e-14);
    KRATOS_EXPECT_NEAR(point.Read(GEO_CREEP_TIME), 1., 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SoftSoilDilatantShearWithHardeningOnARotatedFace, KratosGeoMechanicsFastSuite)
{
    // Exact path: scale all shifted principal stresses (150,100,50) by exp(0.07 t).
    // The MC plane stays active, q^2/P^2 = 3/4 and the cap flow direction is fixed.
    // Impose a positive shear multiplier 0.012 t as well as the cap/creep strain.
    constexpr double m2      = 1.65 * 1.65;
    constexpr double b       = 0.105 - 0.016;
    constexpr double rate    = 0.07 * b / 0.004;
    constexpr double sin_psi = 0.2;
    constexpr int    steps   = 128;
    for (const auto type : {Model::RateIndependent, Model::Creep}) {
        Point point(type);
        point.Props.SetValue(GEO_COHESION, 10. / std::sqrt(3.));
        point.Props.SetValue(GEO_DILATANCY_ANGLE, std::asin(sin_psi) * 180. / std::numbers::pi);
        point.Info.SetValue(DELTA_TIME, 1. / steps);
        std::fill_n(point.Stress.begin(), 3, -90.);
        point.Stress[5] = -50.;
        point.Initialize();
        for (int i = 1; i <= steps; ++i) {
            const double time     = static_cast<double>(i) / steps;
            const double pressure = 100. * std::exp(0.07 * time);
            const double elastic  = 0.016 * std::log((pressure - 10.) / 90.);
            const double x = type == Model::Creep ? 0.004 * std::log1p(std::expm1(rate * time) / rate)
                                                  : 0.07 * b * time;
            std::fill_n(point.Strain.begin(), 3, -(elastic + x) / 3.);
            point.Strain[0] += sin_psi * 0.012 * time;
            point.Strain[2] += sin_psi * 0.012 * time;
            point.Strain[5] = -(elastic * 1.25 / 1.5 + 3. * x / (m2 - 0.75) + 0.024 * time);
            point.Commit();
            for (std::size_t j = 0; j < 3; ++j) {
                KRATOS_EXPECT_NEAR(point.Stress[j], 10. - pressure, 3.e-5);
            }
            KRATOS_EXPECT_NEAR(point.Stress[5], -0.5 * pressure, 3.e-5);
            KRATOS_EXPECT_NEAR(point.Read(GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE),
                               100. * (1. + 0.75 / m2) * std::exp(x / b), 1.e-5);
        }
    }
}

} // namespace Kratos::Testing
