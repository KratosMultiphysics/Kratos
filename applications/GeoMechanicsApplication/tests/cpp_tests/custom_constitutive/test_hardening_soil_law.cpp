// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/hardening_soil_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/ublas_utilities.h"
#include "hardening_soil_test_utilities.h"
#include "includes/kratos_components.h"
#include "includes/stream_serializer.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <cmath>
#include <limits>
#include <memory>

namespace Kratos::Testing
{
namespace
{
Vector GetVector(ConstitutiveLaw& rLaw, const Variable<Vector>& rVariable)
{
    auto result = Vector{};
    rLaw.GetValue(rVariable, result);
    return result;
}

struct MaterialPoint {
    explicit MaterialPoint(std::size_t Size = 4)
        : mStress(ZeroVector(Size)), mStrain(ZeroVector(Size)), mTangent(ZeroMatrix(Size, Size))
    {
        mStress[0] = mStress[1] = mStress[2] = -100.;
        mParameters.SetStrainVector(mStrain);
        mParameters.SetStressVector(mStress);
        mParameters.SetConstitutiveMatrix(mTangent);
        mParameters.SetMaterialProperties(mProperties);
        mParameters.SetProcessInfo(mProcessInfo);
    }

    void Initialize(ConstitutiveLaw& rLaw, const Vector& rHistory = {})
    {
        rLaw.InitializeMaterial(mProperties, Geometry<Node>{}, Vector{});
        rLaw.SetValue(STATE_VARIABLES, rHistory, mProcessInfo);
        rLaw.InitializeMaterialResponseCauchy(mParameters);
    }

    void Calculate(ConstitutiveLaw& rLaw, bool Stress, bool Tangent)
    {
        mParameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, Stress);
        mParameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, Tangent);
        rLaw.CalculateMaterialResponseCauchy(mParameters);
    }

    void Commit(ConstitutiveLaw& rLaw)
    {
        // UPw elements finalize with neither output flag set.
        mParameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, false);
        mParameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
        rLaw.FinalizeMaterialResponseCauchy(mParameters);
    }

    Properties                  mProperties = MakeHostunProperties();
    ProcessInfo                 mProcessInfo;
    ConstitutiveLaw::Parameters mParameters;
    Vector                      mStress;
    Vector                      mStrain;
    Matrix                      mTangent;
};
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_Features, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto check = [](ConstitutiveLaw& rLaw, const ConstitutiveLawDimension& rDimension) {
        auto features = ConstitutiveLaw::Features{};
        rLaw.GetLawFeatures(features);
        rLaw.GetLawFeatures(features);
        KRATOS_EXPECT_EQ(features.GetStrainMeasures().size(), 1);
        KRATOS_EXPECT_EQ(features.GetStrainMeasures().at(0), rLaw.GetStrainMeasure());
        KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::ISOTROPIC));
        KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::INFINITESIMAL_STRAINS));
        KRATOS_EXPECT_TRUE(features.GetOptions().Is(rDimension.GetSpatialType()));
        KRATOS_EXPECT_EQ(features.GetSpaceDimension(), rDimension.GetDimension());
        KRATOS_EXPECT_EQ(features.GetStrainSize(), rDimension.GetStrainSize());
        KRATOS_EXPECT_EQ(rLaw.GetStrainMeasure(), ConstitutiveLaw::StrainMeasure_Infinitesimal);
        KRATOS_EXPECT_EQ(rLaw.GetStressMeasure(), ConstitutiveLaw::StressMeasure_Cauchy);
        KRATOS_EXPECT_TRUE(rLaw.IsIncremental());
        KRATOS_EXPECT_TRUE(rLaw.RequiresInitializeMaterialResponse());
        KRATOS_EXPECT_TRUE(rLaw.RequiresFinalizeMaterialResponse());
        KRATOS_EXPECT_TRUE(rLaw.Has(STATE_VARIABLES));
        KRATOS_EXPECT_TRUE(rLaw.Has(CAUCHY_STRESS_VECTOR));
        KRATOS_EXPECT_FALSE(rLaw.Has(DISPLACEMENT));
        auto properties = MakeHostunProperties();
        KRATOS_EXPECT_EQ(rLaw.Check(properties, Geometry<Node>{}, ProcessInfo{}), 0);
        properties.SetValue(GEO_HS_FAILURE_RATIO, 1.);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            static_cast<void>(rLaw.Check(properties, Geometry<Node>{}, ProcessInfo{})),
            "GEO_HS_FAILURE_RATIO");
    };
    auto plane   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    auto spatial = HardeningSoilLaw{std::make_unique<ThreeDimensional>()};
    check(plane, PlaneStrain{});
    check(spatial, ThreeDimensional{});
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_InitialData, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto law        = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    auto point      = MaterialPoint{};
    auto parameters = ConstitutiveLaw::Parameters{};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.InitializeMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil material properties");
    parameters.SetMaterialProperties(point.mProperties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.InitializeMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil strain vector");
    parameters.SetStrainVector(point.mStrain);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.InitializeMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil stress vector");
    KRATOS_EXPECT_TRUE(GetVector(law, STATE_VARIABLES).empty());

    point.Initialize(law);
    auto unused = ConstitutiveLaw::Parameters{};
    law.InitializeMaterialResponseCauchy(unused);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), point.mStress, 0.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_InitOverflow, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The stress components are finite but their sum for the cap overflows.
    // Check both ordinary and small reference pressures.
    for (const double scale : {1.0, 1.e-6}) {
        auto law              = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
        auto point            = MaterialPoint{};
        point.mProperties     = MakeHostunProperties(scale);
        const double pressure = std::numeric_limits<double>::max() / 2.0;
        point.mStress[0] = point.mStress[1] = point.mStress[2] = -pressure;
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Initialize(law), "initial stress");
        KRATOS_EXPECT_TRUE(GetVector(law, STATE_VARIABLES).empty());

        point.mStress[0] = point.mStress[1] = point.mStress[2] = -100.0 * scale;
        law.InitializeMaterialResponseCauchy(point.mParameters);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), point.mStress, 0.0);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_TangentRange, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // With m = 1, Eur = 600 p and Dxx,xx = 10 Eur / 9. The first case
    // overflows only the stiffness matrix, the second already overflows Eur.
    const double limit = std::numeric_limits<double>::max() / 600.0;
    for (const double pressure : {0.95 * limit, 2.0 * limit}) {
        auto law   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
        auto point = MaterialPoint{};
        point.mProperties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.0);
        point.mStress[0] = point.mStress[1] = point.mStress[2] = -pressure;
        point.Initialize(law);
        const auto history = GetVector(law, STATE_VARIABLES);

        KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Calculate(law, true, true),
                                          "Invalid Hardening Soil tangent");
        KRATOS_EXPECT_MATRIX_NEAR(point.mTangent, ZeroMatrix(4, 4), 0.0);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 0.0);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_OutputBuffers, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto law   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    auto point = MaterialPoint{};
    point.Initialize(law);
    auto parameters = ConstitutiveLaw::Parameters{};
    law.CalculateMaterialResponseCauchy(parameters);
    parameters.SetMaterialProperties(point.mProperties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.FinalizeMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil strain vector");
    parameters.SetStrainVector(point.mStrain);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil stress vector");
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, false);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponseCauchy(parameters),
                                      "Missing Hardening Soil constitutive matrix");

    parameters.SetConstitutiveMatrix(point.mTangent);
    law.CalculateMaterialResponseCauchy(parameters);
    KRATOS_EXPECT_TRUE(point.mTangent(0, 0) > 0.);
    auto stress_only = ConstitutiveLaw::Parameters{};
    stress_only.SetStrainVector(point.mStrain);
    stress_only.SetStressVector(point.mStress);
    stress_only.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponseCauchy(stress_only),
                                      "Missing Hardening Soil material properties");
    stress_only.SetMaterialProperties(point.mProperties);
    point.mStress.clear();
    law.CalculateMaterialResponseCauchy(stress_only);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, GetVector(law, CAUCHY_STRESS_VECTOR), 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_OutputFlags, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto point       = MaterialPoint{};
    auto law         = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    point.mStrain[0] = -0.003;
    point.Initialize(law);
    const auto initial = point.mStress;
    const auto history = GetVector(law, STATE_VARIABLES);
    point.mStrain[0] -= 0.001;
    point.Calculate(law, false, false);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, initial, 1.e-12);
    KRATOS_EXPECT_MATRIX_NEAR(point.mTangent, ZeroMatrix(4, 4), 1.e-12);
    point.Calculate(law, false, true);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, initial, 1.e-12);
    const auto tangent = point.mTangent;
    KRATOS_EXPECT_TRUE(tangent(0, 0) > 0.);
    point.mTangent.clear();
    point.Calculate(law, true, false);
    const auto trial = point.mStress;
    KRATOS_EXPECT_TRUE(trial[0] < initial[0]);
    KRATOS_EXPECT_MATRIX_NEAR(point.mTangent, ZeroMatrix(4, 4), 1.e-12);
    point.Calculate(law, true, true);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, trial, 1.e-9);
    KRATOS_EXPECT_MATRIX_NEAR(point.mTangent, tangent, 1.e-7);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 1.e-12);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), initial, 1.e-12);
    // A later rejected iterate must not become the accepted solution. It can
    // refine the local steps, which moves the stress within the error tolerance.
    point.mStrain[0] -= 0.001;
    point.Calculate(law, true, true);
    point.mStrain[0] += 0.001;
    point.Commit(law);
    const auto accepted = GetVector(law, STATE_VARIABLES);
    KRATOS_EXPECT_TRUE(accepted[0] > history[0]);
    KRATOS_EXPECT_TRUE(accepted[1] > history[1]);
    const auto stress = GetVector(law, CAUCHY_STRESS_VECTOR);
    KRATOS_EXPECT_VECTOR_NEAR(stress, trial, 2.e-3 * norm_inf(trial));
    point.Commit(law);
    point.Calculate(law, true, false);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, stress, 1.e-9);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), accepted, 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_Rollback, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto point = MaterialPoint{};
    point.mProperties.SetValue(GEO_PRECONSOLIDATION_STRESS, 150.);
    auto law = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    point.Initialize(law);
    auto       p_control = law.Clone();
    const auto initial   = point.mStress;
    const auto history   = GetVector(law, STATE_VARIABLES);
    point.mStrain        = UblasUtilities::CreateVector({0.01, 0.01, 0.01, 0.});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Calculate(law, true, true), "subdivision");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Commit(law), "subdivision");
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 1.e-12);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), initial, 1.e-12);
    point.mStrain = UblasUtilities::CreateVector({-0.002, 0., 0., 0.});
    point.Commit(law);
    point.Commit(*p_control);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR),
                              GetVector(*p_control, CAUCHY_STRESS_VECTOR), 1.e-8);
    const auto expected_history = GetVector(*p_control, STATE_VARIABLES);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), expected_history, 1.e-11);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_TrialOverflow, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto law   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    auto point = MaterialPoint{};
    point.Initialize(law);
    const auto initial = point.mStress;
    const auto history = GetVector(law, STATE_VARIABLES);

    // The strain is finite but its product with the shear modulus overflows.
    point.mStrain[3] = 1.e305;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Calculate(law, true, false), "Nonfinite stress");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Commit(law), "Nonfinite stress");
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, initial, 0.0);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), initial, 0.0);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 0.0);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_CutOffHistory, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto point = MaterialPoint{};
    point.mProperties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    point.mProperties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    point.mProperties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.8);
    point.mProperties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 0.805);
    // Rotate peak stress in the xy plane. Subtracting two accumulated strains
    // can leave a nonzero trace at the scale of the first (larger) increment.
    const double gap    = 353.7132037454109 - 150.;
    const double c      = std::cos(MathUtils<>::DegreesToRadians(4.));
    const double s      = std::sin(MathUtils<>::DegreesToRadians(4.));
    const double xx     = -150. - gap * c * c;
    const double yy     = -150. - gap * s * s;
    const auto   stress = UblasUtilities::CreateVector({xx, yy, -100., -gap * s * c});
    point.mStress       = stress;
    auto law            = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    point.Initialize(law);
    const double d      = std::sin(MathUtils<>::DegreesToRadians(10.));
    const double volume = -std::log1p((0.8 - 0.805) / 1.805);
    const double first  = -0.5 * volume * (1. - d) / d;
    for (const double slip : {0., 5.e-5, 1.e-4, 1.5e-4, 2.e-4}) {
        const double axial = first - slip;
        const double shear = 2. * axial * c * s;
        point.mStrain[0]   = axial * c * c;
        point.mStrain[1]   = axial * s * s;
        point.mStrain[2]   = volume - axial;
        point.mStrain[3]   = shear;
        point.Commit(law);
        KRATOS_EXPECT_EQ(GetVector(law, STATE_VARIABLES)[2], 0.805);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), stress, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_StageTransfer, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto point = MaterialPoint{};
    point.mProperties.SetValue(GEO_PRECONSOLIDATION_STRESS, 110.);
    point.mProperties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.89);
    point.mProperties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 1.);
    auto original = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    point.Initialize(original);
    point.mStrain[0] = -0.004;
    point.Calculate(original, true, true);
    point.Commit(original);
    const auto history = GetVector(original, STATE_VARIABLES);
    KRATOS_EXPECT_TRUE(history[1] > 110.);
    KRATOS_EXPECT_NEAR(history[2], 1.89 * std::exp(-0.004) - 1., 1.e-12);

    // A finite prescribed cap only applies to virgin initialization. The new
    // stage has a new strain origin and a cap larger than the original input.
    auto       stage   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    const auto initial = point.mStress;
    point.mStrain.clear();
    point.Initialize(stage, history);
    point.Calculate(stage, true, true);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, initial, 1.e-8);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(stage, STATE_VARIABLES), history, 1.e-12);
    for (const double increment : {0.0002, 0.0001, 0., -0.001}) {
        point.mStrain[0] = increment;
        point.Commit(stage);
        point.mStrain[0] = -0.004 + increment;
        point.Commit(original);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(stage, CAUCHY_STRESS_VECTOR),
                                  GetVector(original, CAUCHY_STRESS_VECTOR), 1.e-6);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(stage, STATE_VARIABLES),
                                  GetVector(original, STATE_VARIABLES), 5.e-11);
    }
    KRATOS_EXPECT_TRUE(GetVector(stage, STATE_VARIABLES)[1] > history[1]);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_InvalidHistory, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto point = MaterialPoint{};
    auto law   = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    point.Initialize(law);
    const auto initial = GetVector(law, STATE_VARIABLES);
    const auto check   = [&](const Vector& rHistory) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            law.SetValue(STATE_VARIABLES, rHistory, point.mProcessInfo), "STATE_VARIABLES");
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), initial, 1.e-12);
    };
    check(ZeroVector(2));
    check(ZeroVector(4));
    check(UblasUtilities::CreateVector({-0.1, 100., 0.}));
    check(UblasUtilities::CreateVector({0., 99., 0.}));
    check(UblasUtilities::CreateVector({0., 100., 0.9}));
    check(UblasUtilities::CreateVector({std::numeric_limits<double>::quiet_NaN(), 100., 0.}));
    check(UblasUtilities::CreateVector({0., std::numeric_limits<double>::infinity(), 0.}));
    point.mStress[0] = -200.;
    auto       stage = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    const auto small = UblasUtilities::CreateVector({0., 300., 0.});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Initialize(stage, small), "STATE_VARIABLES");
    point.Initialize(stage);
    KRATOS_EXPECT_TRUE(GetVector(stage, STATE_VARIABLES)[0] > 0.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_RegisteredCloneAndRestart, KratosGeoMechanicsFastSuite)
{
    for (const auto size : {4u, 6u}) {
        const auto name  = size == 4 ? "GeoHardeningSoilLawPlaneStrain" : "GeoHardeningSoilLaw3D";
        auto       p_law = KratosComponents<ConstitutiveLaw>::Get(name).Clone();
        auto       point = MaterialPoint{size};
        point.mProperties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.89);
        point.mProperties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 1.0);
        point.Initialize(*p_law);
        point.mStrain[0] = -0.003;
        point.mStrain[3] = -0.0002;
        if (size == 6) point.mStrain[5] = 0.0003;
        point.Commit(*p_law);
        const auto peak = GetVector(*p_law, STATE_VARIABLES);
        KRATOS_EXPECT_TRUE(peak[0] > 0.);
        KRATOS_EXPECT_TRUE(peak[1] > 100.);
        auto p_clone    = p_law->Clone();
        auto serializer = StreamSerializer{};
        serializer.save("Law", p_law);
        ConstitutiveLaw::Pointer p_loaded;
        serializer.load("Law", p_loaded);
        KRATOS_EXPECT_EQ(p_loaded->GetStrainSize(), size);
        KRATOS_EXPECT_EQ(p_loaded->WorkingSpaceDimension(), size == 4 ? 2u : 3u);

        // Unload, reload and advance both mechanisms on all three copies.
        for (const double axial : {-0.0028, -0.0029, -0.003, -0.004}) {
            point.mStrain[0]    = axial;
            const auto previous = GetVector(*p_law, STATE_VARIABLES);
            point.Commit(*p_law);
            for (auto& p_other : {p_clone, p_loaded}) {
                KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_other, STATE_VARIABLES), previous, 5.e-11);
                point.Calculate(*p_other, true, true);
                const auto stress = GetVector(*p_law, CAUCHY_STRESS_VECTOR);
                KRATOS_EXPECT_VECTOR_NEAR(point.mStress, stress, 1.e-6);
                point.Commit(*p_other);
                KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_other, STATE_VARIABLES),
                                          GetVector(*p_law, STATE_VARIABLES), 5.e-11);
            }
        }
        const auto end = GetVector(*p_law, STATE_VARIABLES);
        KRATOS_EXPECT_TRUE(end[0] > peak[0]);
        KRATOS_EXPECT_TRUE(end[1] > peak[1]);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_CloneBaseState, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto law = HardeningSoilLaw{std::make_unique<PlaneStrain>()};
    law.Set(ACTIVE, true);
    law.SetInitialState(Kratos::make_intrusive<InitialState>(2));
    auto p_copy = law.Clone();
    KRATOS_EXPECT_TRUE(p_copy->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_copy->HasInitialState());
    p_copy->Set(ACTIVE, false);
    KRATOS_EXPECT_TRUE(law.Is(ACTIVE));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_RechecksRestartHistory, KratosGeoMechanicsFastSuite)
{
    auto point = MaterialPoint{};
    auto p_law = KratosComponents<ConstitutiveLaw>::Get("GeoHardeningSoilLawPlaneStrain").Clone();
    point.Initialize(*p_law);
    point.mStrain[0] = -0.004;
    point.Commit(*p_law);
    const auto history    = GetVector(*p_law, STATE_VARIABLES);
    const auto stress     = GetVector(*p_law, CAUCHY_STRESS_VECTOR);
    auto       serializer = StreamSerializer{};
    serializer.save("Law", p_law);
    ConstitutiveLaw::Pointer p_restored;
    serializer.load("Law", p_restored);

    // Reducing E50 increases the minimum admissible shear history.
    point.mProperties.SetValue(GEO_HS_E50_REF, 19000.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Calculate(*p_restored, true, false), "STATE_VARIABLES");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_restored->InitializeMaterial(point.mProperties, Geometry<Node>{}, Vector{}),
        "STATE_VARIABLES");
    point.mProperties.SetValue(GEO_HS_E50_REF, 20000.);
    p_restored->InitializeMaterialResponseCauchy(point.mParameters);
    p_restored->SetValue(STATE_VARIABLES, history, point.mProcessInfo);
    point.Calculate(*p_restored, true, false);
    KRATOS_EXPECT_VECTOR_NEAR(point.mStress, stress, 1.e-8);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_restored, STATE_VARIABLES), history, 1.e-12);
    const auto& r_info = point.mProcessInfo;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_restored->SetValue(CAUCHY_STRESS_VECTOR, stress, r_info),
                                      "InitializeMaterialResponseCauchy");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_RegisteredCloneAndRestart, KratosGeoMechanicsFastSuite)
{
    for (const auto size : {4u, 6u}) {
        const auto name = size == 4 ? "GeoHardeningSoilSmallStrainLawPlaneStrain" : "GeoHardeningSoilSmallStrainLaw3D";
        auto p_law        = KratosComponents<ConstitutiveLaw>::Get(name).Clone();
        auto point        = MaterialPoint{size};
        point.mProperties = MakeHostunSmallStrainProperties();
        point.mProperties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.89);
        point.mProperties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 1.0);
        point.Initialize(*p_law);
        const auto original = GetVector(*p_law, STATE_VARIABLES);
        KRATOS_EXPECT_EQ(original.size(), size + 4);
        KRATOS_EXPECT_NEAR(original[size + 3], 2.8, 1.e-14);

        point.mStrain[0] = -5.e-5;
        point.mStrain[3] = 2.e-5;
        if (size == 6) point.mStrain[5] = 4.e-5;
        const auto initial_stress = point.mStress;
        point.Calculate(*p_law, false, true);
        KRATOS_EXPECT_VECTOR_NEAR(point.mStress, initial_stress, 0.);
        KRATOS_EXPECT_GT(norm_frobenius(point.mTangent), 0.);
        point.mTangent.clear();
        point.Calculate(*p_law, true, false);
        KRATOS_EXPECT_EQ(norm_frobenius(point.mTangent), 0.);
        const auto trial = point.mStress;
        point.mStrain[1] = std::numeric_limits<double>::quiet_NaN();
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Commit(*p_law), "Invalid Hardening Soil increment");
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_law, STATE_VARIABLES), original, 0.);
        point.mStrain[1] = 0.;
        point.Commit(*p_law);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_law, CAUCHY_STRESS_VECTOR), trial, 0.);
        const auto peak = GetVector(*p_law, STATE_VARIABLES);
        KRATOS_EXPECT_NEAR(peak[6], -1.e-5, 1.e-15);
        KRATOS_EXPECT_LT(peak[size + 3], original[size + 3]);

        auto p_clone    = p_law->Clone();
        auto serializer = StreamSerializer{};
        serializer.save("Law", p_law);
        ConstitutiveLaw::Pointer p_restored;
        serializer.load("Law", p_restored);
        for (const double change : {1.e-5, -4.e-6, 7.e-6, -0.0002}) {
            point.mStrain[0] += change;
            const auto history = GetVector(*p_law, STATE_VARIABLES);
            point.Calculate(*p_law, true, true);
            const auto stress  = point.mStress;
            const auto tangent = point.mTangent;
            point.Commit(*p_law);
            for (auto& p_copy : {p_clone, p_restored}) {
                KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_copy, STATE_VARIABLES), history, 0.);
                point.Calculate(*p_copy, true, true);
                KRATOS_EXPECT_VECTOR_NEAR(point.mStress, stress, 1.e-10);
                KRATOS_EXPECT_MATRIX_NEAR(point.mTangent, tangent, 1.e-7);
                point.Commit(*p_copy);
                KRATOS_EXPECT_VECTOR_NEAR(GetVector(*p_copy, STATE_VARIABLES),
                                          GetVector(*p_law, STATE_VARIABLES), 1.e-12);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_TrialRetryAtFootingReversal, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A 3D point on the first unload of a 3 m footing. Stress units are kPa.
    // The Newton trial would make I + H indefinite. The next converged
    // increment comes from equilibrium at a smaller prescribed step.
    // The cap is raised slightly to enclose the stress for the calibrated
    // aspect ratio. The unloading stays elastic.
    auto  law   = HardeningSoilSmallStrainLaw{std::make_unique<ThreeDimensional>()};
    auto  point = MaterialPoint{6};
    auto& props = point.mProperties;
    props.SetValue(GEO_HS_E50_REF, 16000.);
    props.SetValue(GEO_HS_EOED_REF, 10000.);
    props.SetValue(GEO_HS_EUR_REF, 70000.);
    props.SetValue(GEO_HS_G0_REF, 380000. / 2.4);
    props.SetValue(GEO_HS_GAMMA_0_7, 0.0006);
    props.SetValue(GEO_HS_FAILURE_RATIO, 0.92);
    props.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.51);
    props.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.05);
    props.SetValue(GEO_COHESION, 3.);
    props.SetValue(GEO_FRICTION_ANGLE, 36.5);
    props.SetValue(GEO_DILATANCY_ANGLE, 1.3);
    props.SetValue(K0_NC, 0.41);
    const auto stress =
        UblasUtilities::CreateVector({-118.14786803425433, -200.75843946849648, -317.92684580570597,
                                      -0.21557377640859343, 128.46795075011195, 0.33523715216604549});
    const auto history = UblasUtilities::CreateVector(
        {0.02814856230367997, 312., 0., -0.0016636680075429518, -0.002524786188907849,
         0.004188454196450801, 1.1217546442124745e-05, -0.010570099528433564, -2.1493329719098764e-05, 1.});
    point.mStress = stress;
    point.Initialize(law, history);
    const auto p_control = law.Clone();

    point.mStrain =
        UblasUtilities::CreateVector({-0.002484930392164536, 0.015393950244749174, -0.04213788927004616,
                                      0.19034576711999074, -3.2758258118797094, 0.6967799418340112});
    for (const bool tangent : {false, true}) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(point.Calculate(law, true, tangent),
                                          "Invalid HS-Small strain history");
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), stress, 0.);
        KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 0.);
    }

    point.mStrain = UblasUtilities::CreateVector({3.983073243957332e-06, 1.2817118089848592e-05,
                                                  3.243938146956556e-05, -4.395459209617842e-10,
                                                  -5.873972191942911e-05, -5.259276196143672e-07});
    point.Commit(law);
    point.Commit(*p_control);
    const auto expected =
        UblasUtilities::CreateVector({-112.39508593548408, -192.514008183158, -304.147939945967,
                                      -0.21563576354220726, 120.1841587333745, 0.26106800606897895});
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR), expected, 1.e-8);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, CAUCHY_STRESS_VECTOR),
                              GetVector(*p_control, CAUCHY_STRESS_VECTOR), 0.);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), GetVector(*p_control, STATE_VARIABLES), 0.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilLaw_LargerEarlierTrialOnlyRefines, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The law keeps the subdivision that a trial needed until the step is accepted. A larger
    // earlier trial, as in a rejected global step, may therefore refine a later one. The two
    // results differ within the error tolerance, and the refined one is at least as accurate.
    for (const bool small : {false, true}) {
        auto point          = MaterialPoint{6};
        point.mProperties   = small ? MakeHostunSmallStrainProperties() : MakeHostunProperties();
        const auto make_law = [&]() -> ConstitutiveLaw::Pointer {
            if (small)
                return std::make_shared<HardeningSoilSmallStrainLaw>(std::make_unique<ThreeDimensional>());
            return std::make_shared<HardeningSoilLaw>(std::make_unique<ThreeDimensional>());
        };
        const Vector step = UblasUtilities::CreateVector({-.00083, -.00027, .00031, .00061, -.00034, .00022});
        const auto initial = point.mStress;
        auto       p_law   = make_law();
        point.Initialize(*p_law);
        const auto p_reference = p_law->Clone();
        const auto history     = GetVector(*p_law, STATE_VARIABLES);
        const auto trial       = [&](const Vector& rStrain) {
            point.mStrain = rStrain;
            point.Calculate(*p_law, true, false);
            return Vector{point.mStress};
        };
        const auto first   = trial(step);
        const auto repeat  = trial(step);
        const auto large   = trial(20. * step);
        const auto refined = trial(step);
        KRATOS_EXPECT_VECTOR_EQ(first, repeat);
        KRATOS_EXPECT_VECTOR_EQ(refined, trial(step));
        KRATOS_EXPECT_VECTOR_EQ(GetVector(*p_law, STATE_VARIABLES), history);
        KRATOS_EXPECT_VECTOR_EQ(GetVector(*p_law, CAUCHY_STRESS_VECTOR), initial);

        for (int i = 1; i <= 1000; ++i) {
            point.mStrain = (i / 1000.) * step;
            point.Commit(*p_reference);
        }
        const auto   exact         = GetVector(*p_reference, CAUCHY_STRESS_VECTOR);
        const double first_error   = norm_inf(first - exact);
        const double refined_error = norm_inf(refined - exact);
        KRATOS_EXPECT_LE(refined_error, first_error);
        KRATOS_EXPECT_LE(norm_inf(refined - first), .003 * norm_inf(exact));

        // The accepted step resets the level, so the next step and a restart start afresh.
        point.Commit(*p_law);
        const auto p_restarted = make_law();
        point.mStress          = GetVector(*p_law, CAUCHY_STRESS_VECTOR);
        const auto start       = Vector{point.mStrain};
        point.Initialize(*p_restarted, GetVector(*p_law, STATE_VARIABLES));
        point.mStrain = start + step;
        point.Commit(*p_law);
        point.Commit(*p_restarted);
        KRATOS_EXPECT_VECTOR_EQ(GetVector(*p_restarted, CAUCHY_STRESS_VECTOR),
                                GetVector(*p_law, CAUCHY_STRESS_VECTOR));
        KRATOS_EXPECT_GT(norm_inf(large), norm_inf(first));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilSmallStrain_RejectsIncompatibleState, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto law          = HardeningSoilSmallStrainLaw{std::make_unique<PlaneStrain>()};
    auto point        = MaterialPoint{};
    point.mProperties = MakeHostunSmallStrainProperties();
    point.Initialize(law);
    const auto original = GetVector(law, STATE_VARIABLES);
    const auto set      = [&](const Vector& rHistory) {
        law.SetValue(STATE_VARIABLES, rHistory, point.mProcessInfo);
    };
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(set(ZeroVector(3)), "HS-Small STATE_VARIABLES");
    auto history = original;
    history[6]   = std::numeric_limits<double>::infinity();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(set(history), "HS-Small STATE_VARIABLES");
    history[6] = -4.e-5;
    history[7] = 0.99;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(set(history), "HS-Small STATE_VARIABLES");
    history[7] = 2.9;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(set(history), "Incompatible STATE_VARIABLES");
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), original, 0.);
    history[7] = 2.0;
    history[6] = -1.1;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(set(history), "HS-Small strain history");
    history[6] = -4.e-5;
    set(history);
    KRATOS_EXPECT_VECTOR_NEAR(GetVector(law, STATE_VARIABLES), history, 0.);
}
} // namespace Kratos::Testing
