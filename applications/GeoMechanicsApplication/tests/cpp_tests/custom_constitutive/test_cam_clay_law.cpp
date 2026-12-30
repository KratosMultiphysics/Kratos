// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/cam_clay_law.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/mat_variables.h"
#include "includes/stream_serializer.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

namespace Kratos::Testing
{
namespace
{
using Surface    = Geo::CamClay::Surface;
using Kinematics = Geo::CamClayLaw::Kinematics;

Properties cam_clay_card()
{
    Properties props(1);
    props.SetValue(CRITICAL_STATE_LINE, 1.2);
    props.SetValue(NORMAL_COMPRESSION_SLOPE, .04);
    props.SetValue(SWELLING_SLOPE, .01);
    props.SetValue(SHEAR_MODULUS, 5000.);
    props.SetValue(PRE_CONSOLIDATION_STRESS, 100.);
    props.SetValue(INITIAL_STRESS_VECTOR, UblasUtilities::CreateVector({-100., -100., -100., 0.}));
    return props;
}

Vector history(ConstitutiveLaw& rLaw)
{
    Vector result;
    return rLaw.GetValue(STATE_VARIABLES, result);
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(CamClayLaw_TrialRejectionRetryAndClone, KratosGeoMechanicsFastSuite)
{
    const auto props = cam_clay_card();
    for (const auto type : {Surface::Original, Surface::Modified}) {
        Geo::CamClayLaw             law(type, Kinematics::PlaneStrain);
        Vector                      stress = ZeroVector(4);
        Vector                      strain = ZeroVector(4);
        Matrix                      tangent;
        ConstitutiveLaw::Parameters parameters;
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(tangent);
        parameters.SetMaterialProperties(props);
        parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
        parameters.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        law.InitializeMaterialResponseCauchy(parameters);
        const auto initial = history(law);
        KRATOS_EXPECT_VECTOR_EQ(stress, props[INITIAL_STRESS_VECTOR]);

        strain[1] = -.003;
        law.CalculateMaterialResponseCauchy(parameters);
        const auto accepted   = stress;
        const auto derivative = tangent;
        strain[1]             = -.012;
        law.CalculateMaterialResponseCauchy(parameters);
        strain[1] = -2.;
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponseCauchy(parameters),
                                          "substeps");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.FinalizeMaterialResponseCauchy(parameters),
                                          "substeps");
        KRATOS_EXPECT_VECTOR_EQ(history(law), initial);
        strain[1] = -.003;
        law.CalculateMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_VECTOR_EQ(stress, accepted);
        KRATOS_EXPECT_MATRIX_EQ(tangent, derivative);

        // The most recent trial is not necessarily the one the global solver accepts.
        strain[1] = -.01;
        law.CalculateMaterialResponseCauchy(parameters);
        strain[1] = -.003;
        law.FinalizeMaterialResponseCauchy(parameters);
        const auto committed = history(law);
        KRATOS_EXPECT_GT(committed[3], 100.);
        Vector finalized;
        law.GetValue(CAUCHY_STRESS_VECTOR, finalized);
        KRATOS_EXPECT_VECTOR_EQ(finalized, accepted);

        auto clone = law.Clone();
        KRATOS_EXPECT_VECTOR_EQ(history(*clone), committed);
        strain[1] = -.006;
        clone->FinalizeMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_GT(history(*clone)[3], committed[3]);
        KRATOS_EXPECT_VECTOR_EQ(history(law), committed);

        StreamSerializer serializer;
        serializer.save("Clay", clone);
        ConstitutiveLaw::Pointer restored;
        serializer.load("Clay", restored);
        KRATOS_EXPECT_VECTOR_EQ(history(*restored), history(*clone));
        strain[1] = -.008;
        clone->CalculateMaterialResponseCauchy(parameters);
        const auto uninterrupted = stress;
        restored->CalculateMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_VECTOR_EQ(stress, uninterrupted);
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClayLaw_StageImportRequiresMatchingState, KratosGeoMechanicsFastSuite)
{
    const ProcessInfo           info;
    const auto                  props = cam_clay_card();
    Geo::CamClayLaw             cc(Surface::Original, Kinematics::PlaneStrain);
    Geo::CamClayLaw             mcc(Surface::Modified, Kinematics::PlaneStrain);
    Geo::CamClayLaw             axisymmetric(Surface::Original, Kinematics::Axisymmetric);
    Vector                      stress = ZeroVector(4);
    Vector                      strain = ZeroVector(4);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetStrainVector(strain);
    parameters.SetStressVector(stress);
    parameters.SetMaterialProperties(props);
    cc.InitializeMaterialResponseCauchy(parameters);
    strain[1] = -.012;
    cc.FinalizeMaterialResponseCauchy(parameters);
    const auto state = history(cc);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(mcc.SetValue(STATE_VARIABLES, state, info), "Incompatible");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(axisymmetric.SetValue(STATE_VARIABLES, state, info),
                                      "Incompatible");
    Geo::CamClayLaw next(Surface::Original, Kinematics::PlaneStrain);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(next.SetValue(STATE_VARIABLES, ZeroVector(1), info),
                                      "Incompatible");
    auto invalid = state;
    invalid[3]   = -1.;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(next.SetValue(STATE_VARIABLES, invalid, info),
                                      "Incompatible");
    invalid[3] = 1.;
    next.SetValue(STATE_VARIABLES, invalid, info);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(next.InitializeMaterialResponseCauchy(parameters), "outside");
    next.SetValue(STATE_VARIABLES, state, info);
    strain.clear();
    stress.clear();
    next.InitializeMaterialResponseCauchy(parameters);
    next.FinalizeMaterialResponseCauchy(parameters);
    KRATOS_EXPECT_VECTOR_NEAR(history(next), state, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(CamClayLaw_ElementStressReplacesImportedStress, KratosGeoMechanicsFastSuite)
{
    const ProcessInfo info;
    const auto        props = cam_clay_card();
    for (const auto type : {Surface::Original, Surface::Modified}) {
        Geo::CamClayLaw             first(type, Kinematics::PlaneStrain);
        Vector                      stress = ZeroVector(4);
        Vector                      strain = ZeroVector(4);
        ConstitutiveLaw::Parameters parameters;
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetMaterialProperties(props);
        first.InitializeMaterialResponseCauchy(parameters);
        strain[1] = -.012;
        first.FinalizeMaterialResponseCauchy(parameters);
        const auto state = history(first);
        strain.clear();

        Geo::CamClayLaw next(type, Kinematics::PlaneStrain);
        next.SetValue(STATE_VARIABLES, state, info);
        const auto replaced = UblasUtilities::CreateVector({-60., -80., -60., 0.});
        stress              = replaced;
        next.InitializeMaterialResponseCauchy(parameters);
        Vector adopted;
        next.GetValue(CAUCHY_STRESS_VECTOR, adopted);
        KRATOS_EXPECT_VECTOR_EQ(adopted, replaced);
        KRATOS_EXPECT_VECTOR_EQ(stress, replaced);
        KRATOS_EXPECT_EQ(history(next)[3], state[3]);

        Geo::CamClayLaw outside(type, Kinematics::PlaneStrain);
        outside.SetValue(STATE_VARIABLES, state, info);
        stress = UblasUtilities::CreateVector({-1000., -1000., -1000., 0.});
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(outside.InitializeMaterialResponseCauchy(parameters), "outside");
    }
}

KRATOS_TEST_CASE_IN_SUITE(CamClayLaw_OnlySmallStrainEffectiveStress, KratosGeoMechanicsFastSuite)
{
    const ProcessInfo    info;
    const Geometry<Node> geometry;
    Geo::CamClayLaw      law(Surface::Original, Kinematics::PlaneStrain);
    auto                 props = cam_clay_card();
    KRATOS_EXPECT_EQ(law.Check(props, geometry, info), 0);
    props.SetValue(USE_HENCKY_STRAIN, true);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(props, geometry, info), "infinitesimal");
    props.SetValue(USE_HENCKY_STRAIN, false);
    props.SetValue(GEO_DRAINAGE_TYPE, "UNDRAINED");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(props, geometry, info), "FULLY_COUPLED");
    props.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    props.SetValue(PRE_CONSOLIDATION_STRESS, -100.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(props, geometry, info), "PRE_CONSOLIDATION_STRESS");
}

} // namespace Kratos::Testing
