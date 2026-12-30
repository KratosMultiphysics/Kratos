// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Aron Noordam
//

#include "custom_constitutive/linear_nodal_spring_constitutive_law.h"
#include "includes/initial_state.h"
#include "structural_mechanics_application_variables.h"
#include "structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(LinearNodalSpringConstitutiveLaw_CalculatesForceAndStiffness_WithInitialState, KratosStructuralMechanicsFastSuite)
{
    LinearNodalSpringConstitutiveLaw law;

    Properties properties;
    properties[NODAL_DISPLACEMENT_STIFFNESS] = array_1d<double, 3>{2.0, 3.0, 4.0};

    const Vector initial_displacement(array_1d<double, 3>{1.0, 2.0, 3.0});
    const Vector initial_force(array_1d<double, 3>{10.0, 20.0, 30.0});
    law.SetInitialState(Kratos::make_intrusive<InitialState>(initial_displacement, initial_force));

    Vector displacement(array_1d<double, 3>{5.0, 6.0, 7.0});
    Vector force;
    Matrix stiffness;
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    parameters.SetStrainVector(displacement);
    parameters.SetStressVector(force);
    parameters.SetConstitutiveMatrix(stiffness);

    law.CalculateMaterialResponsePK2(parameters);

    // F = K * (u - u_0) + F_0
    const Vector expected_force(array_1d<double, 3>{2.0 * 4.0 + 10.0, 3.0 * 4.0 + 20.0, 4.0 * 4.0 + 30.0});
    KRATOS_EXPECT_VECTOR_NEAR(expected_force, parameters.GetStressVector(), 1e-12);

    Matrix expected_stiffness = ZeroMatrix(3, 3);
    expected_stiffness(0, 0) = 2.0;
    expected_stiffness(1, 1) = 3.0;
    expected_stiffness(2, 2) = 4.0;
    KRATOS_EXPECT_MATRIX_NEAR(expected_stiffness, parameters.GetConstitutiveMatrix(), 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(LinearNodalSpringConstitutiveLaw_CheckThrowsWithoutStiffness, KratosStructuralMechanicsFastSuite)
{
    const LinearNodalSpringConstitutiveLaw law;
    const Properties                 properties;
    const Geometry<Node>             geometry;
    const ProcessInfo                process_info;

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        law.Check(properties, geometry, process_info),
        "NODAL_DISPLACEMENT_STIFFNESS is not defined in the material properties");
}

KRATOS_TEST_CASE_IN_SUITE(LinearNodalSpringConstitutiveLaw_ThrowsForWrongStrainOrInitialStateSize, KratosStructuralMechanicsFastSuite)
{
    LinearNodalSpringConstitutiveLaw law;

    Properties properties;
    properties[NODAL_DISPLACEMENT_STIFFNESS] = array_1d<double, 3>{2.0, 3.0, 4.0};

    Vector force(3);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.SetStressVector(force);

    // A 2-component displacement
    Vector displacement_2d = ScalarVector(2, 1.0);
    parameters.SetStrainVector(displacement_2d);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponsePK2(parameters),
                                      "must have 3 components, but it has 2");

    // A Voigt-sized (3D) initial state, as e.g. set by the SetInitialStateProcess<3>
    Vector displacement = ScalarVector(3, 1.0);
    parameters.SetStrainVector(displacement);
    law.SetInitialState(Kratos::make_intrusive<InitialState>(ZeroVector(6), ZeroVector(6)));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.CalculateMaterialResponsePK2(parameters),
                                      "must have 3 components (an initial displacement and force), but they have 6 and 6");
}

} // namespace Kratos::Testing
