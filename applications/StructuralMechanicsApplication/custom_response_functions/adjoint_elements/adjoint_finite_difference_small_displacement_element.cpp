// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Armin Geiser, https://github.com/armingeiser
//                   Daniel Baumgaertner, https://github.com/dbaumgaertner
//

#include <cmath>

#include "adjoint_finite_difference_small_displacement_element.h"
#include "structural_mechanics_application_variables.h"
#include "custom_response_functions/response_utilities/stress_response_definitions.h"
#include "includes/checks.h"
#include "utilities/geometry_utilities.h"
#include "utilities/math_utils.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "custom_elements/solid_elements/small_displacement.h"


namespace Kratos
{

template <class TPrimalElement>
void AdjointFiniteDifferencingSmallDisplacementElement<TPrimalElement>::CalculateStressDisplacementDerivative(const Variable<Vector>& rStressVariable,
                                                                                            Matrix& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY;

    // First check applicability of this function
    KRATOS_ERROR_IF(rStressVariable != STRESS_ON_GP)
        << "AdjointFiniteDifferencingSmallDisplacementElement::CalculateStressDisplacementDerivative: Invalid stress variable! Stress variable not supported for this element!" << std::endl;

    TracedStressType traced_stress_type = static_cast<TracedStressType>(this->GetValue(TRACED_STRESS_TYPE));
    KRATOS_ERROR_IF(traced_stress_type != TracedStressType::VON_MISES_STRESS)
        << "AdjointFiniteDifferencingSmallDisplacementElement::CalculateStressDisplacementDerivative: Invalid stress type! Stress type not supported for this element!" << std::endl;

    KRATOS_ERROR_IF(rCurrentProcessInfo.Has(NL_ITERATION_NUMBER))
        << "This stress displacement derivative computation is only usable for linear cases!" << std::endl;

    auto& r_primal_element = *this->mpPrimalElement;
    const auto& r_geometry = r_primal_element.GetGeometry();
    KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != 3)
        << "AdjointFiniteDifferencingSmallDisplacementElement::CalculateStressDisplacementDerivative: Invalid element dimension! Currently only 3D SmallDisplacementElements are supported!" << std::endl;

    std::vector<Vector> stresses;
    std::vector<Matrix> constitutive_matrices;
    r_primal_element.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, stresses, rCurrentProcessInfo);
    r_primal_element.CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, constitutive_matrices, rCurrentProcessInfo);

    const SizeType num_dofs = 3 * r_geometry.PointsNumber();
    rOutput.resize(num_dofs, stresses.size(), false);
    rOutput.clear();

    const auto integration_method = r_primal_element.GetIntegrationMethod();
    const auto& r_local_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);
    Matrix J0(3, 3), inv_J0(3, 3), DN_DX(r_geometry.PointsNumber(), 3), B(6, num_dofs);
    for (IndexType k = 0; k < stresses.size(); ++k) {
        // Use normal stress differences to avoid cancellation near hydrostatic stress.
        const auto& r_stress = stresses[k];
        const double xx_yy = r_stress[0] - r_stress[1];
        const double yy_zz = r_stress[1] - r_stress[2];
        const double zz_xx = r_stress[2] - r_stress[0];
        const double von_mises = std::hypot(
            std::hypot(xx_yy, yy_zz, zz_xx) / std::sqrt(2.0),
            std::sqrt(3.0) * std::hypot(r_stress[3], r_stress[4], r_stress[5]));

        // The norm is not differentiable at zero. Select its zero subgradient.
        if (von_mises == 0.0) {
            continue;
        }

        array_1d<double, 6> stress_gradient{
            0.5 * (xx_yy - zz_xx), 0.5 * (yy_zz - xx_yy), 0.5 * (zz_xx - yy_zz),
            3.0 * r_stress[3], 3.0 * r_stress[4], 3.0 * r_stress[5]};
        stress_gradient /= von_mises;

        // For linear small strains, d(sigma)/du = D B in the reference configuration.
        // Apply the chain rule locally without perturbing displacements on shared nodes.
        GeometryUtils::DirectJacobianOnInitialConfiguration(r_geometry, J0, k, integration_method);
        double det_J0 = 0.0;
        MathUtils<double>::InvertMatrix(J0, inv_J0, det_J0);
        GeometryUtils::ShapeFunctionsGradients(r_local_gradients[k], inv_J0, DN_DX);
        StructuralMechanicsElementUtilities::CalculateB(r_primal_element, DN_DX, B);
        const Vector strain_gradient = prod(trans(constitutive_matrices[k]), stress_gradient);
        noalias(column(rOutput, k)) = prod(trans(B), strain_gradient);
    }

    KRATOS_CATCH("")
}

template <class TPrimalElement>
int AdjointFiniteDifferencingSmallDisplacementElement<TPrimalElement>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY;

    int return_value = BaseType::Check(rCurrentProcessInfo);

    KRATOS_ERROR_IF_NOT(this->mpPrimalElement) << "Primal element pointer is nullptr!" << std::endl;

    const SizeType number_of_nodes = this->GetGeometry().size();
    const SizeType dimension = this->GetGeometry().WorkingSpaceDimension();

    // Check that the element's nodes contain all required SolutionStepData and Degrees of freedom
    for ( IndexType i = 0; i < number_of_nodes; i++ ) {
        const NodeType &rnode = this->GetGeometry()[i];
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT,rnode)

        KRATOS_CHECK_DOF_IN_NODE(ADJOINT_DISPLACEMENT_X, rnode)
        KRATOS_CHECK_DOF_IN_NODE(ADJOINT_DISPLACEMENT_Y, rnode)
        KRATOS_CHECK_DOF_IN_NODE(ADJOINT_DISPLACEMENT_Z, rnode)
    }

    // Verify that the constitutive law exists
    KRATOS_ERROR_IF_NOT(this->GetProperties().Has( CONSTITUTIVE_LAW )) << "Constitutive law not provided for property " << this->GetProperties().Id() << std::endl;

    // Verify that the constitutive law has the correct dimension
    const SizeType strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();
    if ( dimension == 2 ) {
        KRATOS_ERROR_IF( strain_size < 3 || strain_size > 4) << "Wrong constitutive law used. This is a 2D element! expected strain size is 3 or 4 (el id = ) " << this->Id() << std::endl;
    } else {
        KRATOS_ERROR_IF_NOT(strain_size == 6) << "Wrong constitutive law used. This is a 3D element! expected strain size is 6 (el id = ) "<<  this->Id() << std::endl;
    }

    return return_value;

    KRATOS_CATCH( "" );
}

template <class TPrimalElement>
void AdjointFiniteDifferencingSmallDisplacementElement<TPrimalElement>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
}

template <class TPrimalElement>
void AdjointFiniteDifferencingSmallDisplacementElement<TPrimalElement>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, BaseType);
}

template class AdjointFiniteDifferencingSmallDisplacementElement<SmallDisplacement>;

} // namespace Kratos.


