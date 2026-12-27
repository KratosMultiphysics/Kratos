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

// Project includes
#include "custom_constitutive/linear_nodal_spring_constitutive_law.h"
#include "includes/checks.h"
#include "includes/initial_state.h"
#include "includes/properties.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

ConstitutiveLaw::Pointer LinearNodalSpringConstitutiveLaw::Clone() const
{
    return Kratos::make_shared<LinearNodalSpringConstitutiveLaw>(*this);
}

void LinearNodalSpringConstitutiveLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mStrainSize     = msStrainSize;
    rFeatures.mSpaceDimension = msStrainSize;
}

void LinearNodalSpringConstitutiveLaw::CalculateMaterialResponsePK2(Parameters& rValues)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rValues.GetStrainVector().size() != msStrainSize)
        << "The strain (displacement) vector of the LinearNodalSpringConstitutiveLaw must have " << msStrainSize
        << " components, but it has " << rValues.GetStrainVector().size() << std::endl;

    const auto& r_stiffness = rValues.GetMaterialProperties()[NODAL_DISPLACEMENT_STIFFNESS];

    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        if (HasInitialState()) {
            const auto& r_initial_state = GetInitialState();
            KRATOS_ERROR_IF(r_initial_state.GetInitialStrainVector().size() != msStrainSize ||
                            r_initial_state.GetInitialStressVector().size() != msStrainSize)
                << "The initial strain and stress vectors of the LinearNodalSpringConstitutiveLaw must have "
                << msStrainSize << " components (an initial displacement and force), but they have "
                << r_initial_state.GetInitialStrainVector().size() << " and "
                << r_initial_state.GetInitialStressVector().size() << std::endl;
        }

        // The displacement with respect to the initial state: u - u_0
        Vector displacement = rValues.GetStrainVector();
        AddInitialStrainVectorContribution(displacement);

        // F = K * (u - u_0) + F_0
        auto& r_force = rValues.GetStressVector();
        r_force.resize(msStrainSize, false);
        for (IndexType i = 0; i < msStrainSize; ++i) {
            r_force[i] = r_stiffness[i] * displacement[i];
        }
        AddInitialStressVectorContribution(r_force);
    }

    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        auto& r_stiffness_matrix = rValues.GetConstitutiveMatrix();
        r_stiffness_matrix       = ZeroMatrix(msStrainSize, msStrainSize);
        for (IndexType i = 0; i < msStrainSize; ++i) {
            r_stiffness_matrix(i, i) = r_stiffness[i];
        }
    }

    KRATOS_CATCH("")
}

int LinearNodalSpringConstitutiveLaw::Check(const Properties&   rMaterialProperties,
                                      const GeometryType& rElementGeometry,
                                      const ProcessInfo&  rCurrentProcessInfo) const
{
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(NODAL_DISPLACEMENT_STIFFNESS))
        << "NODAL_DISPLACEMENT_STIFFNESS is not defined in the material properties (Id "
        << rMaterialProperties.Id() << ") of the LinearNodalSpringConstitutiveLaw" << std::endl;

    return 0;
}

} // namespace Kratos
