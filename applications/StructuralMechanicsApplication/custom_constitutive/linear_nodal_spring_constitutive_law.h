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

#pragma once

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class LinearNodalSpringConstitutiveLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Linear elastic law for a nodal spring (e.g. the NodalConcentratedElement)
 * @details The "strain" is the nodal displacement vector u and the "stress" is the spring force vector F.
 * The stiffness K is taken (per direction) from NODAL_DISPLACEMENT_STIFFNESS in the material properties:
 *   F = K * (u - u_0) + F_0
 * where u_0 and F_0 are the initial strain and stress of the InitialState (if any). This allows e.g. a staged
 * analysis to keep the force of the spring by setting the final force of the previous stage as initial stress.
 * The strain and stress vectors always have three components (x, y, z), also for 2D elements. This also holds for the
 * vectors of the InitialState, so a process that sets a Voigt-sized initial state (e.g. the SetInitialStateProcess)
 * must not be applied to nodal springs: in 3D this is detected, in 2D (Voigt size 3) it is not.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) LinearNodalSpringConstitutiveLaw : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(LinearNodalSpringConstitutiveLaw);

    [[nodiscard]] ConstitutiveLaw::Pointer Clone() const override;

    void GetLawFeatures(Features& rFeatures) override;

    SizeType WorkingSpaceDimension() override { return msStrainSize; }

    [[nodiscard]] SizeType GetStrainSize() const override { return msStrainSize; }

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return false; }

    void CalculateMaterialResponsePK2(Parameters& rValues) override;

    void ResetMaterial(const Properties&   rMaterialProperties,
                       const GeometryType& rElementGeometry,
                       const Vector&       rShapeFunctionsValues) override
    {
        // A linear spring has no internal variables to reset
    }

    int Check(const Properties&   rMaterialProperties,
              const GeometryType& rElementGeometry,
              const ProcessInfo&  rCurrentProcessInfo) const override;

private:
    static constexpr SizeType msStrainSize = 3;

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    }
}; // Class LinearNodalSpringConstitutiveLaw

} // namespace Kratos
