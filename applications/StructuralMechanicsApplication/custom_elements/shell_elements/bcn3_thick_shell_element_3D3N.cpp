// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Alejandro Cornejo
//
//

// System includes

// External includes

// Project includes

// Application includes
#include "bcn3_thick_shell_element_3D3N.h"

namespace Kratos
{

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
Element::Pointer BCN3ThickShellElement3D3N<IS_COROTATIONAL>::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes
    ) const
{
    KRATOS_TRY

    BCN3ThickShellElement3D3N::Pointer p_new_elem = Kratos::make_intrusive<BCN3ThickShellElement3D3N>
        (NewId, this->GetGeometry().Create(rThisNodes), this->pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));

    // Currently selected integration methods
    p_new_elem->SetIntegrationMethod(this->mThisIntegrationMethod);

    // The vector containing the constitutive laws
    p_new_elem->SetConstitutiveLawVector(this->mConstitutiveLawVector);

    return p_new_elem;

    KRATOS_CATCH("BCN3ThickShellElement3D3N::Clone")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCN3ThickShellElement3D3N<IS_COROTATIONAL>::save(
    Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCN3ThickShellElement3D3N<IS_COROTATIONAL>::load(
    Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
}

/***********************************************************************************/
/***********************************************************************************/

// Either corotational or linear
template class BCN3ThickShellElement3D3N<true>;
template class BCN3ThickShellElement3D3N<false>;

} // Namespace Kratos
