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

#pragma once

// System includes

// External includes

// Project includes

// Application includes
#include "custom_elements/shell_elements/cs_dsg3_thick_shell_element_3D3N.h"

namespace Kratos
{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/**
 * @class BCN3ThickShellElement3D3N
 * @ingroup StructuralMechanicsApplication
 * @brief This is a 3 noded thick shell element derived from the CS-DSG3 triangle shell element.
 * It reuses the same degrees of freedom (u, v, w, theta_x, theta_y, theta_z per node) and the
 * same constitutive law vector handling (mConstitutiveLawVector) as the base element.
 * This class is a boiler plate: the specific B matrix (and related) implementations will be
 * added on top of the inherited functionality.
 * @author Alejandro Cornejo
 */
template <bool IS_COROTATIONAL>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) BCN3ThickShellElement3D3N
    : public CSDSG3ThickShellElement3D3N<IS_COROTATIONAL>
{

public:

    ///@name Type Definitions
    ///@{

    /// The base element type
    using BaseType = CSDSG3ThickShellElement3D3N<IS_COROTATIONAL>;

    using typename BaseType::GeometryType;
    using typename BaseType::PropertiesType;
    using typename BaseType::NodesArrayType;

    static constexpr bool is_corotational = IS_COROTATIONAL;

    // Counted pointer of BCN3ThickShellElement3D3N
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BCN3ThickShellElement3D3N);

    ///@}
    ///@name Life Cycle
    ///@{

    // Constructor void
    BCN3ThickShellElement3D3N()
    {
    }

    // Constructor using an array of nodes
    BCN3ThickShellElement3D3N(IndexType NewId, GeometryType::Pointer pGeometry) : BaseType(NewId, pGeometry)
    {
    }

    // Constructor using an array of nodes with properties
    BCN3ThickShellElement3D3N(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
        : BaseType(NewId, pGeometry, pProperties)
    {
    }

    // Copy constructor
    BCN3ThickShellElement3D3N(BCN3ThickShellElement3D3N const& rOther)
        : BaseType(rOther)
    {
    }

    // Destructor
    ~BCN3ThickShellElement3D3N() override
    {
    }

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Creates a new element with the given nodes and properties
     * @param NewId the ID of the new element
     * @param rThisNodes the nodes of the new element
     * @param pProperties the properties assigned to the new element
     * @return a Pointer to the new element
     */
    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties
        ) const override
    {
        return Kratos::make_intrusive<BCN3ThickShellElement3D3N>(NewId, this->GetGeometry().Create(rThisNodes), pProperties);
    }

    /**
     * @brief Creates a new element with the given geometry and properties
     * @param NewId the ID of the new element
     * @param pGeom the geometry assigned to the new element
     * @param pProperties the properties assigned to the new element
     * @return a Pointer to the new element
     */
    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties
        ) const override
    {
        return Kratos::make_intrusive<BCN3ThickShellElement3D3N>(NewId, pGeom, pProperties);
    }

    /**
     * @brief It creates a new element pointer and clones the previous element data
     * @param NewId the ID of the new element
     * @param rThisNodes the nodes of the new element
     * @return a Pointer to the new element
     */
    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes
        ) const override;

    ///@}
    ///@name Access
    ///@{

    ///@}
    ///@name Inquiry
    ///@{

    ///@}
    ///@name Input and output
    ///@{

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "BCN3 3N triangle shell Element #" << this->Id() << "\nConstitutive law: " << this->mConstitutiveLawVector[0]->Info();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        this->pGetGeometry()->PrintData(rOStream);
    }

    ///@}
    ///@name Friends
    ///@{

protected:

    ///@name Protected static Member Variables
    ///@{

    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    ///@}
    ///@name Protected  Access
    ///@{

    ///@}
    ///@name Protected Inquiry
    ///@{

    ///@}
    ///@name Protected LifeCycle
    ///@{

private:

    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    // TODO: the specific B matrix (and related) implementations for this
    // element will be added here, reusing mConstitutiveLawVector from the base class.

    ///@}
    ///@name Private  Access
    ///@{

    ///@}
    ///@name Private Inquiry
    ///@{

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // class BCN3ThickShellElement3D3N.

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{

} // namespace Kratos.
