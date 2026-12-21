// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Ruben Zorrilla
//                   Ricky Aristio
//

#pragma once

// System includes

// External includes

// Project includes

// Application includes
#include "shell_thick_element_3D3N.hpp"
#include "custom_utilities/structural_mechanics_element_utilities.h"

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

template <ShellKinematics TKinematics>
class SbmGapJumpCondition;

template <ShellKinematics TKinematics>
class ShellThickShiftedBoundaryElement3D3N : public ShellThickElement3D3N<TKinematics>
{
public:
    ///@name Type Definitions
    ///@{

    /// Counted pointer of ShellThickShiftedBoundaryElement3D3N
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(ShellThickShiftedBoundaryElement3D3N);

    typedef ShellThickElement3D3N<TKinematics> BaseType;
    typedef typename BaseType::SizeType SizeType;
    typedef typename BaseType::IndexType IndexType;
    typedef typename BaseType::GeometryType GeometryType;
    typedef typename BaseType::PropertiesType PropertiesType;
    typedef typename BaseType::NodesArrayType NodesArrayType;
    typedef typename BaseType::VectorType VectorType;
    typedef typename BaseType::MatrixType MatrixType;

    static constexpr std::size_t NumNodes = 3;

    static constexpr std::size_t StrainSize = 6;

    static constexpr std::size_t BlockSize = 6;

    static constexpr std::size_t LocalSize = NumNodes * BlockSize;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor with geometry
    ShellThickShiftedBoundaryElement3D3N(
        IndexType NewId,
        typename GeometryType::Pointer pGeometry);

    /// Constructor with geometry and properties
    ShellThickShiftedBoundaryElement3D3N(
        IndexType NewId,
        typename GeometryType::Pointer pGeometry,
        typename PropertiesType::Pointer pProperties);

    /// Destructor.
    virtual ~ShellThickShiftedBoundaryElement3D3N() = default;

    /// Copy constructor.
    ShellThickShiftedBoundaryElement3D3N(const ShellThickShiftedBoundaryElement3D3N& rOther) = delete;

    ///@}
    ///@name Operators
    ///@{

    /// Assignment operator.
    ShellThickShiftedBoundaryElement3D3N& operator=(const ShellThickShiftedBoundaryElement3D3N& rOther) = delete;

    ///@}
    ///@name Operations
    ///@{

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        typename PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<ShellThickShiftedBoundaryElement3D3N<TKinematics>>(NewId, this->GetGeometry().Create(ThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        typename GeometryType::Pointer pGeom,
        typename PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<ShellThickShiftedBoundaryElement3D3N<TKinematics>>(NewId, pGeom, pProperties);
    }

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    /**
     * @brief Creates the Gap-SBM jump conditions, one per surrogate node shared by two parent elements
     * @param rModelPart Model part with the shifted boundary elements
     * @param rDestination Model part to which the conditions are added
     */
    static void CreateGapJumpConditions(ModelPart& rModelPart, ModelPart& rDestination);

    ///@}
    ///@name Access
    ///@{


    ///@}
    ///@name Inquiry
    ///@{


    ///@}
    ///@name Input and output
    ///@{


    ///@}
    ///@name Friends
    ///@{


    ///@}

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

    // Protected default constructor necessary for serialization
    ShellThickShiftedBoundaryElement3D3N() : ShellThickElement3D3N<TKinematics>()
    {
    }

    ///@}
private:
    ///@name Static Member Variables
    ///@{


    ///@}
    ///@name Member Variables
    ///@{


    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    template <ShellKinematics> friend class SbmGapJumpCondition;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ShellThickElement3D3N<TKinematics>);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ShellThickElement3D3N<TKinematics>);
    }

    ///@}
    ///@name Private Operators
    ///@{


    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief Returns the surrogate faces local ids
     * This method returns a list with the local ids of the surrogate faces that
     * are the element faces for which all their nodes lie in the surrogate boundary
     * @return std::vector<std::size_t> List with the surrogate faces local ids
     */
    std::vector<std::size_t> GetSurrogateFacesIds();

    /// Data of the element attached to the surrogate boundary
    struct ParentData
    {
        BoundedMatrix<double,8,LocalSize> B;     // Strain matrix (columns: global DOFs)
        Matrix D;                                // Section constitutive matrix
        array_1d<double,3> e1, e2, e3;           // Local frame (global components)
        BoundedMatrix<double,NumNodes,2> X;      // Nodal coordinates in the local frame
        BoundedMatrix<double,NumNodes,2> DN_DX;  // Shape function gradients in the local frame
    };

    void CalculateParentData(const ProcessInfo& rCurrentProcessInfo, ParentData& rData);

    /**
     * @brief Adds the boundary terms of one surrogate edge
     * @param Face Local id of the surrogate edge
     * @param FormulationType 0 = SBM-MLS, 1 = SBM-Taylor, 2 = iGap-SBM
     */
    void AddSurrogateEdgeTerms(
        const std::size_t Face,
        const int FormulationType,
        const ParentData& rData,
        Matrix& rLeftHandSide,
        Vector& rRightHandSide);

    /**
     * @brief Increment u(x + d) - u(x) of the extended field, from the element vertex x to the true boundary
     * @param rDistance Distance vector d in the local frame
     * @param QuadraticFactor Factor of the quadratic part (1/2 for the value at x + d)
     */
    void CalculateShiftIncrement(
        const ParentData& rData,
        const std::size_t Vertex,
        const array_1d<double,2>& rDistance,
        const double QuadraticFactor,
        Matrix& rIncrement) const;

    /// Nodal NORMAL (closest-point direction) in the plane of the element
    static array_1d<double,2> CalculateLocalNodalNormal(const Node& rNode, const ParentData& rData);

    /// Penalty scaling (6x6, global components) from the membrane, shear and bending stiffness
    static Matrix CalculatePenaltyMatrix(const ParentData& rData);

    /// Mask of the constrained components (u, theta), all by default
    array_1d<double,6> GetConstrainedDofs() const;

    /// Projector (6x6, global components) onto the constrained components at a point with the given true normal
    Matrix CalculateConstraintProjector(const ParentData& rData, const array_1d<double,2>& rLocalNormal) const;

    /// Generalized traction T(n) (forces and moments, global components) for a unit normal in the local frame
    static void CalculateTractionOperator(
        const ParentData& rData,
        const array_1d<double,2>& rLocalNormal,
        BoundedMatrix<double,6,LocalSize>& rTraction);

    /**
     * @brief CutFEM formulation with Nitsche's method on the true boundary (SBM_FORMULATION_TYPE = 4)
     */
    void CalculateLocalSystemCutFEM(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo);

    ///@}
    ///@name Private  Access
    ///@{


    ///@}
    ///@name Private Inquiry
    ///@{


    ///@}
    ///@name Un accessible methods
    ///@{


    ///@}
}; // Class ShellThickShiftedBoundaryElement3D3N

///@}

///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


///@}

}  // namespace Kratos.
