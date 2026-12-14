// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// TODO: Add rotational stiffness

// System includes

// External includes

// Project includes
#include "includes/element.h"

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

/// Concentrated nodal for 3D and 2D points

class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) NodalConcentratedElement
    : public Element
{
public:

    ///@name Type Definitions
    ///@{
    /// Counted pointer of NodalConcentratedElement
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION( NodalConcentratedElement);
    ///@}

public:

    ///@name Life Cycle
    ///@{

    /// Default constructors
    NodalConcentratedElement(IndexType NewId, GeometryType::Pointer pGeometry, bool UseRayleighDamping = false);

    NodalConcentratedElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, bool UseRayleighDamping = false);

    ///Copy constructor
    NodalConcentratedElement(NodalConcentratedElement const& rOther);

    /// Destructor.
    ~NodalConcentratedElement() override;

    ///@}
    ///@name Operators
    ///@{

    /// Assignment operator.
    NodalConcentratedElement& operator=(NodalConcentratedElement const& rOther);

    ///@}
    ///@name Operations
    ///@{
    /**
     * @brief Creates a new element
     * @param NewId The Id of the new created element
     * @param pGeom The pointer to the geometry of the element
     * @param pProperties The pointer to property
     * @return The pointer to the created element
     */
    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties
        ) const override;

    /**
     * @brief Creates a new element
     * @param NewId The Id of the new created element
     * @param ThisNodes The array containing nodes
     * @param pProperties The pointer to property
     * @return The pointer to the created element
     */
    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties
        ) const override;

    /**
     * clones the selected element variables, creating a new one
     * @param NewId: the ID of the new element
     * @param ThisNodes: the nodes of the new element
     * @param pProperties: the properties assigned to the new element
     * @return a Pointer to the new element
     */
    Element::Pointer Clone(IndexType NewId, NodesArrayType const& ThisNodes) const override;

    //************* GETTING METHODS

    /**
     * Sets on rElementalDofList the degrees of freedom of the considered element geometry
     */
    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /**
     * Sets on rResult the ID's of the element degrees of freedom
     */
    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /**
     * Sets on rValues the nodal displacements
     */
    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    /**
     * Sets on rValues the nodal velocities
     */
    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    /**
     * Sets on rValues the nodal accelerations
     */
    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;


    /**
     * @brief Creates the constitutive law of the spring: the CONSTITUTIVE_LAW of the properties if it is a nodal spring law
     * (see HasNodalSpringLawInProperties), otherwise a LinearNodalSpringConstitutiveLaw with the elemental
     * NODAL_DISPLACEMENT_STIFFNESS as stiffness (F = K * u). A CONSTITUTIVE_LAW of e.g. a continuum or truss element
     * that shares the properties is thereby ignored.
     * @param rCurrentProcessInfo the current process info instance
     */
    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Initializes the material response of the constitutive law (if it requires so)
     * @param rCurrentProcessInfo the current process info instance
     */
    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Finalizes the material response of the constitutive law (if it requires so), e.g. to update its history
     * @param rCurrentProcessInfo the current process info instance
     */
    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Resets the constitutive law of the spring
     */
    void ResetConstitutiveLaw() override;

    //************* COMPUTING  METHODS

    /**
     * This is called during the assembling process in order
     * to calculate all elemental contributions to the global system
     * matrix and the right hand side
     * @param rLeftHandSideMatrix: the elemental left hand side matrix
     * @param rRightHandSideVector: the elemental right hand side
     * @param rCurrentProcessInfo: the current process info instance
     */

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;


    /**
     * This calculates just the RHS
     * @param rLeftHandSideMatrix: the elemental left hand side matrix
     * @param rRightHandSideVector: the elemental right hand side
     * @param rCurrentProcessInfo: the current process info instance
     */

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * Calculate a Vector Variable on the Element
     * @param rVariable: the variable to calculate (INTERNAL_FORCES_VECTOR or EXTERNAL_FORCES_VECTOR)
     * @param rOutput: the calculated vector
     * @param rCurrentProcessInfo: the current process info instance
     */
    void Calculate(
        const Variable<Vector>& rVariable,
        Vector& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    using Element::Calculate;

    /**
     * Calculate a Vector Variable on the (single) integration point of the Element
     * @param rVariable: the variable to calculate (PK2_STRESS_VECTOR, which is the spring force)
     * @param rOutput: the calculated vectors
     * @param rCurrentProcessInfo: the current process info instance
     */
    void CalculateOnIntegrationPoints(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * Get the constitutive law on the (single) integration point of the Element (empty if the Element is not initialized)
     * @param rVariable: the variable to calculate (CONSTITUTIVE_LAW)
     * @param rOutput: the constitutive laws
     * @param rCurrentProcessInfo: the current process info instance
     */
    void CalculateOnIntegrationPoints(
        const Variable<ConstitutiveLaw::Pointer>& rVariable,
        std::vector<ConstitutiveLaw::Pointer>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    using Element::CalculateOnIntegrationPoints;

    /**
     * This calculates just the LHS
     * @param rLeftHandSideMatrix: the elemental left hand side matrix
     * @param rRightHandSideVector: the elemental right hand side
     * @param rCurrentProcessInfo: the current process info instance
     */

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
      * this is called during the assembling process in order
      * to calculate the elemental mass matrix
      * @param rMassMatrix: the elemental mass matrix
      * @param rCurrentProcessInfo: the current process info instance
      */
    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
      * this is called during the assembling process in order
      * to calculate the elemental damping matrix
      * @param rDampingMatrix: the elemental damping matrix
      * @param rCurrentProcessInfo: the current process info instance
      */
    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * This function provides the place to perform checks on the completeness of the input.
     * It is designed to be called only once (or anyway, not often) typically at the beginning
     * of the calculations, so to verify that nothing is missing from the input
     * or that no common error is found.
     * @param rCurrentProcessInfo
     */
    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    /**
     * @brief This function is designed to make the element to assemble an rRHS vector identified by a variable rRHSVariable by assembling it to the nodes on the variable rDestinationVariable (double version)
     * @details The "AddEXplicit" FUNCTIONS THE ONLY FUNCTIONS IN WHICH AN ELEMENT IS ALLOWED TO WRITE ON ITS NODES.
     * The caller is expected to ensure thread safety hence SET/UNSETLOCK MUST BE PERFORMED IN THE STRATEGY BEFORE CALLING THIS FUNCTION
     * @param rRHSVector input variable containing the RHS vector to be assembled
     * @param rRHSVariable variable describing the type of the RHS vector to be assembled
     * @param rDestinationVariable variable in the database to which the rRHSVector will be assembled
     * @param rCurrentProcessInfo the current process info instance
     */
    void AddExplicitContribution(
        const VectorType& rRHSVector,
        const Variable<VectorType>& rRHSVariable,
        const Variable<double >& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This function is designed to make the element to assemble an rRHS vector identified by a variable rRHSVariable by assembling it to the nodes on the variable (array_1d<double, 3>) version rDestinationVariable.
     * @details The "AddEXplicit" FUNCTIONS THE ONLY FUNCTIONS IN WHICH AN ELEMENT IS ALLOWED TO WRITE ON ITS NODES.
     * The caller is expected to ensure thread safety hence SET/UNSETLOCK MUST BE PERFORMED IN THE STRATEGY BEFORE CALLING THIS FUNCTION
     * @param rRHSVector input variable containing the RHS vector to be assembled
     * @param rRHSVariable variable describing the type of the RHS vector to be assembled
     * @param rDestinationVariable variable in the database to which the rRHSVector will be assembled
     * @param rCurrentProcessInfo the current process info instance
     */
    void AddExplicitContribution(
        const VectorType& rRHSVector, const Variable<VectorType>& rRHSVariable,
        const Variable<array_1d<double, 3>>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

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

    bool mUseRayleighDamping;

    ///@name Protected Operators
    ///@{
    NodalConcentratedElement() : Element()
    {
    }

    ///@}
    ///@name Protected Operations
    ///@{


    /**
     * Calculation of the Delta Position
     */
    Matrix& CalculateDeltaPosition(Matrix & rDeltaPosition);

    ///@}
    ///@name Protected  Access
    ///@{
    ///@}
    ///@name Protected Inquiry
    ///@{
    ///@}
    ///@name Protected LifeCycle
    ///@{
    ///@}

private:

    ///@name Static Member Variables
    ///@{

    /// Strain (displacement) size of the constitutive law of the spring, also for a 2D element
    static constexpr SizeType msStrainSize = 3;

    ///@}
    ///@name Member Variables
    ///@{

    /// Constitutive law of the spring (created in Initialize)
    ConstitutiveLaw::Pointer mpConstitutiveLaw = nullptr;

    /// Whether the spring uses the default linear law with the elemental NODAL_DISPLACEMENT_STIFFNESS (decided in Initialize)
    bool mUseDefaultLaw = true;

    /// The material properties of the default linear law (created when first needed, not serialized)
    mutable Properties::Pointer mpDefaultLawProperties = nullptr;

    ///@}
    ///@name Private Operators
    ///@{
    ///@}
    ///@name Private Operations
    ///@{

    /**
     * Checks whether the properties hold a CONSTITUTIVE_LAW that describes a nodal spring of this element, i.e. a law whose
     * strain (displacement) and stress (force) vectors have one component per direction in 3D: its strain size and working
     * space dimension are 3, also for a 2D element (which uses the x and y components)
     */
    bool HasNodalSpringLawInProperties() const;

    /**
     * Gets the material properties of the constitutive law of the spring: the properties of the element, or, for the default
     * linear law, properties with the (current) elemental NODAL_DISPLACEMENT_STIFFNESS
     */
    const Properties& GetSpringLawProperties() const;

    /**
     * Creates the parameters to evaluate the constitutive law of the spring, whose "strain" is the displacement of the node
     * @param rDisplacement: the displacement of the node (output, the strain vector)
     * @param rForce: the force of the spring (the stress vector)
     * @param rStiffness: the stiffness matrix of the spring (the constitutive matrix)
     * @param ComputeStiffness: whether the stiffness matrix is computed
     * @param rCurrentProcessInfo: the current process info instance
     */
    ConstitutiveLaw::Parameters CreateConstitutiveLawParameters(
        Vector& rDisplacement,
        Vector& rForce,
        Matrix& rStiffness,
        const bool ComputeStiffness,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

    /**
     * Calculates the force F and the stiffness K of the spring with its constitutive law (3 components, of which a 2D
     * element uses the x and y components). Before Initialize, a linear spring without initial state is used.
     * @param rForce: the force of the spring
     * @param rStiffness: the stiffness matrix of the spring
     * @param ComputeStiffness: whether the stiffness matrix is computed
     * @param rCurrentProcessInfo: the current process info instance
     */
    void CalculateSpringForceAndStiffness(
        Vector& rForce,
        Matrix& rStiffness,
        const bool ComputeStiffness,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

    /**
     * Calculates the internal forces (Fint = F of the spring)
     * @param rInternalForces: the elemental internal forces vector
     * @param rCurrentProcessInfo: the current process info instance
     */
    void CalculateInternalForces(
        VectorType& rInternalForces,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * Calculates the external forces (Fext = m * VOLUME_ACCELERATION)
     * @param rExternalForces: the elemental external forces vector
     * @param rCurrentProcessInfo: the current process info instance
     */
    void CalculateExternalForces(
        VectorType& rExternalForces,
        const ProcessInfo& rCurrentProcessInfo
        );

    ///@}
    ///@name Private  Access
    ///@{
    ///@}
    ///@}
    ///@name Serialization
    ///@{
    friend class Serializer;

    // A private default constructor necessary for serialization

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;


    ///@name Private Inquiry
    ///@{
    ///@}
    ///@name Un accessible methods
    ///@{
    ///@}

}; // Class NodalConcentratedElement

///@}
///@name Type Definitions
///@{
///@}
///@name Input and output
///@{
///@}

} // namespace Kratos.
