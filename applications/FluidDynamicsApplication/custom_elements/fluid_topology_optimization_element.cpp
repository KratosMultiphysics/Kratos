//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Gianmarco Boscolo
//

#include "fluid_topology_optimization_element.h"
#include "includes/cfd_variables.h"
#include "includes/checks.h"

#include "utilities/element_size_calculator.h"

// include Fluid Topology Optimization Data
#include "custom_utilities/fluid_topology_optimization_element_data.h"

namespace Kratos
{

///////////////////////////////////////////////////////////////////////////////////////////////////
// Life cycle

template< class TElementData >
FluidTopologyOptimizationElement<TElementData>::FluidTopologyOptimizationElement(IndexType NewId):
    Element(NewId)
{}

template< class TElementData >
FluidTopologyOptimizationElement<TElementData>::FluidTopologyOptimizationElement(IndexType NewId, const NodesArrayType& ThisNodes):
    Element(NewId,ThisNodes)
{}


template< class TElementData >
FluidTopologyOptimizationElement<TElementData>::FluidTopologyOptimizationElement(IndexType NewId, GeometryType::Pointer pGeometry):
    Element(NewId,pGeometry)
{}


template< class TElementData >
FluidTopologyOptimizationElement<TElementData>::FluidTopologyOptimizationElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties):
    Element(NewId,pGeometry,pProperties)
{}


template< class TElementData >
FluidTopologyOptimizationElement<TElementData>::~FluidTopologyOptimizationElement()
{}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Public Operations

template <class TElementData>
Element::Pointer FluidTopologyOptimizationElement<TElementData>::Create(
    IndexType NewId,
    NodesArrayType const &ThisNodes,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<FluidTopologyOptimizationElement>(NewId, this->GetGeometry().Create(ThisNodes), pProperties);
}

template <class TElementData>
Element::Pointer FluidTopologyOptimizationElement<TElementData>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<FluidTopologyOptimizationElement>(NewId, pGeom, pProperties);
}

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::Initialize(const ProcessInfo& rCurrentProcessInfo) {
    KRATOS_TRY;

    // If we are restarting, the constitutive law will be already defined
    if (mpConstitutiveLaw == nullptr) {
        const Properties& r_properties = this->GetProperties();
        KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW))
            << "In initialization of Element " << this->Info()
            << ": No CONSTITUTIVE_LAW defined for property "
            << r_properties.Id() << "." << std::endl;

        mpConstitutiveLaw = r_properties[CONSTITUTIVE_LAW]->Clone();

        const GeometryType& r_geometry = this->GetGeometry();
        const auto& r_shape_functions = r_geometry.ShapeFunctionsValues(GeometryData::IntegrationMethod::GI_GAUSS_1);
        mpConstitutiveLaw->InitializeMaterial(r_properties,r_geometry,row(r_shape_functions,0));
    }

    KRATOS_CATCH("");
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix,
                                                      VectorType& rRightHandSideVector,
                                                      const ProcessInfo& rCurrentProcessInfo)
{
    // Resize and intialize output
    if (rLeftHandSideMatrix.size1() != LocalSize)
        rLeftHandSideMatrix.resize(LocalSize, LocalSize, false);

    if (rRightHandSideVector.size() != LocalSize)
        rRightHandSideVector.resize(LocalSize, false);

    noalias(rLeftHandSideMatrix) = ZeroMatrix(LocalSize, LocalSize);
    noalias(rRightHandSideVector) = ZeroVector(LocalSize);

    if constexpr (TElementData::ElementManagesTimeIntegration) {
        // Get Shape function data
        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;
        this->CalculateGeometryData(
            gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        TElementData data;
        data.Initialize(*this, rCurrentProcessInfo);

        // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
        unsigned int problem_physics = data.TopOptProblemStage;
        // problem_physics = 1: NS equations
        // problem_physics = 2: ADJOINT NS equations
        if (problem_physics == 1)
        {
            // PRIMAL NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {

                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedSystem(
                    data, rLeftHandSideMatrix, rRightHandSideVector);
            }
        }
        else if (problem_physics == 2)
        {
            // ADJOINT NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) {

                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedSystemAdjoint(
                    data, rLeftHandSideMatrix, rRightHandSideVector);
            }
            // The coupled transport solve supplies the integrated ASGS and theta correction once per element.
            if (this->Has(TRANSPORT_ADJOINT_VELOCITY_RHS)) {
                noalias(rRightHandSideVector) += this->GetValue(TRANSPORT_ADJOINT_VELOCITY_RHS);
            }
        }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
            }
        }
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix,
                                                       const ProcessInfo& rCurrentProcessInfo)
{
    // Resize and intialize output
    if (rLeftHandSideMatrix.size1() != LocalSize)
        rLeftHandSideMatrix.resize(LocalSize, LocalSize, false);

    noalias(rLeftHandSideMatrix) = ZeroMatrix(LocalSize, LocalSize);

    if constexpr (TElementData::ElementManagesTimeIntegration) {
        // Get Shape function data
        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;
        this->CalculateGeometryData(
            gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        TElementData data;
        data.Initialize(*this, rCurrentProcessInfo);

        // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
        unsigned int problem_physics = data.TopOptProblemStage;
        // problem_physics = 1: NS equations
        // problem_physics = 2: ADJOINT NS equations
        if (problem_physics == 1)
        {
            // PRIMAL NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {
                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedLHS(data, rLeftHandSideMatrix);
            }
        }
        else if (problem_physics == 2)
        {
            // ADJOINT NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            // PRIMAL NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {
                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedLHSAdjoint(data, rLeftHandSideMatrix);
            }
        }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
        
            }
        }
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateRightHandSide(VectorType& rRightHandSideVector,
                                                        const ProcessInfo& rCurrentProcessInfo)
{
    if (rRightHandSideVector.size() != LocalSize)
        rRightHandSideVector.resize(LocalSize, false);

    noalias(rRightHandSideVector) = ZeroVector(LocalSize);

    if constexpr (TElementData::ElementManagesTimeIntegration) 
    {
        // Get Shape function data
        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;
        this->CalculateGeometryData(
            gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        TElementData data;
        data.Initialize(*this, rCurrentProcessInfo);

        // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
        unsigned int problem_physics = data.TopOptProblemStage;
        // problem_physics = 1: NS equations
        // problem_physics = 2: ADJOINT NS equations
        if (problem_physics == 1)
        {
            // PRIMAL NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {
                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedRHS(data, rRightHandSideVector);
            }
        }
        else if (problem_physics == 2)
        {
            // ADJOINT NAVIER-STOKES
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {
                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedRHSAdjoint(data, rRightHandSideVector);
            }
            // The coupled transport solve supplies the integrated ASGS and theta correction once per element.
            if (this->Has(TRANSPORT_ADJOINT_VELOCITY_RHS)) {
                noalias(rRightHandSideVector) += this->GetValue(TRANSPORT_ADJOINT_VELOCITY_RHS);
            }
        }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
        
            }
        }
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateLocalVelocityContribution(
    MatrixType& rDampMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    // Resize and intialize output
    if( rDampMatrix.size1() != LocalSize )
        rDampMatrix.resize(LocalSize,LocalSize,false);

    if( rRightHandSideVector.size() != LocalSize )
        rRightHandSideVector.resize(LocalSize,false);

    noalias(rDampMatrix) = ZeroMatrix(LocalSize,LocalSize);
    noalias(rRightHandSideVector) = ZeroVector(LocalSize);

    if (!TElementData::ElementManagesTimeIntegration) {
        // Get Shape function data
        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;
        this->CalculateGeometryData(
            gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        TElementData data;
        data.Initialize(*this, rCurrentProcessInfo);

        // Iterate over integration points to evaluate local contribution
        for (unsigned int g = 0; g < number_of_gauss_points; g++) {
            const auto& r_dndx = shape_derivatives[g];
            this->UpdateIntegrationPointData(
                data, g, gauss_weights[g],
                row(shape_functions, g),r_dndx);

            this->AddVelocitySystem(data, rDampMatrix, rRightHandSideVector);
        }
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateMassMatrix(MatrixType& rMassMatrix,
                                                     const ProcessInfo& rCurrentProcessInfo)
{
    // Resize and intialize output
    if (rMassMatrix.size1() != LocalSize)
        rMassMatrix.resize(LocalSize, LocalSize, false);

    noalias(rMassMatrix) = ZeroMatrix(LocalSize, LocalSize);

    if (!TElementData::ElementManagesTimeIntegration) {
        // Get Shape function data
        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;
        this->CalculateGeometryData(
            gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        TElementData data;
        data.Initialize(*this, rCurrentProcessInfo);

        // Iterate over integration points to evaluate local contribution
        for (unsigned int g = 0; g < number_of_gauss_points; g++) {
            this->UpdateIntegrationPointData(
                data, g, gauss_weights[g],
                row(shape_functions, g),shape_derivatives[g]);

            this->AddMassLHS(data, rMassMatrix);
        }
    }
}

template< class TElementData >
void FluidTopologyOptimizationElement< TElementData >::EquationIdVector(EquationIdVectorType &rResult, const ProcessInfo &rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    unsigned int LocalIndex = 0;

    if (rResult.size() != LocalSize)
        rResult.resize(LocalSize, false);

    // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
    unsigned int problem_physics = rCurrentProcessInfo[FLUID_TOP_OPT_PROBLEM_STAGE];
    // problem_physics = 1: NS equations
    // problem_physics = 2: ADJOINT NS equations
    if (problem_physics == 1)
    {
        // PRIMAL NAVIER-STOKES
        const unsigned int xpos = this->GetGeometry()[0].GetDofPosition(VELOCITY_X);
        const unsigned int ppos = this->GetGeometry()[0].GetDofPosition(PRESSURE);

        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_X,xpos).EquationId();
            rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_Y,xpos+1).EquationId();
            if (Dim == 3) rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_Z,xpos+2).EquationId();
            rResult[LocalIndex++] = r_geometry[i].GetDof(PRESSURE,ppos).EquationId();
        }
    }
    else if (problem_physics == 2)
    {
        // ADJOINT NAVIER-STOKES
        const unsigned int xpos = this->GetGeometry()[0].GetDofPosition(VELOCITY_ADJ_X);
        const unsigned int ppos = this->GetGeometry()[0].GetDofPosition(PRESSURE_ADJ);

        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_ADJ_X,xpos).EquationId();
            rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_ADJ_Y,xpos+1).EquationId();
            if (Dim == 3) rResult[LocalIndex++] = r_geometry[i].GetDof(VELOCITY_ADJ_Z,xpos+2).EquationId();
            rResult[LocalIndex++] = r_geometry[i].GetDof(PRESSURE_ADJ,ppos).EquationId();
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
    
        }
    }
}


template< class TElementData >
void FluidTopologyOptimizationElement< TElementData >::GetDofList(DofsVectorType &rElementalDofList, const ProcessInfo &rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    if (rElementalDofList.size() != LocalSize)
         rElementalDofList.resize(LocalSize);

    // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
    unsigned int problem_physics = rCurrentProcessInfo[FLUID_TOP_OPT_PROBLEM_STAGE];
    // problem_physics = 1: NS equations
    // problem_physics = 2: ADJOINT NS equations
    if (problem_physics == 1)
    {
        // PRIMAL NAVIER-STOKES
        const unsigned int xpos = this->GetGeometry()[0].GetDofPosition(VELOCITY_X);
        const unsigned int ppos = this->GetGeometry()[0].GetDofPosition(PRESSURE);

        unsigned int LocalIndex = 0;
        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_X,xpos);
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_Y,xpos+1);
            if (Dim == 3) rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_Z,xpos+2);
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(PRESSURE,ppos);
        }
    }
    else if (problem_physics == 2)
    {
        // ADJOINT NAVIER-STOKES
        const unsigned int xpos = this->GetGeometry()[0].GetDofPosition(VELOCITY_ADJ_X);
        const unsigned int ppos = this->GetGeometry()[0].GetDofPosition(PRESSURE_ADJ);

        unsigned int LocalIndex = 0;
        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_ADJ_X,xpos);
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_ADJ_Y,xpos+1);
            if (Dim == 3) rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(VELOCITY_ADJ_Z,xpos+2);
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(PRESSURE_ADJ,ppos);
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
    
        }
    }
}

///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::GetFirstDerivativesVector(Vector &rValues, int Step) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    if (rValues.size() != LocalSize)
        rValues.resize(LocalSize,false);

    unsigned int Index = 0;

    for (unsigned int i = 0; i < NumNodes; i++)
    {
        const array_1d<double,3>& rVel = r_geometry[i].FastGetSolutionStepValue(VELOCITY,Step);
        for (unsigned int d = 0; d < Dim; d++)
            rValues[Index++] = rVel[d];
        rValues[Index++] = r_geometry[i].FastGetSolutionStepValue(PRESSURE,Step);
    }
}


template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::GetSecondDerivativesVector(Vector &rValues, int Step) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    if (rValues.size() != LocalSize)
        rValues.resize(LocalSize,false);

    unsigned int index = 0;

    for (unsigned int i = 0; i < NumNodes; i++) {
        const array_1d<double,3>& r_acceleration = r_geometry[i].FastGetSolutionStepValue(ACCELERATION,Step);
        for (unsigned int d = 0; d < Dim; d++)
            rValues[index++] = r_acceleration[d];
        rValues[index++] = 0.0; // skip pressure Dof
    }
}


template< class TElementData >
GeometryData::IntegrationMethod FluidTopologyOptimizationElement<TElementData>::GetIntegrationMethod() const
{
    return GeometryData::IntegrationMethod::GI_GAUSS_2;
}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Inquiry

template< class TElementData >
int FluidTopologyOptimizationElement<TElementData>::Check(const ProcessInfo &rCurrentProcessInfo) const
{
    // Generic geometry check
    int out = Element::Check(rCurrentProcessInfo);
    if (out != 0) {
        return out;
    }

    // Check variables used by TElementData
    out = TElementData::Check(*this, rCurrentProcessInfo);
    KRATOS_ERROR_IF_NOT(out == 0)
        << "Something is wrong with the elemental data of Element "
        << this->Info() << std::endl;

    const GeometryType& r_geometry = this->GetGeometry();

    unsigned int problem_physics = rCurrentProcessInfo[FLUID_TOP_OPT_PROBLEM_STAGE];
    if (problem_physics == 1)
    {
        for(unsigned int i=0; i<NumNodes; ++i)
        {
            const Node& rNode = r_geometry[i];
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ACCELERATION,rNode);
            
            // Check that required dofs exist for PRIMAL NS
            KRATOS_CHECK_DOF_IN_NODE(VELOCITY_X,rNode);
            KRATOS_CHECK_DOF_IN_NODE(VELOCITY_Y,rNode);
            if (Dim == 3) KRATOS_CHECK_DOF_IN_NODE(VELOCITY_Z,rNode);
            KRATOS_CHECK_DOF_IN_NODE(PRESSURE,rNode);
        }
    }
    else if (problem_physics == 2)
    {
        for(unsigned int i=0; i<NumNodes; ++i)
        {
            const Node& rNode = r_geometry[i];
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ACCELERATION_ADJ,rNode);
            
            // Check that required dofs exist for ADJOINT NS
            KRATOS_CHECK_DOF_IN_NODE(VELOCITY_ADJ_X,rNode);
            KRATOS_CHECK_DOF_IN_NODE(VELOCITY_ADJ_Y,rNode);
            if (Dim == 3) KRATOS_CHECK_DOF_IN_NODE(VELOCITY_ADJ_Z,rNode);
            KRATOS_CHECK_DOF_IN_NODE(PRESSURE_ADJ,rNode);
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
    
        }    
    }

    // If this is a 2D problem, check that nodes are in XY plane
    if ( Dim == 2)
    {
        for (unsigned int i=0; i<NumNodes; ++i) {
            if (r_geometry[i].Z() != 0.0)
                KRATOS_ERROR << "Node " << r_geometry[i].Id() << "has non-zero Z coordinate." << std::endl;
        }
    }

    // Check the constitutive law
    KRATOS_ERROR_IF(mpConstitutiveLaw == nullptr) << "Constitutive Law not initialized for Element " << this->Info() << std::endl;

    constexpr auto dimension = Dim;  // I need to set this here otherwise it gives me a linking error when attempting to '<<' Dim.

    KRATOS_ERROR_IF(mpConstitutiveLaw->WorkingSpaceDimension() != Dim)
        << "Wrong dimension: The " << mpConstitutiveLaw->WorkingSpaceDimension()
        << "D constitutive law " << mpConstitutiveLaw->Info()
        << " is not compatible with " << dimension << "D element " << this->Info()
        << "." << std::endl;

    out = mpConstitutiveLaw->Check(this->GetProperties(),r_geometry,rCurrentProcessInfo);
    KRATOS_ERROR_IF_NOT( out == 0) << "The Constitutive Law provided for Element " << this->Info() << " is not correct." << std::endl;

    return out;
}


///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<array_1d<double, 3 > > const& rVariable,
    std::vector<array_1d<double, 3 > >& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{
    // if (rVariable == VORTICITY)
    // {
    //     // Get Shape function data
    //     Vector gauss_weights;
    //     Matrix shape_functions;
    //     ShapeFunctionDerivativesArrayType shape_function_gradients;
    //     this->CalculateGeometryData(gauss_weights,shape_functions,shape_function_gradients);

    //     VorticityUtilities<Dim>::CalculateVorticityVector(this->GetGeometry(),shape_function_gradients,rValues);
    // }
}


template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<double> const& rVariable,
    std::vector<double>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{
    // if (rVariable == Q_VALUE)
    // {
    //     // Get Shape function data
    //     Vector gauss_weights;
    //     Matrix shape_functions;
    //     ShapeFunctionDerivativesArrayType shape_function_gradients;
    //     this->CalculateGeometryData(gauss_weights,shape_functions,shape_function_gradients);

    //     VorticityUtilities<Dim>::CalculateQValue(this->GetGeometry(),shape_function_gradients,rValues);
    // }
    // else if (rVariable == VORTICITY_MAGNITUDE)
    // {
    //     // Get Shape function data
    //     Vector gauss_weights;
    //     Matrix shape_functions;
    //     ShapeFunctionDerivativesArrayType shape_function_gradients;
    //     this->CalculateGeometryData(gauss_weights,shape_functions,shape_function_gradients);

    //     VorticityUtilities<Dim>::CalculateVorticityMagnitude(this->GetGeometry(),shape_function_gradients,rValues);
    // }
    // else if (rVariable == UPDATE_STATISTICS)
    // {
    //     KRATOS_DEBUG_ERROR_IF(!rCurrentProcessInfo.Has(STATISTICS_CONTAINER)) << "Trying to compute turbulent statistics, but ProcessInfo does not have STATISTICS_CONTAINER defined." << std::endl;
    //     rCurrentProcessInfo.GetValue(STATISTICS_CONTAINER)->UpdateStatistics(this);
    // }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<array_1d<double, 6>> const& rVariable,
    std::vector<array_1d<double, 6>>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<Vector> const& rVariable,
    std::vector<Vector>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<Matrix> const& rVariable,
    std::vector<Matrix>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Input and output

template <class TElementData>
std::string FluidTopologyOptimizationElement<TElementData>::Info() const
{
    std::stringstream buffer;
    buffer << "FluidTopologyOptimizationElement" << Dim << "D" << NumNodes << "N #" << this->Id();
    return buffer.str();
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::PrintInfo(std::ostream& rOStream) const
{
    rOStream << this->Info() << std::endl;

    if (this->GetConstitutiveLaw() != nullptr) {
        rOStream << "with constitutive law " << std::endl;
        this->GetConstitutiveLaw()->PrintInfo(rOStream);
    }
}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Protected functions
///////////////////////////////////////////////////////////////////////////////////////////////////

template <class TElementData>
double FluidTopologyOptimizationElement<TElementData>::GetAtCoordinate(
    const typename TElementData::NodalScalarData& rValues,
    const typename TElementData::ShapeFunctionsType& rN) const
{
    double result = 0.0;

    for (size_t i = 0; i < NumNodes; i++) {
        result += rN[i] * rValues[i];
    }

    return result;
}

template <class TElementData>
array_1d<double, 3> FluidTopologyOptimizationElement<TElementData>::GetAtCoordinate(
    const typename TElementData::NodalVectorData& rValues,
    const typename TElementData::ShapeFunctionsType& rN) const
{
    array_1d<double, 3> result = ZeroVector(3);

    for (size_t i = 0; i < NumNodes; i++) {
        for (size_t j = 0; j < Dim; j++) {
            result[j] += rN[i] * rValues(i, j);
        }
    }

    return result;
}

template <class TElementData>
BoundedMatrix<double, TElementData::Dim, TElementData::Dim> FluidTopologyOptimizationElement<TElementData>::GetAtCoordinate(
    const typename TElementData::NodalTensorData &rValues,
    const typename TElementData::ShapeFunctionsType &rN) const
{
    BoundedMatrix<double,Dim,Dim> result = ZeroMatrix(Dim,Dim);

    for (size_t i = 0; i < NumNodes; i++) {
        noalias(result) += rN[i] * rValues[i];
    }

    return result;
}

template <class TElementData>
double FluidTopologyOptimizationElement<TElementData>::GetAtCoordinate(
    const double Value,
    const typename TElementData::ShapeFunctionsType& rN) const
{
    return Value;
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::UpdateIntegrationPointData(
    TElementData& rData,
    unsigned int IntegrationPointIndex,
    double Weight,
    const typename TElementData::MatrixRowType& rN,
    const typename TElementData::ShapeDerivativesType& rDN_DX) const
{
    rData.UpdateGeometryValues(IntegrationPointIndex, Weight, rN, rDN_DX);

    this->CalculateMaterialResponse(rData);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateMaterialResponse(TElementData& rData) const
{
    this->CalculateStrainRate(rData);

    auto& Values = rData.ConstitutiveLawValues;

    const Vector& shape_functions_vector = rData.N;
    const Matrix& shape_functions_derivative_matrix = rData.DN_DX;
    Values.SetShapeFunctionsValues(shape_functions_vector);
    Values.SetShapeFunctionsDerivatives(shape_functions_derivative_matrix);

    //ATTENTION: here we assume that only one constitutive law is employed for all of the gauss points in the element.
    //this is ok under the hypothesis that no history dependent behavior is employed
    mpConstitutiveLaw->CalculateMaterialResponseCauchy(Values);

    mpConstitutiveLaw->CalculateValue(Values,EFFECTIVE_VISCOSITY,rData.EffectiveViscosity);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateStrainRate(TElementData& rData) const
{
    // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
        unsigned int problem_physics = rData.TopOptProblemStage;
        // problem_physics = 1: NS equations
        // problem_physics = 2: ADJOINT NS equations
        if (problem_physics == 1)
        {
            // PRIMAL NAVIER-STOKES
            Internals::StrainRateSpecialization<TElementData,Dim>::Calculate(
            rData.StrainRate,
            rData.Velocity,
            rData.DN_DX);
        }
        else if (problem_physics == 2)
        {
            // ADJOINT NAVIER-STOKES
            Internals::StrainRateSpecialization<TElementData,Dim>::Calculate(
            rData.StrainRate,
            rData.Velocity_adj,
            rData.DN_DX);
            }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable FLUID_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
            }
        }
    
}

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::CalculateGeometryData(Vector &rGaussWeights,
                                      Matrix &rNContainer,
                                      ShapeFunctionDerivativesArrayType &rDN_DX) const
{
    const GeometryData::IntegrationMethod integration_method = this->GetIntegrationMethod();
    const GeometryType& r_geometry = this->GetGeometry();
    const unsigned int number_of_gauss_points = r_geometry.IntegrationPointsNumber(integration_method);

    Vector DetJ;
    r_geometry.ShapeFunctionsIntegrationPointsGradients(rDN_DX,DetJ,integration_method);

    if (rNContainer.size1() != number_of_gauss_points || rNContainer.size2() != NumNodes) {
        rNContainer.resize(number_of_gauss_points,NumNodes,false);
    }
    rNContainer = r_geometry.ShapeFunctionsValues(integration_method);

    const GeometryType::IntegrationPointsArrayType& IntegrationPoints = r_geometry.IntegrationPoints(integration_method);

    if (rGaussWeights.size() != number_of_gauss_points) {
        rGaussWeights.resize(number_of_gauss_points,false);
    }

    for (unsigned int g = 0; g < number_of_gauss_points; g++)
        rGaussWeights[g] = DetJ[g] * IntegrationPoints[g].Weight();
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<double> &rVariable,
    double &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<array_1d<double, 3>> &rVariable,
    array_1d<double, 3> &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<Vector >& rVariable,
    Vector& rOutput,
    const ProcessInfo& rCurrentProcessInfo )
{
    noalias( rOutput ) = ZeroVector( StrainSize );

    if (rVariable == FLUID_STRESS) {

        // creating a new data container that goes out of scope after the function is left
        TElementData data_local;

        // transferring the velocity (among other variables)
        data_local.Initialize(*this, rCurrentProcessInfo);

        Vector gauss_weights;
        Matrix shape_functions;
        ShapeFunctionDerivativesArrayType shape_derivatives;

        // computing DN_DX values for the strain rate
        this->CalculateGeometryData(gauss_weights, shape_functions, shape_derivatives);
        const unsigned int number_of_gauss_points = gauss_weights.size();

        double sum_of_gauss_weights = 0.0;

        for (unsigned int g = 0; g < number_of_gauss_points; g++){

            this->UpdateIntegrationPointData(data_local, g, gauss_weights[g], row(shape_functions, g), shape_derivatives[g]);

            const Vector gauss_point_contribution = data_local.ShearStress;

            noalias( rOutput ) += gauss_point_contribution * gauss_weights[g];
            sum_of_gauss_weights += gauss_weights[g];
        }

        for (unsigned int i = 0; i < StrainSize; i++){
            rOutput[i] = ( 1.0 / sum_of_gauss_weights ) * rOutput[i];
        }

    } else {
        Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<Matrix> &rVariable,
    Matrix &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::ConvectionOperator(Vector &rResult,
                                   const array_1d<double,3> &rConvVel,
                                   const ShapeFunctionDerivativesType &DN_DX) const
{
    if(rResult.size() != NumNodes) rResult.resize(NumNodes,false);

    for (unsigned int i = 0; i < NumNodes; i++)
    {
        rResult[i] = rConvVel[0]*DN_DX(i,0);
        for(unsigned int k = 1; k < Dim; k++)
            rResult[i] += rConvVel[k]*DN_DX(i,k);
    }
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedSystem(
    TElementData& rData, MatrixType& rLHS, VectorType& rRHS) 
{
    this->ComputeGaussPointLHSContribution(rData, rLHS);
    this->ComputeGaussPointRHSContribution(rData, rRHS);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedLHS(
    TElementData& rData, MatrixType& rLHS) 
{
    this->ComputeGaussPointLHSContribution(rData, rLHS);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedRHS(
    TElementData& rData, VectorType& rRHS) 
{
    this->ComputeGaussPointRHSContribution(rData, rRHS);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedSystemAdjoint(
    TElementData& rData, MatrixType& rLHS, VectorType& rRHS) 
{
    this->ComputeGaussPointLHSContributionAdjoint(rData, rLHS);
    this->ComputeGaussPointRHSContributionAdjoint(rData, rRHS);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedLHSAdjoint(
    TElementData& rData, MatrixType& rLHS) 
{
    this->ComputeGaussPointLHSContributionAdjoint(rData, rLHS);
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddTimeIntegratedRHSAdjoint(
    TElementData& rData, VectorType& rRHS) 
{
    this->ComputeGaussPointRHSContributionAdjoint(rData, rRHS);
}

template <>
void FluidTopologyOptimizationElement< FluidTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointLHSContribution(
    FluidTopologyOptimizationElementData<2,3,true> & rData,
    MatrixType& rLHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,3>& c = rData.SoundVelocity;

    const array_1d<double,3> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double bdf0 = rData.bdf0;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;
    
    // Get constitutive matrix
    const BoundedMatrix<double,3,3>& C = rData.C;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // const double dyn_tau = rData.DynamicTau;
    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,3> vconv = rData.Velocity - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // NAVIER-STOKES ELEMENTAL LHS MATRIX
    const double crLHS0 = C(0,0)*DN(0,0) + C(0,2)*DN(0,1);
const double crLHS1 = C(0,2)*DN(0,0);
const double crLHS2 = C(2,2)*DN(0,1) + crLHS1;
const double crLHS3 = pow(DN(0,0), 2);
const double crLHS4 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2];
const double crLHS5 = crLHS4*stab_c3;
const double crLHS6 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crLHS7 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crLHS8 = rho*stab_c2*sqrt(pow(crLHS6, 2) + pow(crLHS7, 2));
const double crLHS9 = h*(crLHS5*h + crLHS8)/stab_c1 + mu;
const double crLHS10 = pow(N[0], 2);
const double crLHS11 = DN(0,0)*crLHS6;
const double crLHS12 = DN(0,1)*crLHS7;
const double crLHS13 = crLHS11 + crLHS12;
const double crLHS14 = N[0]*rho;
const double crLHS15 = rho*time_coeff;
const double crLHS16 = bdf0*crLHS15;
const double crLHS17 = bdf0*time_coeff;
const double crLHS18 = crLHS14*crLHS17;
const double crLHS19 = N[0]*crLHS4;
const double crLHS20 = crLHS11*rho;
const double crLHS21 = crLHS12*rho;
const double crLHS22 = crLHS18 + crLHS19 + crLHS20 + crLHS21;
const double crLHS23 = 1.0/(crLHS15*dyn_tau/dt + crLHS5 + crLHS8/h + mu*stab_c1/pow(h, 2));
const double crLHS24 = 1.0*crLHS23;
const double crLHS25 = crLHS24*rho;
const double crLHS26 = crLHS13*crLHS25;
const double crLHS27 = 1.0*crLHS19;
const double crLHS28 = crLHS23*crLHS27;
const double crLHS29 = crLHS22*crLHS24;
const double crLHS30 = DN(0,0)*vconv(0,0) + DN(0,1)*vconv(0,1) + DN(1,0)*vconv(1,0) + DN(1,1)*vconv(1,1) + DN(2,0)*vconv(2,0) + DN(2,1)*vconv(2,1);
const double crLHS31 = crLHS14*crLHS30;
const double crLHS32 = crLHS10*crLHS16 + crLHS10*crLHS4 + crLHS13*crLHS14 + crLHS22*crLHS26 - crLHS22*crLHS28 + crLHS29*crLHS31;
const double crLHS33 = C(0,1)*DN(0,1) + crLHS1;
const double crLHS34 = C(1,2)*DN(0,1);
const double crLHS35 = C(2,2)*DN(0,0) + crLHS34;
const double crLHS36 = DN(0,0)*crLHS9;
const double crLHS37 = DN(0,1)*crLHS36;
const double crLHS38 = crLHS24*crLHS30;
const double crLHS39 = gauss_weight*(-N[0] + crLHS14*crLHS38 + crLHS26 - crLHS28);
const double crLHS40 = C(0,0)*DN(1,0) + C(0,2)*DN(1,1);
const double crLHS41 = C(0,2)*DN(1,0);
const double crLHS42 = C(2,2)*DN(1,1) + crLHS41;
const double crLHS43 = DN(0,0)*DN(1,0);
const double crLHS44 = N[1]*crLHS18 + N[1]*crLHS19;
const double crLHS45 = crLHS43*crLHS9 + crLHS44;
const double crLHS46 = DN(1,0)*crLHS6;
const double crLHS47 = DN(1,1)*crLHS7;
const double crLHS48 = crLHS46 + crLHS47;
const double crLHS49 = N[1]*rho;
const double crLHS50 = crLHS17*crLHS49;
const double crLHS51 = N[1]*crLHS4;
const double crLHS52 = crLHS46*rho;
const double crLHS53 = crLHS47*rho;
const double crLHS54 = crLHS50 + crLHS51 + crLHS52 + crLHS53;
const double crLHS55 = crLHS24*crLHS54;
const double crLHS56 = crLHS14*crLHS48 + crLHS26*crLHS54 - crLHS28*crLHS54 + crLHS31*crLHS55;
const double crLHS57 = C(0,1)*DN(1,1) + crLHS41;
const double crLHS58 = C(1,2)*DN(1,1);
const double crLHS59 = C(2,2)*DN(1,0) + crLHS58;
const double crLHS60 = DN(1,1)*crLHS36;
const double crLHS61 = DN(0,0)*N[1];
const double crLHS62 = DN(1,0)*N[0];
const double crLHS63 = crLHS25*crLHS30;
const double crLHS64 = C(0,0)*DN(2,0) + C(0,2)*DN(2,1);
const double crLHS65 = C(0,2)*DN(2,0);
const double crLHS66 = C(2,2)*DN(2,1) + crLHS65;
const double crLHS67 = DN(0,0)*DN(2,0);
const double crLHS68 = N[2]*crLHS18 + N[2]*crLHS19;
const double crLHS69 = crLHS67*crLHS9 + crLHS68;
const double crLHS70 = DN(2,0)*crLHS6;
const double crLHS71 = DN(2,1)*crLHS7;
const double crLHS72 = crLHS70 + crLHS71;
const double crLHS73 = N[2]*rho;
const double crLHS74 = crLHS17*crLHS73;
const double crLHS75 = N[2]*crLHS4;
const double crLHS76 = crLHS70*rho;
const double crLHS77 = crLHS71*rho;
const double crLHS78 = crLHS74 + crLHS75 + crLHS76 + crLHS77;
const double crLHS79 = crLHS24*crLHS78;
const double crLHS80 = crLHS14*crLHS72 + crLHS26*crLHS78 - crLHS28*crLHS78 + crLHS31*crLHS79;
const double crLHS81 = C(0,1)*DN(2,1) + crLHS65;
const double crLHS82 = C(1,2)*DN(2,1);
const double crLHS83 = C(2,2)*DN(2,0) + crLHS82;
const double crLHS84 = DN(2,1)*crLHS36;
const double crLHS85 = DN(0,0)*N[2];
const double crLHS86 = DN(2,0)*N[0];
const double crLHS87 = C(0,1)*DN(0,0) + crLHS34;
const double crLHS88 = C(1,1)*DN(0,1) + C(1,2)*DN(0,0);
const double crLHS89 = pow(DN(0,1), 2);
const double crLHS90 = C(0,1)*DN(1,0) + crLHS58;
const double crLHS91 = DN(0,1)*crLHS9;
const double crLHS92 = DN(1,0)*crLHS91;
const double crLHS93 = C(1,1)*DN(1,1) + C(1,2)*DN(1,0);
const double crLHS94 = DN(0,1)*DN(1,1);
const double crLHS95 = crLHS44 + crLHS9*crLHS94;
const double crLHS96 = DN(0,1)*N[1];
const double crLHS97 = DN(1,1)*N[0];
const double crLHS98 = C(0,1)*DN(2,0) + crLHS82;
const double crLHS99 = DN(2,0)*crLHS91;
const double crLHS100 = C(1,1)*DN(2,1) + C(1,2)*DN(2,0);
const double crLHS101 = DN(0,1)*DN(2,1);
const double crLHS102 = crLHS101*crLHS9 + crLHS68;
const double crLHS103 = DN(0,1)*N[2];
const double crLHS104 = DN(2,1)*N[0];
const double crLHS105 = gauss_weight*(N[0] + crLHS23*(1.0*crLHS18 + 1.0*crLHS20 + 1.0*crLHS21 + crLHS27));
const double crLHS106 = crLHS24*gauss_weight;
const double crLHS107 = crLHS106*(crLHS43 + crLHS94);
const double crLHS108 = crLHS106*(crLHS101 + crLHS67);
const double crLHS109 = crLHS25*crLHS48;
const double crLHS110 = 1.0*crLHS51;
const double crLHS111 = crLHS110*crLHS23;
const double crLHS112 = crLHS30*crLHS49;
const double crLHS113 = crLHS109*crLHS22 - crLHS111*crLHS22 + crLHS112*crLHS29 + crLHS13*crLHS49;
const double crLHS114 = pow(DN(1,0), 2);
const double crLHS115 = pow(N[1], 2);
const double crLHS116 = crLHS109*crLHS54 - crLHS111*crLHS54 + crLHS112*crLHS55 + crLHS115*crLHS16 + crLHS115*crLHS4 + crLHS48*crLHS49;
const double crLHS117 = DN(1,0)*crLHS9;
const double crLHS118 = DN(1,1)*crLHS117;
const double crLHS119 = gauss_weight*(-N[1] + crLHS109 - crLHS111 + crLHS38*crLHS49);
const double crLHS120 = DN(1,0)*DN(2,0);
const double crLHS121 = N[2]*crLHS50 + N[2]*crLHS51;
const double crLHS122 = crLHS120*crLHS9 + crLHS121;
const double crLHS123 = crLHS109*crLHS78 - crLHS111*crLHS78 + crLHS112*crLHS79 + crLHS49*crLHS72;
const double crLHS124 = DN(2,1)*crLHS117;
const double crLHS125 = DN(1,0)*N[2];
const double crLHS126 = DN(2,0)*N[1];
const double crLHS127 = pow(DN(1,1), 2);
const double crLHS128 = DN(2,0)*crLHS9;
const double crLHS129 = DN(1,1)*crLHS128;
const double crLHS130 = DN(1,1)*DN(2,1);
const double crLHS131 = crLHS121 + crLHS130*crLHS9;
const double crLHS132 = DN(1,1)*N[2];
const double crLHS133 = DN(2,1)*N[1];
const double crLHS134 = gauss_weight*(N[1] + crLHS23*(crLHS110 + 1.0*crLHS50 + 1.0*crLHS52 + 1.0*crLHS53));
const double crLHS135 = crLHS106*(crLHS120 + crLHS130);
const double crLHS136 = crLHS25*crLHS72;
const double crLHS137 = 1.0*crLHS75;
const double crLHS138 = crLHS137*crLHS23;
const double crLHS139 = crLHS30*crLHS73;
const double crLHS140 = crLHS13*crLHS73 + crLHS136*crLHS22 - crLHS138*crLHS22 + crLHS139*crLHS29;
const double crLHS141 = crLHS136*crLHS54 - crLHS138*crLHS54 + crLHS139*crLHS55 + crLHS48*crLHS73;
const double crLHS142 = pow(DN(2,0), 2);
const double crLHS143 = pow(N[2], 2);
const double crLHS144 = crLHS136*crLHS78 - crLHS138*crLHS78 + crLHS139*crLHS79 + crLHS143*crLHS16 + crLHS143*crLHS4 + crLHS72*crLHS73;
const double crLHS145 = DN(2,1)*crLHS128;
const double crLHS146 = gauss_weight*(-N[2] + crLHS136 - crLHS138 + crLHS38*crLHS73);
const double crLHS147 = pow(DN(2,1), 2);
const double crLHS148 = gauss_weight*(N[2] + crLHS23*(crLHS137 + 1.0*crLHS74 + 1.0*crLHS76 + 1.0*crLHS77));
rLHS(0,0)+=gauss_weight*(DN(0,0)*crLHS0 + DN(0,1)*crLHS2 + crLHS3*crLHS9 + crLHS32);
rLHS(0,1)+=gauss_weight*(DN(0,0)*crLHS33 + DN(0,1)*crLHS35 + crLHS37);
rLHS(0,2)+=DN(0,0)*crLHS39;
rLHS(0,3)+=gauss_weight*(DN(0,0)*crLHS40 + DN(0,1)*crLHS42 + crLHS45 + crLHS56);
rLHS(0,4)+=gauss_weight*(DN(0,0)*crLHS57 + DN(0,1)*crLHS59 + crLHS60);
rLHS(0,5)+=-gauss_weight*(-DN(1,0)*crLHS26 + DN(1,0)*crLHS28 + crLHS61 - crLHS62*crLHS63);
rLHS(0,6)+=gauss_weight*(DN(0,0)*crLHS64 + DN(0,1)*crLHS66 + crLHS69 + crLHS80);
rLHS(0,7)+=gauss_weight*(DN(0,0)*crLHS81 + DN(0,1)*crLHS83 + crLHS84);
rLHS(0,8)+=-gauss_weight*(-DN(2,0)*crLHS26 + DN(2,0)*crLHS28 - crLHS63*crLHS86 + crLHS85);
rLHS(1,0)+=gauss_weight*(DN(0,0)*crLHS2 + DN(0,1)*crLHS87 + crLHS37);
rLHS(1,1)+=gauss_weight*(DN(0,0)*crLHS35 + DN(0,1)*crLHS88 + crLHS32 + crLHS89*crLHS9);
rLHS(1,2)+=DN(0,1)*crLHS39;
rLHS(1,3)+=gauss_weight*(DN(0,0)*crLHS42 + DN(0,1)*crLHS90 + crLHS92);
rLHS(1,4)+=gauss_weight*(DN(0,0)*crLHS59 + DN(0,1)*crLHS93 + crLHS56 + crLHS95);
rLHS(1,5)+=-gauss_weight*(-DN(1,1)*crLHS26 + DN(1,1)*crLHS28 - crLHS63*crLHS97 + crLHS96);
rLHS(1,6)+=gauss_weight*(DN(0,0)*crLHS66 + DN(0,1)*crLHS98 + crLHS99);
rLHS(1,7)+=gauss_weight*(DN(0,0)*crLHS83 + DN(0,1)*crLHS100 + crLHS102 + crLHS80);
rLHS(1,8)+=-gauss_weight*(-DN(2,1)*crLHS26 + DN(2,1)*crLHS28 + crLHS103 - crLHS104*crLHS63);
rLHS(2,0)+=DN(0,0)*crLHS105;
rLHS(2,1)+=DN(0,1)*crLHS105;
rLHS(2,2)+=crLHS106*(crLHS3 + crLHS89);
rLHS(2,3)+=gauss_weight*(DN(0,0)*crLHS55 + crLHS62);
rLHS(2,4)+=gauss_weight*(DN(0,1)*crLHS55 + crLHS97);
rLHS(2,5)+=crLHS107;
rLHS(2,6)+=gauss_weight*(DN(0,0)*crLHS79 + crLHS86);
rLHS(2,7)+=gauss_weight*(DN(0,1)*crLHS79 + crLHS104);
rLHS(2,8)+=crLHS108;
rLHS(3,0)+=gauss_weight*(DN(1,0)*crLHS0 + DN(1,1)*crLHS2 + crLHS113 + crLHS45);
rLHS(3,1)+=gauss_weight*(DN(1,0)*crLHS33 + DN(1,1)*crLHS35 + crLHS92);
rLHS(3,2)+=gauss_weight*(DN(0,0)*crLHS109 - DN(0,0)*crLHS111 + crLHS61*crLHS63 - crLHS62);
rLHS(3,3)+=gauss_weight*(DN(1,0)*crLHS40 + DN(1,1)*crLHS42 + crLHS114*crLHS9 + crLHS116);
rLHS(3,4)+=gauss_weight*(DN(1,0)*crLHS57 + DN(1,1)*crLHS59 + crLHS118);
rLHS(3,5)+=DN(1,0)*crLHS119;
rLHS(3,6)+=gauss_weight*(DN(1,0)*crLHS64 + DN(1,1)*crLHS66 + crLHS122 + crLHS123);
rLHS(3,7)+=gauss_weight*(DN(1,0)*crLHS81 + DN(1,1)*crLHS83 + crLHS124);
rLHS(3,8)+=-gauss_weight*(-DN(2,0)*crLHS109 + DN(2,0)*crLHS111 + crLHS125 - crLHS126*crLHS63);
rLHS(4,0)+=gauss_weight*(DN(1,0)*crLHS2 + DN(1,1)*crLHS87 + crLHS60);
rLHS(4,1)+=gauss_weight*(DN(1,0)*crLHS35 + DN(1,1)*crLHS88 + crLHS113 + crLHS95);
rLHS(4,2)+=gauss_weight*(DN(0,1)*crLHS109 - DN(0,1)*crLHS111 + crLHS63*crLHS96 - crLHS97);
rLHS(4,3)+=gauss_weight*(DN(1,0)*crLHS42 + DN(1,1)*crLHS90 + crLHS118);
rLHS(4,4)+=gauss_weight*(DN(1,0)*crLHS59 + DN(1,1)*crLHS93 + crLHS116 + crLHS127*crLHS9);
rLHS(4,5)+=DN(1,1)*crLHS119;
rLHS(4,6)+=gauss_weight*(DN(1,0)*crLHS66 + DN(1,1)*crLHS98 + crLHS129);
rLHS(4,7)+=gauss_weight*(DN(1,0)*crLHS83 + DN(1,1)*crLHS100 + crLHS123 + crLHS131);
rLHS(4,8)+=-gauss_weight*(-DN(2,1)*crLHS109 + DN(2,1)*crLHS111 + crLHS132 - crLHS133*crLHS63);
rLHS(5,0)+=gauss_weight*(DN(1,0)*crLHS29 + crLHS61);
rLHS(5,1)+=gauss_weight*(DN(1,1)*crLHS29 + crLHS96);
rLHS(5,2)+=crLHS107;
rLHS(5,3)+=DN(1,0)*crLHS134;
rLHS(5,4)+=DN(1,1)*crLHS134;
rLHS(5,5)+=crLHS106*(crLHS114 + crLHS127);
rLHS(5,6)+=gauss_weight*(DN(1,0)*crLHS79 + crLHS126);
rLHS(5,7)+=gauss_weight*(DN(1,1)*crLHS79 + crLHS133);
rLHS(5,8)+=crLHS135;
rLHS(6,0)+=gauss_weight*(DN(2,0)*crLHS0 + DN(2,1)*crLHS2 + crLHS140 + crLHS69);
rLHS(6,1)+=gauss_weight*(DN(2,0)*crLHS33 + DN(2,1)*crLHS35 + crLHS99);
rLHS(6,2)+=gauss_weight*(DN(0,0)*crLHS136 - DN(0,0)*crLHS138 + crLHS63*crLHS85 - crLHS86);
rLHS(6,3)+=gauss_weight*(DN(2,0)*crLHS40 + DN(2,1)*crLHS42 + crLHS122 + crLHS141);
rLHS(6,4)+=gauss_weight*(DN(2,0)*crLHS57 + DN(2,1)*crLHS59 + crLHS129);
rLHS(6,5)+=gauss_weight*(DN(1,0)*crLHS136 - DN(1,0)*crLHS138 + crLHS125*crLHS63 - crLHS126);
rLHS(6,6)+=gauss_weight*(DN(2,0)*crLHS64 + DN(2,1)*crLHS66 + crLHS142*crLHS9 + crLHS144);
rLHS(6,7)+=gauss_weight*(DN(2,0)*crLHS81 + DN(2,1)*crLHS83 + crLHS145);
rLHS(6,8)+=DN(2,0)*crLHS146;
rLHS(7,0)+=gauss_weight*(DN(2,0)*crLHS2 + DN(2,1)*crLHS87 + crLHS84);
rLHS(7,1)+=gauss_weight*(DN(2,0)*crLHS35 + DN(2,1)*crLHS88 + crLHS102 + crLHS140);
rLHS(7,2)+=gauss_weight*(DN(0,1)*crLHS136 - DN(0,1)*crLHS138 + crLHS103*crLHS63 - crLHS104);
rLHS(7,3)+=gauss_weight*(DN(2,0)*crLHS42 + DN(2,1)*crLHS90 + crLHS124);
rLHS(7,4)+=gauss_weight*(DN(2,0)*crLHS59 + DN(2,1)*crLHS93 + crLHS131 + crLHS141);
rLHS(7,5)+=gauss_weight*(DN(1,1)*crLHS136 - DN(1,1)*crLHS138 + crLHS132*crLHS63 - crLHS133);
rLHS(7,6)+=gauss_weight*(DN(2,0)*crLHS66 + DN(2,1)*crLHS98 + crLHS145);
rLHS(7,7)+=gauss_weight*(DN(2,0)*crLHS83 + DN(2,1)*crLHS100 + crLHS144 + crLHS147*crLHS9);
rLHS(7,8)+=DN(2,1)*crLHS146;
rLHS(8,0)+=gauss_weight*(DN(2,0)*crLHS29 + crLHS85);
rLHS(8,1)+=gauss_weight*(DN(2,1)*crLHS29 + crLHS103);
rLHS(8,2)+=crLHS108;
rLHS(8,3)+=gauss_weight*(DN(2,0)*crLHS55 + crLHS125);
rLHS(8,4)+=gauss_weight*(DN(2,1)*crLHS55 + crLHS132);
rLHS(8,5)+=crLHS135;
rLHS(8,6)+=DN(2,0)*crLHS148;
rLHS(8,7)+=DN(2,1)*crLHS148;
rLHS(8,8)+=crLHS106*(crLHS142 + crLHS147);
    
}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointLHSContribution(
    FluidTopologyOptimizationElementData<3,4,true>& rData,
    MatrixType& rLHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,4>& c = rData.SoundVelocity;

    const array_1d<double,4> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double bdf0 = rData.bdf0;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;
    
    // Get constitutive matrix
    const BoundedMatrix<double,6,6>& C = rData.C;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // const double dyn_tau = rData.DynamicTau;
    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,3,4> vconv = rData.Velocity - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // NAVIER-STOKES ELEMENTAL LHS MATRIX
    const double crLHS0 = C(0,0)*DN(0,0) + C(0,3)*DN(0,1) + C(0,5)*DN(0,2);
const double crLHS1 = C(0,3)*DN(0,0);
const double crLHS2 = C(3,3)*DN(0,1) + C(3,5)*DN(0,2) + crLHS1;
const double crLHS3 = C(0,5)*DN(0,0);
const double crLHS4 = C(3,5)*DN(0,1) + C(5,5)*DN(0,2) + crLHS3;
const double crLHS5 = pow(DN(0,0), 2);
const double crLHS6 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2] + N[3]*alpha[3];
const double crLHS7 = crLHS6*stab_c3;
const double crLHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crLHS9 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crLHS10 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crLHS11 = rho*stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS8, 2) + pow(crLHS9, 2));
const double crLHS12 = h*(crLHS11 + crLHS7*h)/stab_c1 + mu;
const double crLHS13 = pow(N[0], 2);
const double crLHS14 = DN(0,0)*crLHS8;
const double crLHS15 = DN(0,1)*crLHS9;
const double crLHS16 = DN(0,2)*crLHS10;
const double crLHS17 = crLHS14 + crLHS15 + crLHS16;
const double crLHS18 = N[0]*rho;
const double crLHS19 = rho*time_coeff;
const double crLHS20 = bdf0*crLHS19;
const double crLHS21 = bdf0*time_coeff;
const double crLHS22 = crLHS18*crLHS21;
const double crLHS23 = N[0]*crLHS6;
const double crLHS24 = crLHS14*rho;
const double crLHS25 = crLHS15*rho;
const double crLHS26 = crLHS16*rho;
const double crLHS27 = crLHS22 + crLHS23 + crLHS24 + crLHS25 + crLHS26;
const double crLHS28 = 1.0/(crLHS11/h + crLHS19*dyn_tau/dt + crLHS7 + mu*stab_c1/pow(h, 2));
const double crLHS29 = 1.0*crLHS28;
const double crLHS30 = crLHS29*rho;
const double crLHS31 = crLHS17*crLHS30;
const double crLHS32 = 1.0*crLHS23;
const double crLHS33 = crLHS28*crLHS32;
const double crLHS34 = crLHS27*crLHS29;
const double crLHS35 = DN(0,0)*vconv(0,0) + DN(0,1)*vconv(0,1) + DN(0,2)*vconv(0,2) + DN(1,0)*vconv(1,0) + DN(1,1)*vconv(1,1) + DN(1,2)*vconv(1,2) + DN(2,0)*vconv(2,0) + DN(2,1)*vconv(2,1) + DN(2,2)*vconv(2,2) + DN(3,0)*vconv(3,0) + DN(3,1)*vconv(3,1) + DN(3,2)*vconv(3,2);
const double crLHS36 = crLHS18*crLHS35;
const double crLHS37 = crLHS13*crLHS20 + crLHS13*crLHS6 + crLHS17*crLHS18 + crLHS27*crLHS31 - crLHS27*crLHS33 + crLHS34*crLHS36;
const double crLHS38 = C(0,1)*DN(0,1) + C(0,4)*DN(0,2) + crLHS1;
const double crLHS39 = C(1,3)*DN(0,1);
const double crLHS40 = C(3,3)*DN(0,0) + C(3,4)*DN(0,2) + crLHS39;
const double crLHS41 = C(3,5)*DN(0,0);
const double crLHS42 = C(4,5)*DN(0,2);
const double crLHS43 = C(1,5)*DN(0,1) + crLHS41 + crLHS42;
const double crLHS44 = DN(0,0)*crLHS12;
const double crLHS45 = DN(0,1)*crLHS44;
const double crLHS46 = C(0,2)*DN(0,2) + C(0,4)*DN(0,1) + crLHS3;
const double crLHS47 = C(3,4)*DN(0,1);
const double crLHS48 = C(2,3)*DN(0,2) + crLHS41 + crLHS47;
const double crLHS49 = C(2,5)*DN(0,2);
const double crLHS50 = C(4,5)*DN(0,1) + C(5,5)*DN(0,0) + crLHS49;
const double crLHS51 = DN(0,2)*crLHS44;
const double crLHS52 = crLHS29*crLHS35;
const double crLHS53 = gauss_weight*(-N[0] + crLHS18*crLHS52 + crLHS31 - crLHS33);
const double crLHS54 = C(0,0)*DN(1,0) + C(0,3)*DN(1,1) + C(0,5)*DN(1,2);
const double crLHS55 = C(0,3)*DN(1,0);
const double crLHS56 = C(3,3)*DN(1,1) + C(3,5)*DN(1,2) + crLHS55;
const double crLHS57 = C(0,5)*DN(1,0);
const double crLHS58 = C(3,5)*DN(1,1) + C(5,5)*DN(1,2) + crLHS57;
const double crLHS59 = DN(0,0)*DN(1,0);
const double crLHS60 = N[1]*crLHS22 + N[1]*crLHS23;
const double crLHS61 = crLHS12*crLHS59 + crLHS60;
const double crLHS62 = DN(1,0)*crLHS8;
const double crLHS63 = DN(1,1)*crLHS9;
const double crLHS64 = DN(1,2)*crLHS10;
const double crLHS65 = crLHS62 + crLHS63 + crLHS64;
const double crLHS66 = N[1]*rho;
const double crLHS67 = crLHS21*crLHS66;
const double crLHS68 = N[1]*crLHS6;
const double crLHS69 = crLHS62*rho;
const double crLHS70 = crLHS63*rho;
const double crLHS71 = crLHS64*rho;
const double crLHS72 = crLHS67 + crLHS68 + crLHS69 + crLHS70 + crLHS71;
const double crLHS73 = crLHS29*crLHS72;
const double crLHS74 = crLHS18*crLHS65 + crLHS31*crLHS72 - crLHS33*crLHS72 + crLHS36*crLHS73;
const double crLHS75 = C(0,1)*DN(1,1) + C(0,4)*DN(1,2) + crLHS55;
const double crLHS76 = C(1,3)*DN(1,1);
const double crLHS77 = C(3,3)*DN(1,0) + C(3,4)*DN(1,2) + crLHS76;
const double crLHS78 = C(3,5)*DN(1,0);
const double crLHS79 = C(4,5)*DN(1,2);
const double crLHS80 = C(1,5)*DN(1,1) + crLHS78 + crLHS79;
const double crLHS81 = DN(1,1)*crLHS44;
const double crLHS82 = C(0,2)*DN(1,2) + C(0,4)*DN(1,1) + crLHS57;
const double crLHS83 = C(3,4)*DN(1,1);
const double crLHS84 = C(2,3)*DN(1,2) + crLHS78 + crLHS83;
const double crLHS85 = C(2,5)*DN(1,2);
const double crLHS86 = C(4,5)*DN(1,1) + C(5,5)*DN(1,0) + crLHS85;
const double crLHS87 = DN(1,2)*crLHS44;
const double crLHS88 = DN(0,0)*N[1];
const double crLHS89 = DN(1,0)*N[0];
const double crLHS90 = crLHS30*crLHS35;
const double crLHS91 = C(0,0)*DN(2,0) + C(0,3)*DN(2,1) + C(0,5)*DN(2,2);
const double crLHS92 = C(0,3)*DN(2,0);
const double crLHS93 = C(3,3)*DN(2,1) + C(3,5)*DN(2,2) + crLHS92;
const double crLHS94 = C(0,5)*DN(2,0);
const double crLHS95 = C(3,5)*DN(2,1) + C(5,5)*DN(2,2) + crLHS94;
const double crLHS96 = DN(0,0)*DN(2,0);
const double crLHS97 = N[2]*crLHS22 + N[2]*crLHS23;
const double crLHS98 = crLHS12*crLHS96 + crLHS97;
const double crLHS99 = DN(2,0)*crLHS8;
const double crLHS100 = DN(2,1)*crLHS9;
const double crLHS101 = DN(2,2)*crLHS10;
const double crLHS102 = crLHS100 + crLHS101 + crLHS99;
const double crLHS103 = N[2]*rho;
const double crLHS104 = crLHS103*crLHS21;
const double crLHS105 = N[2]*crLHS6;
const double crLHS106 = crLHS99*rho;
const double crLHS107 = crLHS100*rho;
const double crLHS108 = crLHS101*rho;
const double crLHS109 = crLHS104 + crLHS105 + crLHS106 + crLHS107 + crLHS108;
const double crLHS110 = crLHS109*crLHS29;
const double crLHS111 = crLHS102*crLHS18 + crLHS109*crLHS31 - crLHS109*crLHS33 + crLHS110*crLHS36;
const double crLHS112 = C(0,1)*DN(2,1) + C(0,4)*DN(2,2) + crLHS92;
const double crLHS113 = C(1,3)*DN(2,1);
const double crLHS114 = C(3,3)*DN(2,0) + C(3,4)*DN(2,2) + crLHS113;
const double crLHS115 = C(3,5)*DN(2,0);
const double crLHS116 = C(4,5)*DN(2,2);
const double crLHS117 = C(1,5)*DN(2,1) + crLHS115 + crLHS116;
const double crLHS118 = DN(2,1)*crLHS44;
const double crLHS119 = C(0,2)*DN(2,2) + C(0,4)*DN(2,1) + crLHS94;
const double crLHS120 = C(3,4)*DN(2,1);
const double crLHS121 = C(2,3)*DN(2,2) + crLHS115 + crLHS120;
const double crLHS122 = C(2,5)*DN(2,2);
const double crLHS123 = C(4,5)*DN(2,1) + C(5,5)*DN(2,0) + crLHS122;
const double crLHS124 = DN(2,2)*crLHS44;
const double crLHS125 = DN(0,0)*N[2];
const double crLHS126 = DN(2,0)*N[0];
const double crLHS127 = C(0,0)*DN(3,0) + C(0,3)*DN(3,1) + C(0,5)*DN(3,2);
const double crLHS128 = C(0,3)*DN(3,0);
const double crLHS129 = C(3,3)*DN(3,1) + C(3,5)*DN(3,2) + crLHS128;
const double crLHS130 = C(0,5)*DN(3,0);
const double crLHS131 = C(3,5)*DN(3,1) + C(5,5)*DN(3,2) + crLHS130;
const double crLHS132 = DN(0,0)*DN(3,0);
const double crLHS133 = N[3]*crLHS22 + N[3]*crLHS23;
const double crLHS134 = crLHS12*crLHS132 + crLHS133;
const double crLHS135 = DN(3,0)*crLHS8;
const double crLHS136 = DN(3,1)*crLHS9;
const double crLHS137 = DN(3,2)*crLHS10;
const double crLHS138 = crLHS135 + crLHS136 + crLHS137;
const double crLHS139 = N[3]*rho;
const double crLHS140 = crLHS139*crLHS21;
const double crLHS141 = N[3]*crLHS6;
const double crLHS142 = crLHS135*rho;
const double crLHS143 = crLHS136*rho;
const double crLHS144 = crLHS137*rho;
const double crLHS145 = crLHS140 + crLHS141 + crLHS142 + crLHS143 + crLHS144;
const double crLHS146 = crLHS145*crLHS29;
const double crLHS147 = crLHS138*crLHS18 + crLHS145*crLHS31 - crLHS145*crLHS33 + crLHS146*crLHS36;
const double crLHS148 = C(0,1)*DN(3,1) + C(0,4)*DN(3,2) + crLHS128;
const double crLHS149 = C(1,3)*DN(3,1);
const double crLHS150 = C(3,3)*DN(3,0) + C(3,4)*DN(3,2) + crLHS149;
const double crLHS151 = C(3,5)*DN(3,0);
const double crLHS152 = C(4,5)*DN(3,2);
const double crLHS153 = C(1,5)*DN(3,1) + crLHS151 + crLHS152;
const double crLHS154 = DN(3,1)*crLHS44;
const double crLHS155 = C(0,2)*DN(3,2) + C(0,4)*DN(3,1) + crLHS130;
const double crLHS156 = C(3,4)*DN(3,1);
const double crLHS157 = C(2,3)*DN(3,2) + crLHS151 + crLHS156;
const double crLHS158 = C(2,5)*DN(3,2);
const double crLHS159 = C(4,5)*DN(3,1) + C(5,5)*DN(3,0) + crLHS158;
const double crLHS160 = DN(3,2)*crLHS44;
const double crLHS161 = DN(0,0)*N[3];
const double crLHS162 = DN(3,0)*N[0];
const double crLHS163 = C(0,1)*DN(0,0) + C(1,5)*DN(0,2) + crLHS39;
const double crLHS164 = C(0,4)*DN(0,0) + crLHS42 + crLHS47;
const double crLHS165 = C(1,1)*DN(0,1) + C(1,3)*DN(0,0) + C(1,4)*DN(0,2);
const double crLHS166 = C(1,4)*DN(0,1);
const double crLHS167 = C(3,4)*DN(0,0) + C(4,4)*DN(0,2) + crLHS166;
const double crLHS168 = pow(DN(0,1), 2);
const double crLHS169 = C(1,2)*DN(0,2) + C(1,5)*DN(0,0) + crLHS166;
const double crLHS170 = C(2,4)*DN(0,2);
const double crLHS171 = C(4,4)*DN(0,1) + C(4,5)*DN(0,0) + crLHS170;
const double crLHS172 = DN(0,1)*crLHS12;
const double crLHS173 = DN(0,2)*crLHS172;
const double crLHS174 = C(0,1)*DN(1,0) + C(1,5)*DN(1,2) + crLHS76;
const double crLHS175 = C(0,4)*DN(1,0) + crLHS79 + crLHS83;
const double crLHS176 = DN(1,0)*crLHS172;
const double crLHS177 = C(1,1)*DN(1,1) + C(1,3)*DN(1,0) + C(1,4)*DN(1,2);
const double crLHS178 = C(1,4)*DN(1,1);
const double crLHS179 = C(3,4)*DN(1,0) + C(4,4)*DN(1,2) + crLHS178;
const double crLHS180 = DN(0,1)*DN(1,1);
const double crLHS181 = crLHS12*crLHS180;
const double crLHS182 = crLHS60 + crLHS74;
const double crLHS183 = C(1,2)*DN(1,2) + C(1,5)*DN(1,0) + crLHS178;
const double crLHS184 = C(2,4)*DN(1,2);
const double crLHS185 = C(4,4)*DN(1,1) + C(4,5)*DN(1,0) + crLHS184;
const double crLHS186 = DN(1,2)*crLHS172;
const double crLHS187 = DN(0,1)*N[1];
const double crLHS188 = DN(1,1)*N[0];
const double crLHS189 = C(0,1)*DN(2,0) + C(1,5)*DN(2,2) + crLHS113;
const double crLHS190 = C(0,4)*DN(2,0) + crLHS116 + crLHS120;
const double crLHS191 = DN(2,0)*crLHS172;
const double crLHS192 = C(1,1)*DN(2,1) + C(1,3)*DN(2,0) + C(1,4)*DN(2,2);
const double crLHS193 = C(1,4)*DN(2,1);
const double crLHS194 = C(3,4)*DN(2,0) + C(4,4)*DN(2,2) + crLHS193;
const double crLHS195 = DN(0,1)*DN(2,1);
const double crLHS196 = crLHS12*crLHS195;
const double crLHS197 = crLHS111 + crLHS97;
const double crLHS198 = C(1,2)*DN(2,2) + C(1,5)*DN(2,0) + crLHS193;
const double crLHS199 = C(2,4)*DN(2,2);
const double crLHS200 = C(4,4)*DN(2,1) + C(4,5)*DN(2,0) + crLHS199;
const double crLHS201 = DN(2,2)*crLHS172;
const double crLHS202 = DN(0,1)*N[2];
const double crLHS203 = DN(2,1)*N[0];
const double crLHS204 = C(0,1)*DN(3,0) + C(1,5)*DN(3,2) + crLHS149;
const double crLHS205 = C(0,4)*DN(3,0) + crLHS152 + crLHS156;
const double crLHS206 = DN(3,0)*crLHS172;
const double crLHS207 = C(1,1)*DN(3,1) + C(1,3)*DN(3,0) + C(1,4)*DN(3,2);
const double crLHS208 = C(1,4)*DN(3,1);
const double crLHS209 = C(3,4)*DN(3,0) + C(4,4)*DN(3,2) + crLHS208;
const double crLHS210 = DN(0,1)*DN(3,1);
const double crLHS211 = crLHS12*crLHS210;
const double crLHS212 = crLHS133 + crLHS147;
const double crLHS213 = C(1,2)*DN(3,2) + C(1,5)*DN(3,0) + crLHS208;
const double crLHS214 = C(2,4)*DN(3,2);
const double crLHS215 = C(4,4)*DN(3,1) + C(4,5)*DN(3,0) + crLHS214;
const double crLHS216 = DN(3,2)*crLHS172;
const double crLHS217 = DN(0,1)*N[3];
const double crLHS218 = DN(3,1)*N[0];
const double crLHS219 = C(0,2)*DN(0,0) + C(2,3)*DN(0,1) + crLHS49;
const double crLHS220 = C(1,2)*DN(0,1) + C(2,3)*DN(0,0) + crLHS170;
const double crLHS221 = C(2,2)*DN(0,2) + C(2,4)*DN(0,1) + C(2,5)*DN(0,0);
const double crLHS222 = pow(DN(0,2), 2);
const double crLHS223 = C(0,2)*DN(1,0) + C(2,3)*DN(1,1) + crLHS85;
const double crLHS224 = DN(0,2)*crLHS12;
const double crLHS225 = DN(1,0)*crLHS224;
const double crLHS226 = C(1,2)*DN(1,1) + C(2,3)*DN(1,0) + crLHS184;
const double crLHS227 = DN(1,1)*crLHS224;
const double crLHS228 = C(2,2)*DN(1,2) + C(2,4)*DN(1,1) + C(2,5)*DN(1,0);
const double crLHS229 = DN(0,2)*DN(1,2);
const double crLHS230 = crLHS12*crLHS229;
const double crLHS231 = DN(0,2)*N[1];
const double crLHS232 = DN(1,2)*N[0];
const double crLHS233 = C(0,2)*DN(2,0) + C(2,3)*DN(2,1) + crLHS122;
const double crLHS234 = DN(2,0)*crLHS224;
const double crLHS235 = C(1,2)*DN(2,1) + C(2,3)*DN(2,0) + crLHS199;
const double crLHS236 = DN(2,1)*crLHS224;
const double crLHS237 = C(2,2)*DN(2,2) + C(2,4)*DN(2,1) + C(2,5)*DN(2,0);
const double crLHS238 = DN(0,2)*DN(2,2);
const double crLHS239 = crLHS12*crLHS238;
const double crLHS240 = DN(0,2)*N[2];
const double crLHS241 = DN(2,2)*N[0];
const double crLHS242 = C(0,2)*DN(3,0) + C(2,3)*DN(3,1) + crLHS158;
const double crLHS243 = DN(3,0)*crLHS224;
const double crLHS244 = C(1,2)*DN(3,1) + C(2,3)*DN(3,0) + crLHS214;
const double crLHS245 = DN(3,1)*crLHS224;
const double crLHS246 = C(2,2)*DN(3,2) + C(2,4)*DN(3,1) + C(2,5)*DN(3,0);
const double crLHS247 = DN(0,2)*DN(3,2);
const double crLHS248 = crLHS12*crLHS247;
const double crLHS249 = DN(0,2)*N[3];
const double crLHS250 = DN(3,2)*N[0];
const double crLHS251 = gauss_weight*(N[0] + crLHS28*(1.0*crLHS22 + 1.0*crLHS24 + 1.0*crLHS25 + 1.0*crLHS26 + crLHS32));
const double crLHS252 = crLHS29*gauss_weight;
const double crLHS253 = crLHS252*(crLHS180 + crLHS229 + crLHS59);
const double crLHS254 = crLHS252*(crLHS195 + crLHS238 + crLHS96);
const double crLHS255 = crLHS252*(crLHS132 + crLHS210 + crLHS247);
const double crLHS256 = crLHS30*crLHS65;
const double crLHS257 = 1.0*crLHS68;
const double crLHS258 = crLHS257*crLHS28;
const double crLHS259 = crLHS35*crLHS66;
const double crLHS260 = crLHS17*crLHS66 + crLHS256*crLHS27 - crLHS258*crLHS27 + crLHS259*crLHS34;
const double crLHS261 = pow(DN(1,0), 2);
const double crLHS262 = pow(N[1], 2);
const double crLHS263 = crLHS20*crLHS262 + crLHS256*crLHS72 - crLHS258*crLHS72 + crLHS259*crLHS73 + crLHS262*crLHS6 + crLHS65*crLHS66;
const double crLHS264 = DN(1,0)*crLHS12;
const double crLHS265 = DN(1,1)*crLHS264;
const double crLHS266 = DN(1,2)*crLHS264;
const double crLHS267 = gauss_weight*(-N[1] + crLHS256 - crLHS258 + crLHS52*crLHS66);
const double crLHS268 = DN(1,0)*DN(2,0);
const double crLHS269 = N[2]*crLHS67 + N[2]*crLHS68;
const double crLHS270 = crLHS12*crLHS268 + crLHS269;
const double crLHS271 = crLHS102*crLHS66 + crLHS109*crLHS256 - crLHS109*crLHS258 + crLHS110*crLHS259;
const double crLHS272 = DN(2,1)*crLHS264;
const double crLHS273 = DN(2,2)*crLHS264;
const double crLHS274 = DN(1,0)*N[2];
const double crLHS275 = DN(2,0)*N[1];
const double crLHS276 = DN(1,0)*DN(3,0);
const double crLHS277 = N[3]*crLHS67 + N[3]*crLHS68;
const double crLHS278 = crLHS12*crLHS276 + crLHS277;
const double crLHS279 = crLHS138*crLHS66 + crLHS145*crLHS256 - crLHS145*crLHS258 + crLHS146*crLHS259;
const double crLHS280 = DN(3,1)*crLHS264;
const double crLHS281 = DN(3,2)*crLHS264;
const double crLHS282 = DN(1,0)*N[3];
const double crLHS283 = DN(3,0)*N[1];
const double crLHS284 = crLHS260 + crLHS60;
const double crLHS285 = pow(DN(1,1), 2);
const double crLHS286 = DN(1,1)*crLHS12;
const double crLHS287 = DN(1,2)*crLHS286;
const double crLHS288 = DN(2,0)*crLHS286;
const double crLHS289 = DN(1,1)*DN(2,1);
const double crLHS290 = crLHS12*crLHS289;
const double crLHS291 = crLHS269 + crLHS271;
const double crLHS292 = DN(2,2)*crLHS286;
const double crLHS293 = DN(1,1)*N[2];
const double crLHS294 = DN(2,1)*N[1];
const double crLHS295 = DN(3,0)*crLHS286;
const double crLHS296 = DN(1,1)*DN(3,1);
const double crLHS297 = crLHS12*crLHS296;
const double crLHS298 = crLHS277 + crLHS279;
const double crLHS299 = DN(3,2)*crLHS286;
const double crLHS300 = DN(1,1)*N[3];
const double crLHS301 = DN(3,1)*N[1];
const double crLHS302 = pow(DN(1,2), 2);
const double crLHS303 = DN(1,2)*crLHS12;
const double crLHS304 = DN(2,0)*crLHS303;
const double crLHS305 = DN(2,1)*crLHS303;
const double crLHS306 = DN(1,2)*DN(2,2);
const double crLHS307 = crLHS12*crLHS306;
const double crLHS308 = DN(1,2)*N[2];
const double crLHS309 = DN(2,2)*N[1];
const double crLHS310 = DN(3,0)*crLHS303;
const double crLHS311 = DN(3,1)*crLHS303;
const double crLHS312 = DN(1,2)*DN(3,2);
const double crLHS313 = crLHS12*crLHS312;
const double crLHS314 = DN(1,2)*N[3];
const double crLHS315 = DN(3,2)*N[1];
const double crLHS316 = gauss_weight*(N[1] + crLHS28*(crLHS257 + 1.0*crLHS67 + 1.0*crLHS69 + 1.0*crLHS70 + 1.0*crLHS71));
const double crLHS317 = crLHS252*(crLHS268 + crLHS289 + crLHS306);
const double crLHS318 = crLHS252*(crLHS276 + crLHS296 + crLHS312);
const double crLHS319 = crLHS102*crLHS30;
const double crLHS320 = 1.0*crLHS105;
const double crLHS321 = crLHS28*crLHS320;
const double crLHS322 = crLHS103*crLHS35;
const double crLHS323 = crLHS103*crLHS17 + crLHS27*crLHS319 - crLHS27*crLHS321 + crLHS322*crLHS34;
const double crLHS324 = crLHS103*crLHS65 + crLHS319*crLHS72 - crLHS321*crLHS72 + crLHS322*crLHS73;
const double crLHS325 = pow(DN(2,0), 2);
const double crLHS326 = pow(N[2], 2);
const double crLHS327 = crLHS102*crLHS103 + crLHS109*crLHS319 - crLHS109*crLHS321 + crLHS110*crLHS322 + crLHS20*crLHS326 + crLHS326*crLHS6;
const double crLHS328 = DN(2,0)*crLHS12;
const double crLHS329 = DN(2,1)*crLHS328;
const double crLHS330 = DN(2,2)*crLHS328;
const double crLHS331 = gauss_weight*(-N[2] + crLHS103*crLHS52 + crLHS319 - crLHS321);
const double crLHS332 = DN(2,0)*DN(3,0);
const double crLHS333 = N[3]*crLHS104 + N[3]*crLHS105;
const double crLHS334 = crLHS12*crLHS332 + crLHS333;
const double crLHS335 = crLHS103*crLHS138 + crLHS145*crLHS319 - crLHS145*crLHS321 + crLHS146*crLHS322;
const double crLHS336 = DN(3,1)*crLHS328;
const double crLHS337 = DN(3,2)*crLHS328;
const double crLHS338 = DN(2,0)*N[3];
const double crLHS339 = DN(3,0)*N[2];
const double crLHS340 = crLHS323 + crLHS97;
const double crLHS341 = crLHS269 + crLHS324;
const double crLHS342 = pow(DN(2,1), 2);
const double crLHS343 = DN(2,1)*crLHS12;
const double crLHS344 = DN(2,2)*crLHS343;
const double crLHS345 = DN(3,0)*crLHS343;
const double crLHS346 = DN(2,1)*DN(3,1);
const double crLHS347 = crLHS12*crLHS346;
const double crLHS348 = crLHS333 + crLHS335;
const double crLHS349 = DN(3,2)*crLHS343;
const double crLHS350 = DN(2,1)*N[3];
const double crLHS351 = DN(3,1)*N[2];
const double crLHS352 = pow(DN(2,2), 2);
const double crLHS353 = DN(2,2)*crLHS12;
const double crLHS354 = DN(3,0)*crLHS353;
const double crLHS355 = DN(3,1)*crLHS353;
const double crLHS356 = DN(2,2)*DN(3,2);
const double crLHS357 = crLHS12*crLHS356;
const double crLHS358 = DN(2,2)*N[3];
const double crLHS359 = DN(3,2)*N[2];
const double crLHS360 = gauss_weight*(N[2] + crLHS28*(1.0*crLHS104 + 1.0*crLHS106 + 1.0*crLHS107 + 1.0*crLHS108 + crLHS320));
const double crLHS361 = crLHS252*(crLHS332 + crLHS346 + crLHS356);
const double crLHS362 = crLHS138*crLHS30;
const double crLHS363 = 1.0*crLHS141;
const double crLHS364 = crLHS28*crLHS363;
const double crLHS365 = crLHS139*crLHS35;
const double crLHS366 = crLHS139*crLHS17 + crLHS27*crLHS362 - crLHS27*crLHS364 + crLHS34*crLHS365;
const double crLHS367 = crLHS139*crLHS65 + crLHS362*crLHS72 - crLHS364*crLHS72 + crLHS365*crLHS73;
const double crLHS368 = crLHS102*crLHS139 + crLHS109*crLHS362 - crLHS109*crLHS364 + crLHS110*crLHS365;
const double crLHS369 = pow(DN(3,0), 2);
const double crLHS370 = pow(N[3], 2);
const double crLHS371 = crLHS138*crLHS139 + crLHS145*crLHS362 - crLHS145*crLHS364 + crLHS146*crLHS365 + crLHS20*crLHS370 + crLHS370*crLHS6;
const double crLHS372 = DN(3,0)*crLHS12;
const double crLHS373 = DN(3,1)*crLHS372;
const double crLHS374 = DN(3,2)*crLHS372;
const double crLHS375 = gauss_weight*(-N[3] + crLHS139*crLHS52 + crLHS362 - crLHS364);
const double crLHS376 = crLHS133 + crLHS366;
const double crLHS377 = crLHS277 + crLHS367;
const double crLHS378 = crLHS333 + crLHS368;
const double crLHS379 = pow(DN(3,1), 2);
const double crLHS380 = DN(3,1)*DN(3,2)*crLHS12;
const double crLHS381 = pow(DN(3,2), 2);
const double crLHS382 = gauss_weight*(N[3] + crLHS28*(1.0*crLHS140 + 1.0*crLHS142 + 1.0*crLHS143 + 1.0*crLHS144 + crLHS363));
rLHS(0,0)+=gauss_weight*(DN(0,0)*crLHS0 + DN(0,1)*crLHS2 + DN(0,2)*crLHS4 + crLHS12*crLHS5 + crLHS37);
rLHS(0,1)+=gauss_weight*(DN(0,0)*crLHS38 + DN(0,1)*crLHS40 + DN(0,2)*crLHS43 + crLHS45);
rLHS(0,2)+=gauss_weight*(DN(0,0)*crLHS46 + DN(0,1)*crLHS48 + DN(0,2)*crLHS50 + crLHS51);
rLHS(0,3)+=DN(0,0)*crLHS53;
rLHS(0,4)+=gauss_weight*(DN(0,0)*crLHS54 + DN(0,1)*crLHS56 + DN(0,2)*crLHS58 + crLHS61 + crLHS74);
rLHS(0,5)+=gauss_weight*(DN(0,0)*crLHS75 + DN(0,1)*crLHS77 + DN(0,2)*crLHS80 + crLHS81);
rLHS(0,6)+=gauss_weight*(DN(0,0)*crLHS82 + DN(0,1)*crLHS84 + DN(0,2)*crLHS86 + crLHS87);
rLHS(0,7)+=-gauss_weight*(-DN(1,0)*crLHS31 + DN(1,0)*crLHS33 + crLHS88 - crLHS89*crLHS90);
rLHS(0,8)+=gauss_weight*(DN(0,0)*crLHS91 + DN(0,1)*crLHS93 + DN(0,2)*crLHS95 + crLHS111 + crLHS98);
rLHS(0,9)+=gauss_weight*(DN(0,0)*crLHS112 + DN(0,1)*crLHS114 + DN(0,2)*crLHS117 + crLHS118);
rLHS(0,10)+=gauss_weight*(DN(0,0)*crLHS119 + DN(0,1)*crLHS121 + DN(0,2)*crLHS123 + crLHS124);
rLHS(0,11)+=-gauss_weight*(-DN(2,0)*crLHS31 + DN(2,0)*crLHS33 + crLHS125 - crLHS126*crLHS90);
rLHS(0,12)+=gauss_weight*(DN(0,0)*crLHS127 + DN(0,1)*crLHS129 + DN(0,2)*crLHS131 + crLHS134 + crLHS147);
rLHS(0,13)+=gauss_weight*(DN(0,0)*crLHS148 + DN(0,1)*crLHS150 + DN(0,2)*crLHS153 + crLHS154);
rLHS(0,14)+=gauss_weight*(DN(0,0)*crLHS155 + DN(0,1)*crLHS157 + DN(0,2)*crLHS159 + crLHS160);
rLHS(0,15)+=-gauss_weight*(-DN(3,0)*crLHS31 + DN(3,0)*crLHS33 + crLHS161 - crLHS162*crLHS90);
rLHS(1,0)+=gauss_weight*(DN(0,0)*crLHS2 + DN(0,1)*crLHS163 + DN(0,2)*crLHS164 + crLHS45);
rLHS(1,1)+=gauss_weight*(DN(0,0)*crLHS40 + DN(0,1)*crLHS165 + DN(0,2)*crLHS167 + crLHS12*crLHS168 + crLHS37);
rLHS(1,2)+=gauss_weight*(DN(0,0)*crLHS48 + DN(0,1)*crLHS169 + DN(0,2)*crLHS171 + crLHS173);
rLHS(1,3)+=DN(0,1)*crLHS53;
rLHS(1,4)+=gauss_weight*(DN(0,0)*crLHS56 + DN(0,1)*crLHS174 + DN(0,2)*crLHS175 + crLHS176);
rLHS(1,5)+=gauss_weight*(DN(0,0)*crLHS77 + DN(0,1)*crLHS177 + DN(0,2)*crLHS179 + crLHS181 + crLHS182);
rLHS(1,6)+=gauss_weight*(DN(0,0)*crLHS84 + DN(0,1)*crLHS183 + DN(0,2)*crLHS185 + crLHS186);
rLHS(1,7)+=-gauss_weight*(-DN(1,1)*crLHS31 + DN(1,1)*crLHS33 + crLHS187 - crLHS188*crLHS90);
rLHS(1,8)+=gauss_weight*(DN(0,0)*crLHS93 + DN(0,1)*crLHS189 + DN(0,2)*crLHS190 + crLHS191);
rLHS(1,9)+=gauss_weight*(DN(0,0)*crLHS114 + DN(0,1)*crLHS192 + DN(0,2)*crLHS194 + crLHS196 + crLHS197);
rLHS(1,10)+=gauss_weight*(DN(0,0)*crLHS121 + DN(0,1)*crLHS198 + DN(0,2)*crLHS200 + crLHS201);
rLHS(1,11)+=-gauss_weight*(-DN(2,1)*crLHS31 + DN(2,1)*crLHS33 + crLHS202 - crLHS203*crLHS90);
rLHS(1,12)+=gauss_weight*(DN(0,0)*crLHS129 + DN(0,1)*crLHS204 + DN(0,2)*crLHS205 + crLHS206);
rLHS(1,13)+=gauss_weight*(DN(0,0)*crLHS150 + DN(0,1)*crLHS207 + DN(0,2)*crLHS209 + crLHS211 + crLHS212);
rLHS(1,14)+=gauss_weight*(DN(0,0)*crLHS157 + DN(0,1)*crLHS213 + DN(0,2)*crLHS215 + crLHS216);
rLHS(1,15)+=-gauss_weight*(-DN(3,1)*crLHS31 + DN(3,1)*crLHS33 + crLHS217 - crLHS218*crLHS90);
rLHS(2,0)+=gauss_weight*(DN(0,0)*crLHS4 + DN(0,1)*crLHS164 + DN(0,2)*crLHS219 + crLHS51);
rLHS(2,1)+=gauss_weight*(DN(0,0)*crLHS43 + DN(0,1)*crLHS167 + DN(0,2)*crLHS220 + crLHS173);
rLHS(2,2)+=gauss_weight*(DN(0,0)*crLHS50 + DN(0,1)*crLHS171 + DN(0,2)*crLHS221 + crLHS12*crLHS222 + crLHS37);
rLHS(2,3)+=DN(0,2)*crLHS53;
rLHS(2,4)+=gauss_weight*(DN(0,0)*crLHS58 + DN(0,1)*crLHS175 + DN(0,2)*crLHS223 + crLHS225);
rLHS(2,5)+=gauss_weight*(DN(0,0)*crLHS80 + DN(0,1)*crLHS179 + DN(0,2)*crLHS226 + crLHS227);
rLHS(2,6)+=gauss_weight*(DN(0,0)*crLHS86 + DN(0,1)*crLHS185 + DN(0,2)*crLHS228 + crLHS182 + crLHS230);
rLHS(2,7)+=-gauss_weight*(-DN(1,2)*crLHS31 + DN(1,2)*crLHS33 + crLHS231 - crLHS232*crLHS90);
rLHS(2,8)+=gauss_weight*(DN(0,0)*crLHS95 + DN(0,1)*crLHS190 + DN(0,2)*crLHS233 + crLHS234);
rLHS(2,9)+=gauss_weight*(DN(0,0)*crLHS117 + DN(0,1)*crLHS194 + DN(0,2)*crLHS235 + crLHS236);
rLHS(2,10)+=gauss_weight*(DN(0,0)*crLHS123 + DN(0,1)*crLHS200 + DN(0,2)*crLHS237 + crLHS197 + crLHS239);
rLHS(2,11)+=-gauss_weight*(-DN(2,2)*crLHS31 + DN(2,2)*crLHS33 + crLHS240 - crLHS241*crLHS90);
rLHS(2,12)+=gauss_weight*(DN(0,0)*crLHS131 + DN(0,1)*crLHS205 + DN(0,2)*crLHS242 + crLHS243);
rLHS(2,13)+=gauss_weight*(DN(0,0)*crLHS153 + DN(0,1)*crLHS209 + DN(0,2)*crLHS244 + crLHS245);
rLHS(2,14)+=gauss_weight*(DN(0,0)*crLHS159 + DN(0,1)*crLHS215 + DN(0,2)*crLHS246 + crLHS212 + crLHS248);
rLHS(2,15)+=-gauss_weight*(-DN(3,2)*crLHS31 + DN(3,2)*crLHS33 + crLHS249 - crLHS250*crLHS90);
rLHS(3,0)+=DN(0,0)*crLHS251;
rLHS(3,1)+=DN(0,1)*crLHS251;
rLHS(3,2)+=DN(0,2)*crLHS251;
rLHS(3,3)+=crLHS252*(crLHS168 + crLHS222 + crLHS5);
rLHS(3,4)+=gauss_weight*(DN(0,0)*crLHS73 + crLHS89);
rLHS(3,5)+=gauss_weight*(DN(0,1)*crLHS73 + crLHS188);
rLHS(3,6)+=gauss_weight*(DN(0,2)*crLHS73 + crLHS232);
rLHS(3,7)+=crLHS253;
rLHS(3,8)+=gauss_weight*(DN(0,0)*crLHS110 + crLHS126);
rLHS(3,9)+=gauss_weight*(DN(0,1)*crLHS110 + crLHS203);
rLHS(3,10)+=gauss_weight*(DN(0,2)*crLHS110 + crLHS241);
rLHS(3,11)+=crLHS254;
rLHS(3,12)+=gauss_weight*(DN(0,0)*crLHS146 + crLHS162);
rLHS(3,13)+=gauss_weight*(DN(0,1)*crLHS146 + crLHS218);
rLHS(3,14)+=gauss_weight*(DN(0,2)*crLHS146 + crLHS250);
rLHS(3,15)+=crLHS255;
rLHS(4,0)+=gauss_weight*(DN(1,0)*crLHS0 + DN(1,1)*crLHS2 + DN(1,2)*crLHS4 + crLHS260 + crLHS61);
rLHS(4,1)+=gauss_weight*(DN(1,0)*crLHS38 + DN(1,1)*crLHS40 + DN(1,2)*crLHS43 + crLHS176);
rLHS(4,2)+=gauss_weight*(DN(1,0)*crLHS46 + DN(1,1)*crLHS48 + DN(1,2)*crLHS50 + crLHS225);
rLHS(4,3)+=gauss_weight*(DN(0,0)*crLHS256 - DN(0,0)*crLHS258 + crLHS88*crLHS90 - crLHS89);
rLHS(4,4)+=gauss_weight*(DN(1,0)*crLHS54 + DN(1,1)*crLHS56 + DN(1,2)*crLHS58 + crLHS12*crLHS261 + crLHS263);
rLHS(4,5)+=gauss_weight*(DN(1,0)*crLHS75 + DN(1,1)*crLHS77 + DN(1,2)*crLHS80 + crLHS265);
rLHS(4,6)+=gauss_weight*(DN(1,0)*crLHS82 + DN(1,1)*crLHS84 + DN(1,2)*crLHS86 + crLHS266);
rLHS(4,7)+=DN(1,0)*crLHS267;
rLHS(4,8)+=gauss_weight*(DN(1,0)*crLHS91 + DN(1,1)*crLHS93 + DN(1,2)*crLHS95 + crLHS270 + crLHS271);
rLHS(4,9)+=gauss_weight*(DN(1,0)*crLHS112 + DN(1,1)*crLHS114 + DN(1,2)*crLHS117 + crLHS272);
rLHS(4,10)+=gauss_weight*(DN(1,0)*crLHS119 + DN(1,1)*crLHS121 + DN(1,2)*crLHS123 + crLHS273);
rLHS(4,11)+=-gauss_weight*(-DN(2,0)*crLHS256 + DN(2,0)*crLHS258 + crLHS274 - crLHS275*crLHS90);
rLHS(4,12)+=gauss_weight*(DN(1,0)*crLHS127 + DN(1,1)*crLHS129 + DN(1,2)*crLHS131 + crLHS278 + crLHS279);
rLHS(4,13)+=gauss_weight*(DN(1,0)*crLHS148 + DN(1,1)*crLHS150 + DN(1,2)*crLHS153 + crLHS280);
rLHS(4,14)+=gauss_weight*(DN(1,0)*crLHS155 + DN(1,1)*crLHS157 + DN(1,2)*crLHS159 + crLHS281);
rLHS(4,15)+=-gauss_weight*(-DN(3,0)*crLHS256 + DN(3,0)*crLHS258 + crLHS282 - crLHS283*crLHS90);
rLHS(5,0)+=gauss_weight*(DN(1,0)*crLHS2 + DN(1,1)*crLHS163 + DN(1,2)*crLHS164 + crLHS81);
rLHS(5,1)+=gauss_weight*(DN(1,0)*crLHS40 + DN(1,1)*crLHS165 + DN(1,2)*crLHS167 + crLHS181 + crLHS284);
rLHS(5,2)+=gauss_weight*(DN(1,0)*crLHS48 + DN(1,1)*crLHS169 + DN(1,2)*crLHS171 + crLHS227);
rLHS(5,3)+=gauss_weight*(DN(0,1)*crLHS256 - DN(0,1)*crLHS258 + crLHS187*crLHS90 - crLHS188);
rLHS(5,4)+=gauss_weight*(DN(1,0)*crLHS56 + DN(1,1)*crLHS174 + DN(1,2)*crLHS175 + crLHS265);
rLHS(5,5)+=gauss_weight*(DN(1,0)*crLHS77 + DN(1,1)*crLHS177 + DN(1,2)*crLHS179 + crLHS12*crLHS285 + crLHS263);
rLHS(5,6)+=gauss_weight*(DN(1,0)*crLHS84 + DN(1,1)*crLHS183 + DN(1,2)*crLHS185 + crLHS287);
rLHS(5,7)+=DN(1,1)*crLHS267;
rLHS(5,8)+=gauss_weight*(DN(1,0)*crLHS93 + DN(1,1)*crLHS189 + DN(1,2)*crLHS190 + crLHS288);
rLHS(5,9)+=gauss_weight*(DN(1,0)*crLHS114 + DN(1,1)*crLHS192 + DN(1,2)*crLHS194 + crLHS290 + crLHS291);
rLHS(5,10)+=gauss_weight*(DN(1,0)*crLHS121 + DN(1,1)*crLHS198 + DN(1,2)*crLHS200 + crLHS292);
rLHS(5,11)+=-gauss_weight*(-DN(2,1)*crLHS256 + DN(2,1)*crLHS258 + crLHS293 - crLHS294*crLHS90);
rLHS(5,12)+=gauss_weight*(DN(1,0)*crLHS129 + DN(1,1)*crLHS204 + DN(1,2)*crLHS205 + crLHS295);
rLHS(5,13)+=gauss_weight*(DN(1,0)*crLHS150 + DN(1,1)*crLHS207 + DN(1,2)*crLHS209 + crLHS297 + crLHS298);
rLHS(5,14)+=gauss_weight*(DN(1,0)*crLHS157 + DN(1,1)*crLHS213 + DN(1,2)*crLHS215 + crLHS299);
rLHS(5,15)+=-gauss_weight*(-DN(3,1)*crLHS256 + DN(3,1)*crLHS258 + crLHS300 - crLHS301*crLHS90);
rLHS(6,0)+=gauss_weight*(DN(1,0)*crLHS4 + DN(1,1)*crLHS164 + DN(1,2)*crLHS219 + crLHS87);
rLHS(6,1)+=gauss_weight*(DN(1,0)*crLHS43 + DN(1,1)*crLHS167 + DN(1,2)*crLHS220 + crLHS186);
rLHS(6,2)+=gauss_weight*(DN(1,0)*crLHS50 + DN(1,1)*crLHS171 + DN(1,2)*crLHS221 + crLHS230 + crLHS284);
rLHS(6,3)+=gauss_weight*(DN(0,2)*crLHS256 - DN(0,2)*crLHS258 + crLHS231*crLHS90 - crLHS232);
rLHS(6,4)+=gauss_weight*(DN(1,0)*crLHS58 + DN(1,1)*crLHS175 + DN(1,2)*crLHS223 + crLHS266);
rLHS(6,5)+=gauss_weight*(DN(1,0)*crLHS80 + DN(1,1)*crLHS179 + DN(1,2)*crLHS226 + crLHS287);
rLHS(6,6)+=gauss_weight*(DN(1,0)*crLHS86 + DN(1,1)*crLHS185 + DN(1,2)*crLHS228 + crLHS12*crLHS302 + crLHS263);
rLHS(6,7)+=DN(1,2)*crLHS267;
rLHS(6,8)+=gauss_weight*(DN(1,0)*crLHS95 + DN(1,1)*crLHS190 + DN(1,2)*crLHS233 + crLHS304);
rLHS(6,9)+=gauss_weight*(DN(1,0)*crLHS117 + DN(1,1)*crLHS194 + DN(1,2)*crLHS235 + crLHS305);
rLHS(6,10)+=gauss_weight*(DN(1,0)*crLHS123 + DN(1,1)*crLHS200 + DN(1,2)*crLHS237 + crLHS291 + crLHS307);
rLHS(6,11)+=-gauss_weight*(-DN(2,2)*crLHS256 + DN(2,2)*crLHS258 + crLHS308 - crLHS309*crLHS90);
rLHS(6,12)+=gauss_weight*(DN(1,0)*crLHS131 + DN(1,1)*crLHS205 + DN(1,2)*crLHS242 + crLHS310);
rLHS(6,13)+=gauss_weight*(DN(1,0)*crLHS153 + DN(1,1)*crLHS209 + DN(1,2)*crLHS244 + crLHS311);
rLHS(6,14)+=gauss_weight*(DN(1,0)*crLHS159 + DN(1,1)*crLHS215 + DN(1,2)*crLHS246 + crLHS298 + crLHS313);
rLHS(6,15)+=-gauss_weight*(-DN(3,2)*crLHS256 + DN(3,2)*crLHS258 + crLHS314 - crLHS315*crLHS90);
rLHS(7,0)+=gauss_weight*(DN(1,0)*crLHS34 + crLHS88);
rLHS(7,1)+=gauss_weight*(DN(1,1)*crLHS34 + crLHS187);
rLHS(7,2)+=gauss_weight*(DN(1,2)*crLHS34 + crLHS231);
rLHS(7,3)+=crLHS253;
rLHS(7,4)+=DN(1,0)*crLHS316;
rLHS(7,5)+=DN(1,1)*crLHS316;
rLHS(7,6)+=DN(1,2)*crLHS316;
rLHS(7,7)+=crLHS252*(crLHS261 + crLHS285 + crLHS302);
rLHS(7,8)+=gauss_weight*(DN(1,0)*crLHS110 + crLHS275);
rLHS(7,9)+=gauss_weight*(DN(1,1)*crLHS110 + crLHS294);
rLHS(7,10)+=gauss_weight*(DN(1,2)*crLHS110 + crLHS309);
rLHS(7,11)+=crLHS317;
rLHS(7,12)+=gauss_weight*(DN(1,0)*crLHS146 + crLHS283);
rLHS(7,13)+=gauss_weight*(DN(1,1)*crLHS146 + crLHS301);
rLHS(7,14)+=gauss_weight*(DN(1,2)*crLHS146 + crLHS315);
rLHS(7,15)+=crLHS318;
rLHS(8,0)+=gauss_weight*(DN(2,0)*crLHS0 + DN(2,1)*crLHS2 + DN(2,2)*crLHS4 + crLHS323 + crLHS98);
rLHS(8,1)+=gauss_weight*(DN(2,0)*crLHS38 + DN(2,1)*crLHS40 + DN(2,2)*crLHS43 + crLHS191);
rLHS(8,2)+=gauss_weight*(DN(2,0)*crLHS46 + DN(2,1)*crLHS48 + DN(2,2)*crLHS50 + crLHS234);
rLHS(8,3)+=gauss_weight*(DN(0,0)*crLHS319 - DN(0,0)*crLHS321 + crLHS125*crLHS90 - crLHS126);
rLHS(8,4)+=gauss_weight*(DN(2,0)*crLHS54 + DN(2,1)*crLHS56 + DN(2,2)*crLHS58 + crLHS270 + crLHS324);
rLHS(8,5)+=gauss_weight*(DN(2,0)*crLHS75 + DN(2,1)*crLHS77 + DN(2,2)*crLHS80 + crLHS288);
rLHS(8,6)+=gauss_weight*(DN(2,0)*crLHS82 + DN(2,1)*crLHS84 + DN(2,2)*crLHS86 + crLHS304);
rLHS(8,7)+=gauss_weight*(DN(1,0)*crLHS319 - DN(1,0)*crLHS321 + crLHS274*crLHS90 - crLHS275);
rLHS(8,8)+=gauss_weight*(DN(2,0)*crLHS91 + DN(2,1)*crLHS93 + DN(2,2)*crLHS95 + crLHS12*crLHS325 + crLHS327);
rLHS(8,9)+=gauss_weight*(DN(2,0)*crLHS112 + DN(2,1)*crLHS114 + DN(2,2)*crLHS117 + crLHS329);
rLHS(8,10)+=gauss_weight*(DN(2,0)*crLHS119 + DN(2,1)*crLHS121 + DN(2,2)*crLHS123 + crLHS330);
rLHS(8,11)+=DN(2,0)*crLHS331;
rLHS(8,12)+=gauss_weight*(DN(2,0)*crLHS127 + DN(2,1)*crLHS129 + DN(2,2)*crLHS131 + crLHS334 + crLHS335);
rLHS(8,13)+=gauss_weight*(DN(2,0)*crLHS148 + DN(2,1)*crLHS150 + DN(2,2)*crLHS153 + crLHS336);
rLHS(8,14)+=gauss_weight*(DN(2,0)*crLHS155 + DN(2,1)*crLHS157 + DN(2,2)*crLHS159 + crLHS337);
rLHS(8,15)+=-gauss_weight*(-DN(3,0)*crLHS319 + DN(3,0)*crLHS321 + crLHS338 - crLHS339*crLHS90);
rLHS(9,0)+=gauss_weight*(DN(2,0)*crLHS2 + DN(2,1)*crLHS163 + DN(2,2)*crLHS164 + crLHS118);
rLHS(9,1)+=gauss_weight*(DN(2,0)*crLHS40 + DN(2,1)*crLHS165 + DN(2,2)*crLHS167 + crLHS196 + crLHS340);
rLHS(9,2)+=gauss_weight*(DN(2,0)*crLHS48 + DN(2,1)*crLHS169 + DN(2,2)*crLHS171 + crLHS236);
rLHS(9,3)+=gauss_weight*(DN(0,1)*crLHS319 - DN(0,1)*crLHS321 + crLHS202*crLHS90 - crLHS203);
rLHS(9,4)+=gauss_weight*(DN(2,0)*crLHS56 + DN(2,1)*crLHS174 + DN(2,2)*crLHS175 + crLHS272);
rLHS(9,5)+=gauss_weight*(DN(2,0)*crLHS77 + DN(2,1)*crLHS177 + DN(2,2)*crLHS179 + crLHS290 + crLHS341);
rLHS(9,6)+=gauss_weight*(DN(2,0)*crLHS84 + DN(2,1)*crLHS183 + DN(2,2)*crLHS185 + crLHS305);
rLHS(9,7)+=gauss_weight*(DN(1,1)*crLHS319 - DN(1,1)*crLHS321 + crLHS293*crLHS90 - crLHS294);
rLHS(9,8)+=gauss_weight*(DN(2,0)*crLHS93 + DN(2,1)*crLHS189 + DN(2,2)*crLHS190 + crLHS329);
rLHS(9,9)+=gauss_weight*(DN(2,0)*crLHS114 + DN(2,1)*crLHS192 + DN(2,2)*crLHS194 + crLHS12*crLHS342 + crLHS327);
rLHS(9,10)+=gauss_weight*(DN(2,0)*crLHS121 + DN(2,1)*crLHS198 + DN(2,2)*crLHS200 + crLHS344);
rLHS(9,11)+=DN(2,1)*crLHS331;
rLHS(9,12)+=gauss_weight*(DN(2,0)*crLHS129 + DN(2,1)*crLHS204 + DN(2,2)*crLHS205 + crLHS345);
rLHS(9,13)+=gauss_weight*(DN(2,0)*crLHS150 + DN(2,1)*crLHS207 + DN(2,2)*crLHS209 + crLHS347 + crLHS348);
rLHS(9,14)+=gauss_weight*(DN(2,0)*crLHS157 + DN(2,1)*crLHS213 + DN(2,2)*crLHS215 + crLHS349);
rLHS(9,15)+=-gauss_weight*(-DN(3,1)*crLHS319 + DN(3,1)*crLHS321 + crLHS350 - crLHS351*crLHS90);
rLHS(10,0)+=gauss_weight*(DN(2,0)*crLHS4 + DN(2,1)*crLHS164 + DN(2,2)*crLHS219 + crLHS124);
rLHS(10,1)+=gauss_weight*(DN(2,0)*crLHS43 + DN(2,1)*crLHS167 + DN(2,2)*crLHS220 + crLHS201);
rLHS(10,2)+=gauss_weight*(DN(2,0)*crLHS50 + DN(2,1)*crLHS171 + DN(2,2)*crLHS221 + crLHS239 + crLHS340);
rLHS(10,3)+=gauss_weight*(DN(0,2)*crLHS319 - DN(0,2)*crLHS321 + crLHS240*crLHS90 - crLHS241);
rLHS(10,4)+=gauss_weight*(DN(2,0)*crLHS58 + DN(2,1)*crLHS175 + DN(2,2)*crLHS223 + crLHS273);
rLHS(10,5)+=gauss_weight*(DN(2,0)*crLHS80 + DN(2,1)*crLHS179 + DN(2,2)*crLHS226 + crLHS292);
rLHS(10,6)+=gauss_weight*(DN(2,0)*crLHS86 + DN(2,1)*crLHS185 + DN(2,2)*crLHS228 + crLHS307 + crLHS341);
rLHS(10,7)+=gauss_weight*(DN(1,2)*crLHS319 - DN(1,2)*crLHS321 + crLHS308*crLHS90 - crLHS309);
rLHS(10,8)+=gauss_weight*(DN(2,0)*crLHS95 + DN(2,1)*crLHS190 + DN(2,2)*crLHS233 + crLHS330);
rLHS(10,9)+=gauss_weight*(DN(2,0)*crLHS117 + DN(2,1)*crLHS194 + DN(2,2)*crLHS235 + crLHS344);
rLHS(10,10)+=gauss_weight*(DN(2,0)*crLHS123 + DN(2,1)*crLHS200 + DN(2,2)*crLHS237 + crLHS12*crLHS352 + crLHS327);
rLHS(10,11)+=DN(2,2)*crLHS331;
rLHS(10,12)+=gauss_weight*(DN(2,0)*crLHS131 + DN(2,1)*crLHS205 + DN(2,2)*crLHS242 + crLHS354);
rLHS(10,13)+=gauss_weight*(DN(2,0)*crLHS153 + DN(2,1)*crLHS209 + DN(2,2)*crLHS244 + crLHS355);
rLHS(10,14)+=gauss_weight*(DN(2,0)*crLHS159 + DN(2,1)*crLHS215 + DN(2,2)*crLHS246 + crLHS348 + crLHS357);
rLHS(10,15)+=-gauss_weight*(-DN(3,2)*crLHS319 + DN(3,2)*crLHS321 + crLHS358 - crLHS359*crLHS90);
rLHS(11,0)+=gauss_weight*(DN(2,0)*crLHS34 + crLHS125);
rLHS(11,1)+=gauss_weight*(DN(2,1)*crLHS34 + crLHS202);
rLHS(11,2)+=gauss_weight*(DN(2,2)*crLHS34 + crLHS240);
rLHS(11,3)+=crLHS254;
rLHS(11,4)+=gauss_weight*(DN(2,0)*crLHS73 + crLHS274);
rLHS(11,5)+=gauss_weight*(DN(2,1)*crLHS73 + crLHS293);
rLHS(11,6)+=gauss_weight*(DN(2,2)*crLHS73 + crLHS308);
rLHS(11,7)+=crLHS317;
rLHS(11,8)+=DN(2,0)*crLHS360;
rLHS(11,9)+=DN(2,1)*crLHS360;
rLHS(11,10)+=DN(2,2)*crLHS360;
rLHS(11,11)+=crLHS252*(crLHS325 + crLHS342 + crLHS352);
rLHS(11,12)+=gauss_weight*(DN(2,0)*crLHS146 + crLHS339);
rLHS(11,13)+=gauss_weight*(DN(2,1)*crLHS146 + crLHS351);
rLHS(11,14)+=gauss_weight*(DN(2,2)*crLHS146 + crLHS359);
rLHS(11,15)+=crLHS361;
rLHS(12,0)+=gauss_weight*(DN(3,0)*crLHS0 + DN(3,1)*crLHS2 + DN(3,2)*crLHS4 + crLHS134 + crLHS366);
rLHS(12,1)+=gauss_weight*(DN(3,0)*crLHS38 + DN(3,1)*crLHS40 + DN(3,2)*crLHS43 + crLHS206);
rLHS(12,2)+=gauss_weight*(DN(3,0)*crLHS46 + DN(3,1)*crLHS48 + DN(3,2)*crLHS50 + crLHS243);
rLHS(12,3)+=gauss_weight*(DN(0,0)*crLHS362 - DN(0,0)*crLHS364 + crLHS161*crLHS90 - crLHS162);
rLHS(12,4)+=gauss_weight*(DN(3,0)*crLHS54 + DN(3,1)*crLHS56 + DN(3,2)*crLHS58 + crLHS278 + crLHS367);
rLHS(12,5)+=gauss_weight*(DN(3,0)*crLHS75 + DN(3,1)*crLHS77 + DN(3,2)*crLHS80 + crLHS295);
rLHS(12,6)+=gauss_weight*(DN(3,0)*crLHS82 + DN(3,1)*crLHS84 + DN(3,2)*crLHS86 + crLHS310);
rLHS(12,7)+=gauss_weight*(DN(1,0)*crLHS362 - DN(1,0)*crLHS364 + crLHS282*crLHS90 - crLHS283);
rLHS(12,8)+=gauss_weight*(DN(3,0)*crLHS91 + DN(3,1)*crLHS93 + DN(3,2)*crLHS95 + crLHS334 + crLHS368);
rLHS(12,9)+=gauss_weight*(DN(3,0)*crLHS112 + DN(3,1)*crLHS114 + DN(3,2)*crLHS117 + crLHS345);
rLHS(12,10)+=gauss_weight*(DN(3,0)*crLHS119 + DN(3,1)*crLHS121 + DN(3,2)*crLHS123 + crLHS354);
rLHS(12,11)+=gauss_weight*(DN(2,0)*crLHS362 - DN(2,0)*crLHS364 + crLHS338*crLHS90 - crLHS339);
rLHS(12,12)+=gauss_weight*(DN(3,0)*crLHS127 + DN(3,1)*crLHS129 + DN(3,2)*crLHS131 + crLHS12*crLHS369 + crLHS371);
rLHS(12,13)+=gauss_weight*(DN(3,0)*crLHS148 + DN(3,1)*crLHS150 + DN(3,2)*crLHS153 + crLHS373);
rLHS(12,14)+=gauss_weight*(DN(3,0)*crLHS155 + DN(3,1)*crLHS157 + DN(3,2)*crLHS159 + crLHS374);
rLHS(12,15)+=DN(3,0)*crLHS375;
rLHS(13,0)+=gauss_weight*(DN(3,0)*crLHS2 + DN(3,1)*crLHS163 + DN(3,2)*crLHS164 + crLHS154);
rLHS(13,1)+=gauss_weight*(DN(3,0)*crLHS40 + DN(3,1)*crLHS165 + DN(3,2)*crLHS167 + crLHS211 + crLHS376);
rLHS(13,2)+=gauss_weight*(DN(3,0)*crLHS48 + DN(3,1)*crLHS169 + DN(3,2)*crLHS171 + crLHS245);
rLHS(13,3)+=gauss_weight*(DN(0,1)*crLHS362 - DN(0,1)*crLHS364 + crLHS217*crLHS90 - crLHS218);
rLHS(13,4)+=gauss_weight*(DN(3,0)*crLHS56 + DN(3,1)*crLHS174 + DN(3,2)*crLHS175 + crLHS280);
rLHS(13,5)+=gauss_weight*(DN(3,0)*crLHS77 + DN(3,1)*crLHS177 + DN(3,2)*crLHS179 + crLHS297 + crLHS377);
rLHS(13,6)+=gauss_weight*(DN(3,0)*crLHS84 + DN(3,1)*crLHS183 + DN(3,2)*crLHS185 + crLHS311);
rLHS(13,7)+=gauss_weight*(DN(1,1)*crLHS362 - DN(1,1)*crLHS364 + crLHS300*crLHS90 - crLHS301);
rLHS(13,8)+=gauss_weight*(DN(3,0)*crLHS93 + DN(3,1)*crLHS189 + DN(3,2)*crLHS190 + crLHS336);
rLHS(13,9)+=gauss_weight*(DN(3,0)*crLHS114 + DN(3,1)*crLHS192 + DN(3,2)*crLHS194 + crLHS347 + crLHS378);
rLHS(13,10)+=gauss_weight*(DN(3,0)*crLHS121 + DN(3,1)*crLHS198 + DN(3,2)*crLHS200 + crLHS355);
rLHS(13,11)+=gauss_weight*(DN(2,1)*crLHS362 - DN(2,1)*crLHS364 + crLHS350*crLHS90 - crLHS351);
rLHS(13,12)+=gauss_weight*(DN(3,0)*crLHS129 + DN(3,1)*crLHS204 + DN(3,2)*crLHS205 + crLHS373);
rLHS(13,13)+=gauss_weight*(DN(3,0)*crLHS150 + DN(3,1)*crLHS207 + DN(3,2)*crLHS209 + crLHS12*crLHS379 + crLHS371);
rLHS(13,14)+=gauss_weight*(DN(3,0)*crLHS157 + DN(3,1)*crLHS213 + DN(3,2)*crLHS215 + crLHS380);
rLHS(13,15)+=DN(3,1)*crLHS375;
rLHS(14,0)+=gauss_weight*(DN(3,0)*crLHS4 + DN(3,1)*crLHS164 + DN(3,2)*crLHS219 + crLHS160);
rLHS(14,1)+=gauss_weight*(DN(3,0)*crLHS43 + DN(3,1)*crLHS167 + DN(3,2)*crLHS220 + crLHS216);
rLHS(14,2)+=gauss_weight*(DN(3,0)*crLHS50 + DN(3,1)*crLHS171 + DN(3,2)*crLHS221 + crLHS248 + crLHS376);
rLHS(14,3)+=gauss_weight*(DN(0,2)*crLHS362 - DN(0,2)*crLHS364 + crLHS249*crLHS90 - crLHS250);
rLHS(14,4)+=gauss_weight*(DN(3,0)*crLHS58 + DN(3,1)*crLHS175 + DN(3,2)*crLHS223 + crLHS281);
rLHS(14,5)+=gauss_weight*(DN(3,0)*crLHS80 + DN(3,1)*crLHS179 + DN(3,2)*crLHS226 + crLHS299);
rLHS(14,6)+=gauss_weight*(DN(3,0)*crLHS86 + DN(3,1)*crLHS185 + DN(3,2)*crLHS228 + crLHS313 + crLHS377);
rLHS(14,7)+=gauss_weight*(DN(1,2)*crLHS362 - DN(1,2)*crLHS364 + crLHS314*crLHS90 - crLHS315);
rLHS(14,8)+=gauss_weight*(DN(3,0)*crLHS95 + DN(3,1)*crLHS190 + DN(3,2)*crLHS233 + crLHS337);
rLHS(14,9)+=gauss_weight*(DN(3,0)*crLHS117 + DN(3,1)*crLHS194 + DN(3,2)*crLHS235 + crLHS349);
rLHS(14,10)+=gauss_weight*(DN(3,0)*crLHS123 + DN(3,1)*crLHS200 + DN(3,2)*crLHS237 + crLHS357 + crLHS378);
rLHS(14,11)+=gauss_weight*(DN(2,2)*crLHS362 - DN(2,2)*crLHS364 + crLHS358*crLHS90 - crLHS359);
rLHS(14,12)+=gauss_weight*(DN(3,0)*crLHS131 + DN(3,1)*crLHS205 + DN(3,2)*crLHS242 + crLHS374);
rLHS(14,13)+=gauss_weight*(DN(3,0)*crLHS153 + DN(3,1)*crLHS209 + DN(3,2)*crLHS244 + crLHS380);
rLHS(14,14)+=gauss_weight*(DN(3,0)*crLHS159 + DN(3,1)*crLHS215 + DN(3,2)*crLHS246 + crLHS12*crLHS381 + crLHS371);
rLHS(14,15)+=DN(3,2)*crLHS375;
rLHS(15,0)+=gauss_weight*(DN(3,0)*crLHS34 + crLHS161);
rLHS(15,1)+=gauss_weight*(DN(3,1)*crLHS34 + crLHS217);
rLHS(15,2)+=gauss_weight*(DN(3,2)*crLHS34 + crLHS249);
rLHS(15,3)+=crLHS255;
rLHS(15,4)+=gauss_weight*(DN(3,0)*crLHS73 + crLHS282);
rLHS(15,5)+=gauss_weight*(DN(3,1)*crLHS73 + crLHS300);
rLHS(15,6)+=gauss_weight*(DN(3,2)*crLHS73 + crLHS314);
rLHS(15,7)+=crLHS318;
rLHS(15,8)+=gauss_weight*(DN(3,0)*crLHS110 + crLHS338);
rLHS(15,9)+=gauss_weight*(DN(3,1)*crLHS110 + crLHS350);
rLHS(15,10)+=gauss_weight*(DN(3,2)*crLHS110 + crLHS358);
rLHS(15,11)+=crLHS361;
rLHS(15,12)+=DN(3,0)*crLHS382;
rLHS(15,13)+=DN(3,1)*crLHS382;
rLHS(15,14)+=DN(3,2)*crLHS382;
rLHS(15,15)+=crLHS252*(crLHS369 + crLHS379 + crLHS381);

}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointRHSContribution(
    FluidTopologyOptimizationElementData<2,3,true>& rData,
    VectorType& rRHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,3>& c = rData.SoundVelocity;

    const array_1d<double,3> alpha = rData.Resistance;

    const double h = rData.ElementSize;

    const double dt = rData.DeltaTime;
    const double bdf0 = rData.bdf0;
    const double bdf1 = rData.bdf1;
    const double bdf2 = rData.bdf2;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // const double dyn_tau = rData.DynamicTau;
    // Stabilization parameters
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,3>& v = rData.Velocity;
    const BoundedMatrix<double,2,3>& vn = rData.Velocity_OldStep1;
    const BoundedMatrix<double,2,3>& vnn = rData.Velocity_OldStep2;
    const BoundedMatrix<double,2,3>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,2,3> vconv = rData.Velocity - rData.MeshVelocity;
    const BoundedMatrix<double,2,3>& f = rData.BodyForce;
    const array_1d<double,3>& p = rData.Pressure;
    // const array_1d<double,3>& pn = rData.Pressure_OldStep1;
    // const array_1d<double,3>& pnn = rData.Pressure_OldStep2;
    const array_1d<double,3>& stress = rData.ShearStress;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // NAVIER-STOKES ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*p[0] + N[1]*p[1] + N[2]*p[2];
const double crRHS1 = rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0));
const double crRHS2 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2];
const double crRHS3 = crRHS2*(N[0]*v(0,0) + N[1]*v(1,0) + N[2]*v(2,0));
const double crRHS4 = N[0]*(bdf0*v(0,0) + bdf1*vn(0,0) + bdf2*vnn(0,0)) + N[1]*(bdf0*v(1,0) + bdf1*vn(1,0) + bdf2*vnn(1,0)) + N[2]*(bdf0*v(2,0) + bdf1*vn(2,0) + bdf2*vnn(2,0));
const double crRHS5 = N[0]*rho;
const double crRHS6 = crRHS5*time_coeff;
const double crRHS7 = DN(0,0)*v(0,0) + DN(1,0)*v(1,0) + DN(2,0)*v(2,0);
const double crRHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crRHS9 = crRHS7*crRHS8;
const double crRHS10 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crRHS11 = crRHS10*(DN(0,1)*v(0,0) + DN(1,1)*v(1,0) + DN(2,1)*v(2,0));
const double crRHS12 = crRHS11 + crRHS9;
const double crRHS13 = DN(0,1)*v(0,1) + DN(1,1)*v(1,1) + DN(2,1)*v(2,1);
const double crRHS14 = crRHS13 + crRHS7;
const double crRHS15 = crRHS2*stab_c3;
const double crRHS16 = rho*stab_c2*sqrt(pow(crRHS10, 2) + pow(crRHS8, 2));
const double crRHS17 = crRHS14*(h*(crRHS15*h + crRHS16)/stab_c1 + mu);
const double crRHS18 = rho*time_coeff;
const double crRHS19 = crRHS18*crRHS4;
const double crRHS20 = 1.0/(crRHS15 + crRHS16/h + crRHS18*dyn_tau/dt + mu*stab_c1/pow(h, 2));
const double crRHS21 = crRHS20*(DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] - crRHS1 + crRHS11*rho + crRHS19 + crRHS3 + crRHS9*rho);
const double crRHS22 = N[0]*crRHS2;
const double crRHS23 = DN(0,0)*vconv(0,0) + DN(0,1)*vconv(0,1) + DN(1,0)*vconv(1,0) + DN(1,1)*vconv(1,1) + DN(2,0)*vconv(2,0) + DN(2,1)*vconv(2,1);
const double crRHS24 = crRHS23*crRHS5;
const double crRHS25 = rho*(DN(0,0)*crRHS8 + DN(0,1)*crRHS10);
const double crRHS26 = rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1));
const double crRHS27 = crRHS2*(N[0]*v(0,1) + N[1]*v(1,1) + N[2]*v(2,1));
const double crRHS28 = N[0]*(bdf0*v(0,1) + bdf1*vn(0,1) + bdf2*vnn(0,1)) + N[1]*(bdf0*v(1,1) + bdf1*vn(1,1) + bdf2*vnn(1,1)) + N[2]*(bdf0*v(2,1) + bdf1*vn(2,1) + bdf2*vnn(2,1));
const double crRHS29 = crRHS8*(DN(0,0)*v(0,1) + DN(1,0)*v(1,1) + DN(2,0)*v(2,1));
const double crRHS30 = crRHS10*crRHS13;
const double crRHS31 = crRHS29 + crRHS30;
const double crRHS32 = crRHS18*crRHS28;
const double crRHS33 = crRHS20*(DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] - crRHS26 + crRHS27 + crRHS29*rho + crRHS30*rho + crRHS32);
const double crRHS34 = N[1]*rho;
const double crRHS35 = N[1]*crRHS2;
const double crRHS36 = crRHS23*crRHS34;
const double crRHS37 = rho*(DN(1,0)*crRHS8 + DN(1,1)*crRHS10);
const double crRHS38 = N[2]*rho;
const double crRHS39 = N[2]*crRHS2;
const double crRHS40 = crRHS23*crRHS38;
const double crRHS41 = rho*(DN(2,0)*crRHS8 + DN(2,1)*crRHS10);
rRHS[0]+=-gauss_weight*(-DN(0,0)*crRHS0 + DN(0,0)*crRHS17 + DN(0,0)*stress[0] + DN(0,1)*stress[2] - N[0]*crRHS1 + N[0]*crRHS3 + crRHS12*crRHS5 - crRHS21*crRHS22 + crRHS21*crRHS24 + crRHS21*crRHS25 + crRHS4*crRHS6);
rRHS[1]+=-gauss_weight*(DN(0,0)*stress[2] - DN(0,1)*crRHS0 + DN(0,1)*crRHS17 + DN(0,1)*stress[1] - N[0]*crRHS26 + N[0]*crRHS27 - crRHS22*crRHS33 + crRHS24*crRHS33 + crRHS25*crRHS33 + crRHS28*crRHS6 + crRHS31*crRHS5);
rRHS[2]+=-gauss_weight*(DN(0,0)*crRHS21 + DN(0,1)*crRHS33 + N[0]*crRHS14);
rRHS[3]+=-gauss_weight*(-DN(1,0)*crRHS0 + DN(1,0)*crRHS17 + DN(1,0)*stress[0] + DN(1,1)*stress[2] - N[1]*crRHS1 + N[1]*crRHS19 + N[1]*crRHS3 + crRHS12*crRHS34 - crRHS21*crRHS35 + crRHS21*crRHS36 + crRHS21*crRHS37);
rRHS[4]+=-gauss_weight*(DN(1,0)*stress[2] - DN(1,1)*crRHS0 + DN(1,1)*crRHS17 + DN(1,1)*stress[1] - N[1]*crRHS26 + N[1]*crRHS27 + N[1]*crRHS32 + crRHS31*crRHS34 - crRHS33*crRHS35 + crRHS33*crRHS36 + crRHS33*crRHS37);
rRHS[5]+=-gauss_weight*(DN(1,0)*crRHS21 + DN(1,1)*crRHS33 + N[1]*crRHS14);
rRHS[6]+=-gauss_weight*(-DN(2,0)*crRHS0 + DN(2,0)*crRHS17 + DN(2,0)*stress[0] + DN(2,1)*stress[2] - N[2]*crRHS1 + N[2]*crRHS19 + N[2]*crRHS3 + crRHS12*crRHS38 - crRHS21*crRHS39 + crRHS21*crRHS40 + crRHS21*crRHS41);
rRHS[7]+=-gauss_weight*(DN(2,0)*stress[2] - DN(2,1)*crRHS0 + DN(2,1)*crRHS17 + DN(2,1)*stress[1] - N[2]*crRHS26 + N[2]*crRHS27 + N[2]*crRHS32 + crRHS31*crRHS38 - crRHS33*crRHS39 + crRHS33*crRHS40 + crRHS33*crRHS41);
rRHS[8]+=-gauss_weight*(DN(2,0)*crRHS21 + DN(2,1)*crRHS33 + N[2]*crRHS14);

}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointRHSContribution(
    FluidTopologyOptimizationElementData<3,4,true>& rData,
    VectorType& rRHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,4>& c = rData.SoundVelocity;

    const array_1d<double,4> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double bdf0 = rData.bdf0;
    const double bdf1 = rData.bdf1;
    const double bdf2 = rData.bdf2;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // const double dyn_tau = rData.DynamicTau;
    // Stabilization parameters
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,3,4>& v = rData.Velocity;
    const BoundedMatrix<double,3,4>& vn = rData.Velocity_OldStep1;
    const BoundedMatrix<double,3,4>& vnn = rData.Velocity_OldStep2;
    const BoundedMatrix<double,3,4>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,3,4> vconv = rData.Velocity - rData.MeshVelocity;
    const BoundedMatrix<double,3,4>& f = rData.BodyForce;
    const array_1d<double,4>& p = rData.Pressure;
    // const array_1d<double,4>& pn = rData.Pressure_OldStep1;
    // const array_1d<double,4>& pnn = rData.Pressure_OldStep2;
    const array_1d<double,6>& stress = rData.ShearStress;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // NAVIER-STOKES ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*p[0] + N[1]*p[1] + N[2]*p[2] + N[3]*p[3];
const double crRHS1 = rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0) + N[3]*f(3,0));
const double crRHS2 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2] + N[3]*alpha[3];
const double crRHS3 = crRHS2*(N[0]*v(0,0) + N[1]*v(1,0) + N[2]*v(2,0) + N[3]*v(3,0));
const double crRHS4 = N[0]*(bdf0*v(0,0) + bdf1*vn(0,0) + bdf2*vnn(0,0)) + N[1]*(bdf0*v(1,0) + bdf1*vn(1,0) + bdf2*vnn(1,0)) + N[2]*(bdf0*v(2,0) + bdf1*vn(2,0) + bdf2*vnn(2,0)) + N[3]*(bdf0*v(3,0) + bdf1*vn(3,0) + bdf2*vnn(3,0));
const double crRHS5 = N[0]*rho;
const double crRHS6 = crRHS5*time_coeff;
const double crRHS7 = DN(0,0)*v(0,0) + DN(1,0)*v(1,0) + DN(2,0)*v(2,0) + DN(3,0)*v(3,0);
const double crRHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crRHS9 = crRHS7*crRHS8;
const double crRHS10 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crRHS11 = crRHS10*(DN(0,1)*v(0,0) + DN(1,1)*v(1,0) + DN(2,1)*v(2,0) + DN(3,1)*v(3,0));
const double crRHS12 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crRHS13 = crRHS12*(DN(0,2)*v(0,0) + DN(1,2)*v(1,0) + DN(2,2)*v(2,0) + DN(3,2)*v(3,0));
const double crRHS14 = crRHS11 + crRHS13 + crRHS9;
const double crRHS15 = DN(0,1)*v(0,1) + DN(1,1)*v(1,1) + DN(2,1)*v(2,1) + DN(3,1)*v(3,1);
const double crRHS16 = DN(0,2)*v(0,2) + DN(1,2)*v(1,2) + DN(2,2)*v(2,2) + DN(3,2)*v(3,2);
const double crRHS17 = crRHS15 + crRHS16 + crRHS7;
const double crRHS18 = crRHS2*stab_c3;
const double crRHS19 = rho*stab_c2*sqrt(pow(crRHS10, 2) + pow(crRHS12, 2) + pow(crRHS8, 2));
const double crRHS20 = crRHS17*(h*(crRHS18*h + crRHS19)/stab_c1 + mu);
const double crRHS21 = rho*time_coeff;
const double crRHS22 = crRHS21*crRHS4;
const double crRHS23 = 1.0/(crRHS18 + crRHS19/h + crRHS21*dyn_tau/dt + mu*stab_c1/pow(h, 2));
const double crRHS24 = crRHS23*(DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + DN(3,0)*p[3] - crRHS1 + crRHS11*rho + crRHS13*rho + crRHS22 + crRHS3 + crRHS9*rho);
const double crRHS25 = N[0]*crRHS2;
const double crRHS26 = DN(0,0)*vconv(0,0) + DN(0,1)*vconv(0,1) + DN(0,2)*vconv(0,2) + DN(1,0)*vconv(1,0) + DN(1,1)*vconv(1,1) + DN(1,2)*vconv(1,2) + DN(2,0)*vconv(2,0) + DN(2,1)*vconv(2,1) + DN(2,2)*vconv(2,2) + DN(3,0)*vconv(3,0) + DN(3,1)*vconv(3,1) + DN(3,2)*vconv(3,2);
const double crRHS27 = crRHS26*crRHS5;
const double crRHS28 = rho*(DN(0,0)*crRHS8 + DN(0,1)*crRHS10 + DN(0,2)*crRHS12);
const double crRHS29 = rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1) + N[3]*f(3,1));
const double crRHS30 = crRHS2*(N[0]*v(0,1) + N[1]*v(1,1) + N[2]*v(2,1) + N[3]*v(3,1));
const double crRHS31 = N[0]*(bdf0*v(0,1) + bdf1*vn(0,1) + bdf2*vnn(0,1)) + N[1]*(bdf0*v(1,1) + bdf1*vn(1,1) + bdf2*vnn(1,1)) + N[2]*(bdf0*v(2,1) + bdf1*vn(2,1) + bdf2*vnn(2,1)) + N[3]*(bdf0*v(3,1) + bdf1*vn(3,1) + bdf2*vnn(3,1));
const double crRHS32 = crRHS8*(DN(0,0)*v(0,1) + DN(1,0)*v(1,1) + DN(2,0)*v(2,1) + DN(3,0)*v(3,1));
const double crRHS33 = crRHS10*crRHS15;
const double crRHS34 = crRHS12*(DN(0,2)*v(0,1) + DN(1,2)*v(1,1) + DN(2,2)*v(2,1) + DN(3,2)*v(3,1));
const double crRHS35 = crRHS32 + crRHS33 + crRHS34;
const double crRHS36 = crRHS21*crRHS31;
const double crRHS37 = crRHS23*(DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + DN(3,1)*p[3] - crRHS29 + crRHS30 + crRHS32*rho + crRHS33*rho + crRHS34*rho + crRHS36);
const double crRHS38 = rho*(N[0]*f(0,2) + N[1]*f(1,2) + N[2]*f(2,2) + N[3]*f(3,2));
const double crRHS39 = crRHS2*(N[0]*v(0,2) + N[1]*v(1,2) + N[2]*v(2,2) + N[3]*v(3,2));
const double crRHS40 = N[0]*(bdf0*v(0,2) + bdf1*vn(0,2) + bdf2*vnn(0,2)) + N[1]*(bdf0*v(1,2) + bdf1*vn(1,2) + bdf2*vnn(1,2)) + N[2]*(bdf0*v(2,2) + bdf1*vn(2,2) + bdf2*vnn(2,2)) + N[3]*(bdf0*v(3,2) + bdf1*vn(3,2) + bdf2*vnn(3,2));
const double crRHS41 = crRHS8*(DN(0,0)*v(0,2) + DN(1,0)*v(1,2) + DN(2,0)*v(2,2) + DN(3,0)*v(3,2));
const double crRHS42 = crRHS10*(DN(0,1)*v(0,2) + DN(1,1)*v(1,2) + DN(2,1)*v(2,2) + DN(3,1)*v(3,2));
const double crRHS43 = crRHS12*crRHS16;
const double crRHS44 = crRHS41 + crRHS42 + crRHS43;
const double crRHS45 = crRHS21*crRHS40;
const double crRHS46 = crRHS23*(DN(0,2)*p[0] + DN(1,2)*p[1] + DN(2,2)*p[2] + DN(3,2)*p[3] - crRHS38 + crRHS39 + crRHS41*rho + crRHS42*rho + crRHS43*rho + crRHS45);
const double crRHS47 = N[1]*rho;
const double crRHS48 = N[1]*crRHS2;
const double crRHS49 = crRHS26*crRHS47;
const double crRHS50 = rho*(DN(1,0)*crRHS8 + DN(1,1)*crRHS10 + DN(1,2)*crRHS12);
const double crRHS51 = N[2]*rho;
const double crRHS52 = N[2]*crRHS2;
const double crRHS53 = crRHS26*crRHS51;
const double crRHS54 = rho*(DN(2,0)*crRHS8 + DN(2,1)*crRHS10 + DN(2,2)*crRHS12);
const double crRHS55 = N[3]*rho;
const double crRHS56 = N[3]*crRHS2;
const double crRHS57 = crRHS26*crRHS55;
const double crRHS58 = rho*(DN(3,0)*crRHS8 + DN(3,1)*crRHS10 + DN(3,2)*crRHS12);
rRHS[0]+=-gauss_weight*(-DN(0,0)*crRHS0 + DN(0,0)*crRHS20 + DN(0,0)*stress[0] + DN(0,1)*stress[3] + DN(0,2)*stress[5] - N[0]*crRHS1 + N[0]*crRHS3 + crRHS14*crRHS5 - crRHS24*crRHS25 + crRHS24*crRHS27 + crRHS24*crRHS28 + crRHS4*crRHS6);
rRHS[1]+=-gauss_weight*(DN(0,0)*stress[3] - DN(0,1)*crRHS0 + DN(0,1)*crRHS20 + DN(0,1)*stress[1] + DN(0,2)*stress[4] - N[0]*crRHS29 + N[0]*crRHS30 - crRHS25*crRHS37 + crRHS27*crRHS37 + crRHS28*crRHS37 + crRHS31*crRHS6 + crRHS35*crRHS5);
rRHS[2]+=-gauss_weight*(DN(0,0)*stress[5] + DN(0,1)*stress[4] - DN(0,2)*crRHS0 + DN(0,2)*crRHS20 + DN(0,2)*stress[2] - N[0]*crRHS38 + N[0]*crRHS39 - crRHS25*crRHS46 + crRHS27*crRHS46 + crRHS28*crRHS46 + crRHS40*crRHS6 + crRHS44*crRHS5);
rRHS[3]+=-gauss_weight*(DN(0,0)*crRHS24 + DN(0,1)*crRHS37 + DN(0,2)*crRHS46 + N[0]*crRHS17);
rRHS[4]+=-gauss_weight*(-DN(1,0)*crRHS0 + DN(1,0)*crRHS20 + DN(1,0)*stress[0] + DN(1,1)*stress[3] + DN(1,2)*stress[5] - N[1]*crRHS1 + N[1]*crRHS22 + N[1]*crRHS3 + crRHS14*crRHS47 - crRHS24*crRHS48 + crRHS24*crRHS49 + crRHS24*crRHS50);
rRHS[5]+=-gauss_weight*(DN(1,0)*stress[3] - DN(1,1)*crRHS0 + DN(1,1)*crRHS20 + DN(1,1)*stress[1] + DN(1,2)*stress[4] - N[1]*crRHS29 + N[1]*crRHS30 + N[1]*crRHS36 + crRHS35*crRHS47 - crRHS37*crRHS48 + crRHS37*crRHS49 + crRHS37*crRHS50);
rRHS[6]+=-gauss_weight*(DN(1,0)*stress[5] + DN(1,1)*stress[4] - DN(1,2)*crRHS0 + DN(1,2)*crRHS20 + DN(1,2)*stress[2] - N[1]*crRHS38 + N[1]*crRHS39 + N[1]*crRHS45 + crRHS44*crRHS47 - crRHS46*crRHS48 + crRHS46*crRHS49 + crRHS46*crRHS50);
rRHS[7]+=-gauss_weight*(DN(1,0)*crRHS24 + DN(1,1)*crRHS37 + DN(1,2)*crRHS46 + N[1]*crRHS17);
rRHS[8]+=-gauss_weight*(-DN(2,0)*crRHS0 + DN(2,0)*crRHS20 + DN(2,0)*stress[0] + DN(2,1)*stress[3] + DN(2,2)*stress[5] - N[2]*crRHS1 + N[2]*crRHS22 + N[2]*crRHS3 + crRHS14*crRHS51 - crRHS24*crRHS52 + crRHS24*crRHS53 + crRHS24*crRHS54);
rRHS[9]+=-gauss_weight*(DN(2,0)*stress[3] - DN(2,1)*crRHS0 + DN(2,1)*crRHS20 + DN(2,1)*stress[1] + DN(2,2)*stress[4] - N[2]*crRHS29 + N[2]*crRHS30 + N[2]*crRHS36 + crRHS35*crRHS51 - crRHS37*crRHS52 + crRHS37*crRHS53 + crRHS37*crRHS54);
rRHS[10]+=-gauss_weight*(DN(2,0)*stress[5] + DN(2,1)*stress[4] - DN(2,2)*crRHS0 + DN(2,2)*crRHS20 + DN(2,2)*stress[2] - N[2]*crRHS38 + N[2]*crRHS39 + N[2]*crRHS45 + crRHS44*crRHS51 - crRHS46*crRHS52 + crRHS46*crRHS53 + crRHS46*crRHS54);
rRHS[11]+=-gauss_weight*(DN(2,0)*crRHS24 + DN(2,1)*crRHS37 + DN(2,2)*crRHS46 + N[2]*crRHS17);
rRHS[12]+=-gauss_weight*(-DN(3,0)*crRHS0 + DN(3,0)*crRHS20 + DN(3,0)*stress[0] + DN(3,1)*stress[3] + DN(3,2)*stress[5] - N[3]*crRHS1 + N[3]*crRHS22 + N[3]*crRHS3 + crRHS14*crRHS55 - crRHS24*crRHS56 + crRHS24*crRHS57 + crRHS24*crRHS58);
rRHS[13]+=-gauss_weight*(DN(3,0)*stress[3] - DN(3,1)*crRHS0 + DN(3,1)*crRHS20 + DN(3,1)*stress[1] + DN(3,2)*stress[4] - N[3]*crRHS29 + N[3]*crRHS30 + N[3]*crRHS36 + crRHS35*crRHS55 - crRHS37*crRHS56 + crRHS37*crRHS57 + crRHS37*crRHS58);
rRHS[14]+=-gauss_weight*(DN(3,0)*stress[5] + DN(3,1)*stress[4] - DN(3,2)*crRHS0 + DN(3,2)*crRHS20 + DN(3,2)*stress[2] - N[3]*crRHS38 + N[3]*crRHS39 + N[3]*crRHS45 + crRHS44*crRHS55 - crRHS46*crRHS56 + crRHS46*crRHS57 + crRHS46*crRHS58);
rRHS[15]+=-gauss_weight*(DN(3,0)*crRHS24 + DN(3,1)*crRHS37 + DN(3,2)*crRHS46 + N[3]*crRHS17);

}

namespace {
template<class TData>
double RelativeSpeed(const TData& rData)
{
    double squared_speed = 0.0;
    for (std::size_t d = 0; d < rData.Convection_velocity_adj.size2(); ++d) {
        double component = 0.0;
        for (std::size_t i = 0; i < rData.N.size(); ++i) {
            component += rData.N[i] * (rData.Convection_velocity_adj(i,d) - rData.MeshVelocity(i,d));
        }
        squared_speed += component * component;
    }
    return std::sqrt(squared_speed);
}
} // namespace

template<class TElementData>
void FluidTopologyOptimizationElement<TElementData>::CalculateStabilizationSensitivity(
    VectorType& rOutput, const ProcessInfo& rCurrentProcessInfo) const
{
    TElementData data;
    data.Initialize(*this, rCurrentProcessInfo);
    // Use the primal material response even during the optimization stage.
    data.TopOptProblemStage = 1;
    data.Convection_velocity_adj = data.Velocity;
    Vector weights;
    Matrix shape_functions;
    ShapeFunctionDerivativesArrayType gradients;
    CalculateGeometryData(weights, shape_functions, gradients);
    rOutput.resize(NumNodes, false);
    noalias(rOutput) = ZeroVector(NumNodes);
    for (unsigned int g = 0; g < weights.size(); ++g) {
        UpdateIntegrationPointData(data, g, weights[g], row(shape_functions, g), gradients[g]);
        AddGaussPointStabilizationSensitivity(data, rOutput);
    }
}

template<>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<2,3,true>>::AddGaussPointStabilizationSensitivity(
    const FluidTopologyOptimizationElementData<2,3,true>& rData, VectorType& rOutput) const
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    const double h = rData.ElementSize;
    const double speed = RelativeSpeed(rData);
    const double gauss_weight = rData.Weight;
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;
    const auto& N = rData.N;
    const auto& DN = rData.DN_DX;
    const auto& alpha = rData.Resistance;
    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const double time_coeff = rData.TopOptTimeCoefficient;
    const auto& acceleration = rData.PrimalAcceleration;
    const auto& v_conv_ns = rData.Velocity;
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& f = rData.BodyForce;
    const auto& p = rData.Pressure;
    const auto& v_adj = rData.Velocity_adj;
    const auto& p_adj = rData.Pressure_adj;
    const double crOutput0 = pow(h, 2);
const double crOutput1 = DN(0,0)*v_adj(0,0) + DN(1,0)*v_adj(1,0) + DN(2,0)*v_adj(2,0);
const double crOutput2 = DN(0,1)*v_adj(0,1) + DN(1,1)*v_adj(1,1) + DN(2,1)*v_adj(2,1);
const double crOutput3 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0);
const double crOutput4 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1);
const double crOutput5 = DN(0,0)*p_adj[0] + DN(1,0)*p_adj[1] + DN(2,0)*p_adj[2];
const double crOutput6 = N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0);
const double crOutput7 = rho*time_coeff;
const double crOutput8 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2];
const double crOutput9 = crOutput8*stab_c3;
const double crOutput10 = crOutput7*dyn_tau/dt + crOutput9 + rho*speed*stab_c2/h + mu*stab_c1/crOutput0;
const double crOutput11 = 1.0/crOutput10;
const double crOutput12 = crOutput11*crOutput6;
const double crOutput13 = DN(0,1)*p_adj[0] + DN(1,1)*p_adj[1] + DN(2,1)*p_adj[2];
const double crOutput14 = N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1);
const double crOutput15 = crOutput11*crOutput14;
const double crOutput16 = crOutput6*crOutput8;
const double crOutput17 = N[0]*v_adj(0,0) + N[1]*v_adj(1,0) + N[2]*v_adj(2,0);
const double crOutput18 = crOutput11*crOutput17;
const double crOutput19 = crOutput14*crOutput8;
const double crOutput20 = N[0]*v_adj(0,1) + N[1]*v_adj(1,1) + N[2]*v_adj(2,1);
const double crOutput21 = crOutput11*crOutput20;
const double crOutput22 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crOutput23 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crOutput24 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crOutput25 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crOutput26 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crOutput27 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crOutput28 = rho*(DN(0,0)*crOutput22 + DN(0,1)*crOutput23 + DN(1,0)*crOutput24 + DN(1,1)*crOutput25 + DN(2,0)*crOutput26 + DN(2,1)*crOutput27);
const double crOutput29 = N[0]*crOutput22 + N[1]*crOutput24 + N[2]*crOutput26;
const double crOutput30 = N[0]*crOutput23 + N[1]*crOutput25 + N[2]*crOutput27;
const double crOutput31 = rho*(crOutput1*crOutput29 + crOutput30*(DN(0,1)*v_adj(0,0) + DN(1,1)*v_adj(1,0) + DN(2,1)*v_adj(2,0)));
const double crOutput32 = rho*(crOutput2*crOutput30 + crOutput29*(DN(0,0)*v_adj(0,1) + DN(1,0)*v_adj(1,1) + DN(2,0)*v_adj(2,1)));
const double crOutput33 = rho*(-N[0]*crOutput22 - N[1]*crOutput24 - N[2]*crOutput26);
const double crOutput34 = rho*(-N[0]*crOutput23 - N[1]*crOutput25 - N[2]*crOutput27);
const double crOutput35 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + crOutput16 + crOutput3*crOutput33 + crOutput34*(DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0)) + crOutput7*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0));
const double crOutput36 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + crOutput19 + crOutput33*(DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1)) + crOutput34*crOutput4 + crOutput7*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1)) - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1));
const double crOutput37 = 1.0/pow(crOutput10, 2);
const double crOutput38 = crOutput37*stab_c3;
const double crOutput39 = crOutput35*crOutput38;
const double crOutput40 = crOutput36*crOutput38;
const double crOutput41 = crOutput37*crOutput9;
const double crOutput42 = gauss_weight*(-crOutput0*stab_c3*(crOutput1 + crOutput2)*(crOutput3 + crOutput4)/stab_c1 + crOutput12*crOutput31 - crOutput12*crOutput5 - crOutput13*crOutput15 + crOutput13*crOutput40 + crOutput14*crOutput21*crOutput28 + crOutput15*crOutput32 + crOutput16*crOutput18 - crOutput17*crOutput28*crOutput39 - crOutput17*crOutput35*crOutput41 + crOutput18*crOutput28*crOutput6 + crOutput18*crOutput35 + crOutput19*crOutput21 - crOutput20*crOutput28*crOutput40 - crOutput20*crOutput36*crOutput41 + crOutput21*crOutput36 - crOutput31*crOutput39 - crOutput32*crOutput40 + crOutput39*crOutput5);
rOutput[0]+=-N[0]*crOutput42;
rOutput[1]+=-N[1]*crOutput42;
rOutput[2]+=-N[2]*crOutput42;

}

template<>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<3,4,true>>::AddGaussPointStabilizationSensitivity(
    const FluidTopologyOptimizationElementData<3,4,true>& rData, VectorType& rOutput) const
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    const double h = rData.ElementSize;
    const double speed = RelativeSpeed(rData);
    const double gauss_weight = rData.Weight;
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;
    const auto& N = rData.N;
    const auto& DN = rData.DN_DX;
    const auto& alpha = rData.Resistance;
    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const double time_coeff = rData.TopOptTimeCoefficient;
    const auto& acceleration = rData.PrimalAcceleration;
    const auto& v_conv_ns = rData.Velocity;
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& f = rData.BodyForce;
    const auto& p = rData.Pressure;
    const auto& v_adj = rData.Velocity_adj;
    const auto& p_adj = rData.Pressure_adj;
    const double crOutput0 = DN(0,0)*p_adj[0] + DN(1,0)*p_adj[1] + DN(2,0)*p_adj[2] + DN(3,0)*p_adj[3];
const double crOutput1 = N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0) + N[3]*v_conv_ns(3,0);
const double crOutput2 = pow(h, 2);
const double crOutput3 = rho*time_coeff;
const double crOutput4 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2] + N[3]*alpha[3];
const double crOutput5 = crOutput4*stab_c3;
const double crOutput6 = crOutput3*dyn_tau/dt + crOutput5 + rho*speed*stab_c2/h + mu*stab_c1/crOutput2;
const double crOutput7 = 1.0/crOutput6;
const double crOutput8 = crOutput1*crOutput7;
const double crOutput9 = DN(0,1)*p_adj[0] + DN(1,1)*p_adj[1] + DN(2,1)*p_adj[2] + DN(3,1)*p_adj[3];
const double crOutput10 = N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1) + N[3]*v_conv_ns(3,1);
const double crOutput11 = crOutput10*crOutput7;
const double crOutput12 = DN(0,2)*p_adj[0] + DN(1,2)*p_adj[1] + DN(2,2)*p_adj[2] + DN(3,2)*p_adj[3];
const double crOutput13 = N[0]*v_conv_ns(0,2) + N[1]*v_conv_ns(1,2) + N[2]*v_conv_ns(2,2) + N[3]*v_conv_ns(3,2);
const double crOutput14 = crOutput13*crOutput7;
const double crOutput15 = crOutput1*crOutput4;
const double crOutput16 = N[0]*v_adj(0,0) + N[1]*v_adj(1,0) + N[2]*v_adj(2,0) + N[3]*v_adj(3,0);
const double crOutput17 = crOutput16*crOutput7;
const double crOutput18 = crOutput10*crOutput4;
const double crOutput19 = N[0]*v_adj(0,1) + N[1]*v_adj(1,1) + N[2]*v_adj(2,1) + N[3]*v_adj(3,1);
const double crOutput20 = crOutput19*crOutput7;
const double crOutput21 = crOutput13*crOutput4;
const double crOutput22 = N[0]*v_adj(0,2) + N[1]*v_adj(1,2) + N[2]*v_adj(2,2) + N[3]*v_adj(3,2);
const double crOutput23 = crOutput22*crOutput7;
const double crOutput24 = DN(0,0)*v_adj(0,0) + DN(1,0)*v_adj(1,0) + DN(2,0)*v_adj(2,0) + DN(3,0)*v_adj(3,0);
const double crOutput25 = DN(0,1)*v_adj(0,1) + DN(1,1)*v_adj(1,1) + DN(2,1)*v_adj(2,1) + DN(3,1)*v_adj(3,1);
const double crOutput26 = DN(0,2)*v_adj(0,2) + DN(1,2)*v_adj(1,2) + DN(2,2)*v_adj(2,2) + DN(3,2)*v_adj(3,2);
const double crOutput27 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0) + DN(3,0)*v_conv_ns(3,0);
const double crOutput28 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1) + DN(3,1)*v_conv_ns(3,1);
const double crOutput29 = DN(0,2)*v_conv_ns(0,2) + DN(1,2)*v_conv_ns(1,2) + DN(2,2)*v_conv_ns(2,2) + DN(3,2)*v_conv_ns(3,2);
const double crOutput30 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crOutput31 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crOutput32 = mesh_velocity(0,2) - v_conv_ns(0,2);
const double crOutput33 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crOutput34 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crOutput35 = mesh_velocity(1,2) - v_conv_ns(1,2);
const double crOutput36 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crOutput37 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crOutput38 = mesh_velocity(2,2) - v_conv_ns(2,2);
const double crOutput39 = mesh_velocity(3,0) - v_conv_ns(3,0);
const double crOutput40 = mesh_velocity(3,1) - v_conv_ns(3,1);
const double crOutput41 = mesh_velocity(3,2) - v_conv_ns(3,2);
const double crOutput42 = rho*(DN(0,0)*crOutput30 + DN(0,1)*crOutput31 + DN(0,2)*crOutput32 + DN(1,0)*crOutput33 + DN(1,1)*crOutput34 + DN(1,2)*crOutput35 + DN(2,0)*crOutput36 + DN(2,1)*crOutput37 + DN(2,2)*crOutput38 + DN(3,0)*crOutput39 + DN(3,1)*crOutput40 + DN(3,2)*crOutput41);
const double crOutput43 = N[0]*crOutput30 + N[1]*crOutput33 + N[2]*crOutput36 + N[3]*crOutput39;
const double crOutput44 = N[0]*crOutput31 + N[1]*crOutput34 + N[2]*crOutput37 + N[3]*crOutput40;
const double crOutput45 = N[0]*crOutput32 + N[1]*crOutput35 + N[2]*crOutput38 + N[3]*crOutput41;
const double crOutput46 = rho*(crOutput24*crOutput43 + crOutput44*(DN(0,1)*v_adj(0,0) + DN(1,1)*v_adj(1,0) + DN(2,1)*v_adj(2,0) + DN(3,1)*v_adj(3,0)) + crOutput45*(DN(0,2)*v_adj(0,0) + DN(1,2)*v_adj(1,0) + DN(2,2)*v_adj(2,0) + DN(3,2)*v_adj(3,0)));
const double crOutput47 = rho*(crOutput25*crOutput44 + crOutput43*(DN(0,0)*v_adj(0,1) + DN(1,0)*v_adj(1,1) + DN(2,0)*v_adj(2,1) + DN(3,0)*v_adj(3,1)) + crOutput45*(DN(0,2)*v_adj(0,1) + DN(1,2)*v_adj(1,1) + DN(2,2)*v_adj(2,1) + DN(3,2)*v_adj(3,1)));
const double crOutput48 = rho*(crOutput26*crOutput45 + crOutput43*(DN(0,0)*v_adj(0,2) + DN(1,0)*v_adj(1,2) + DN(2,0)*v_adj(2,2) + DN(3,0)*v_adj(3,2)) + crOutput44*(DN(0,1)*v_adj(0,2) + DN(1,1)*v_adj(1,2) + DN(2,1)*v_adj(2,2) + DN(3,1)*v_adj(3,2)));
const double crOutput49 = rho*(-N[0]*crOutput30 - N[1]*crOutput33 - N[2]*crOutput36 - N[3]*crOutput39);
const double crOutput50 = rho*(-N[0]*crOutput31 - N[1]*crOutput34 - N[2]*crOutput37 - N[3]*crOutput40);
const double crOutput51 = rho*(-N[0]*crOutput32 - N[1]*crOutput35 - N[2]*crOutput38 - N[3]*crOutput41);
const double crOutput52 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + DN(3,0)*p[3] + crOutput15 + crOutput27*crOutput49 + crOutput3*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0) + N[3]*acceleration(3,0)) + crOutput50*(DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0) + DN(3,1)*v_conv_ns(3,0)) + crOutput51*(DN(0,2)*v_conv_ns(0,0) + DN(1,2)*v_conv_ns(1,0) + DN(2,2)*v_conv_ns(2,0) + DN(3,2)*v_conv_ns(3,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0) + N[3]*f(3,0));
const double crOutput53 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + DN(3,1)*p[3] + crOutput18 + crOutput28*crOutput50 + crOutput3*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1) + N[3]*acceleration(3,1)) + crOutput49*(DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1) + DN(3,0)*v_conv_ns(3,1)) + crOutput51*(DN(0,2)*v_conv_ns(0,1) + DN(1,2)*v_conv_ns(1,1) + DN(2,2)*v_conv_ns(2,1) + DN(3,2)*v_conv_ns(3,1)) - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1) + N[3]*f(3,1));
const double crOutput54 = DN(0,2)*p[0] + DN(1,2)*p[1] + DN(2,2)*p[2] + DN(3,2)*p[3] + crOutput21 + crOutput29*crOutput51 + crOutput3*(N[0]*acceleration(0,2) + N[1]*acceleration(1,2) + N[2]*acceleration(2,2) + N[3]*acceleration(3,2)) + crOutput49*(DN(0,0)*v_conv_ns(0,2) + DN(1,0)*v_conv_ns(1,2) + DN(2,0)*v_conv_ns(2,2) + DN(3,0)*v_conv_ns(3,2)) + crOutput50*(DN(0,1)*v_conv_ns(0,2) + DN(1,1)*v_conv_ns(1,2) + DN(2,1)*v_conv_ns(2,2) + DN(3,1)*v_conv_ns(3,2)) - rho*(N[0]*f(0,2) + N[1]*f(1,2) + N[2]*f(2,2) + N[3]*f(3,2));
const double crOutput55 = 1.0/pow(crOutput6, 2);
const double crOutput56 = crOutput55*stab_c3;
const double crOutput57 = crOutput52*crOutput56;
const double crOutput58 = crOutput53*crOutput56;
const double crOutput59 = crOutput54*crOutput56;
const double crOutput60 = crOutput5*crOutput55;
const double crOutput61 = gauss_weight*(crOutput0*crOutput57 - crOutput0*crOutput8 + crOutput1*crOutput17*crOutput42 + crOutput10*crOutput20*crOutput42 + crOutput11*crOutput47 - crOutput11*crOutput9 - crOutput12*crOutput14 + crOutput12*crOutput59 + crOutput13*crOutput23*crOutput42 + crOutput14*crOutput48 + crOutput15*crOutput17 - crOutput16*crOutput42*crOutput57 - crOutput16*crOutput52*crOutput60 + crOutput17*crOutput52 + crOutput18*crOutput20 - crOutput19*crOutput42*crOutput58 - crOutput19*crOutput53*crOutput60 - crOutput2*stab_c3*(crOutput24 + crOutput25 + crOutput26)*(crOutput27 + crOutput28 + crOutput29)/stab_c1 + crOutput20*crOutput53 + crOutput21*crOutput23 - crOutput22*crOutput42*crOutput59 - crOutput22*crOutput54*crOutput60 + crOutput23*crOutput54 - crOutput46*crOutput57 + crOutput46*crOutput8 - crOutput47*crOutput58 - crOutput48*crOutput59 + crOutput58*crOutput9);
rOutput[0]+=-N[0]*crOutput61;
rOutput[1]+=-N[1]*crOutput61;
rOutput[2]+=-N[2]*crOutput61;
rOutput[3]+=-N[3]*crOutput61;

}

template <>
void FluidTopologyOptimizationElement< FluidTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointLHSContributionAdjoint(
    FluidTopologyOptimizationElementData<2,3,true>& rData,
    MatrixType& rLHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,3>& c = rData.SoundVelocity;

    const array_1d<double,3> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    

    const double bdf0 = rData.bdf0;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const auto& acceleration = rData.PrimalAcceleration;
    
    // Get constitutive matrix
    const BoundedMatrix<double,3,3>& C = rData.C;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;


    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,3> v_conv_ns = rData.Convection_velocity_adj; // CONVECTIVE VELOCITY FOR THE ADJOINT IS THE PRIMAL NS SOLUTION
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& p = rData.Pressure;
    const auto& f = rData.BodyForce;
    const double speed = RelativeSpeed(rData);
    const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT NAVIER-STOKES ELEMENTAL LHS MATRIX
    const double crLHS0 = C(0,0)*DN(0,0) + C(0,2)*DN(0,1);
const double crLHS1 = C(0,2)*DN(0,0);
const double crLHS2 = C(2,2)*DN(0,1) + crLHS1;
const double crLHS3 = pow(DN(0,0), 2);
const double crLHS4 = rho*stab_c2;
const double crLHS5 = crLHS4*speed;
const double crLHS6 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2];
const double crLHS7 = crLHS6*stab_c3;
const double crLHS8 = h/stab_c1;
const double crLHS9 = crLHS8*(crLHS5 + crLHS7*h) + mu;
const double crLHS10 = pow(N[0], 2);
const double crLHS11 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0);
const double crLHS12 = N[0]*crLHS6;
const double crLHS13 = crLHS11*rho;
const double crLHS14 = N[0]*crLHS13;
const double crLHS15 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crLHS16 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crLHS17 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crLHS18 = N[0]*crLHS15 + N[1]*crLHS16 + N[2]*crLHS17;
const double crLHS19 = DN(0,0)*crLHS18;
const double crLHS20 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crLHS21 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crLHS22 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crLHS23 = N[0]*crLHS20 + N[1]*crLHS21 + N[2]*crLHS22;
const double crLHS24 = DN(0,1)*crLHS23;
const double crLHS25 = rho*time_coeff;
const double crLHS26 = bdf0*crLHS25;
const double crLHS27 = N[0]*crLHS26;
const double crLHS28 = crLHS12 - crLHS19*rho - crLHS24*rho + crLHS27;
const double crLHS29 = 1.0/h;
const double crLHS30 = crLHS25*dyn_tau/dt + crLHS29*crLHS5 + crLHS7 + mu*stab_c1/pow(h, 2);
const double crLHS31 = 1.0/crLHS30;
const double crLHS32 = 1.0*crLHS31;
const double crLHS33 = crLHS32*(crLHS14 + crLHS28);
const double crLHS34 = crLHS19 + crLHS24;
const double crLHS35 = crLHS34*rho;
const double crLHS36 = N[0]*rho;
const double crLHS37 = DN(0,0)*crLHS15 + DN(0,1)*crLHS20 + DN(1,0)*crLHS16 + DN(1,1)*crLHS21 + DN(2,0)*crLHS17 + DN(2,1)*crLHS22;
const double crLHS38 = crLHS33*crLHS37;
const double crLHS39 = DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0);
const double crLHS40 = crLHS23*rho;
const double crLHS41 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] - crLHS13*crLHS18 + crLHS25*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0)) - crLHS39*crLHS40 + crLHS6*(N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0));
const double crLHS42 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1);
const double crLHS43 = crLHS8*(crLHS11 + crLHS42);
const double crLHS44 = N[0]*inverse_speed;
const double crLHS45 = crLHS4*crLHS44;
const double crLHS46 = crLHS19*crLHS45;
const double crLHS47 = crLHS18*crLHS44;
const double crLHS48 = 1.0*crLHS29/pow(crLHS30, 2);
const double crLHS49 = crLHS41*crLHS48;
const double crLHS50 = pow(rho, 2);
const double crLHS51 = crLHS50*stab_c2;
const double crLHS52 = crLHS49*crLHS51;
const double crLHS53 = crLHS34*crLHS52;
const double crLHS54 = crLHS10*crLHS6;
const double crLHS55 = crLHS18*inverse_speed;
const double crLHS56 = crLHS4*crLHS55;
const double crLHS57 = crLHS54*crLHS56;
const double crLHS58 = crLHS10*crLHS37;
const double crLHS59 = crLHS52*crLHS55;
const double crLHS60 = N[0]*crLHS35 - bdf0*crLHS10*rho*time_coeff - crLHS10*crLHS6;
const double crLHS61 = C(0,1)*DN(0,1) + crLHS1;
const double crLHS62 = C(1,2)*DN(0,1);
const double crLHS63 = C(2,2)*DN(0,0) + crLHS62;
const double crLHS64 = DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1);
const double crLHS65 = -DN(0,0)*DN(0,1)*crLHS9;
const double crLHS66 = DN(0,1)*N[0];
const double crLHS67 = crLHS4*crLHS43;
const double crLHS68 = crLHS55*crLHS67;
const double crLHS69 = crLHS64*rho;
const double crLHS70 = crLHS32*crLHS69;
const double crLHS71 = crLHS50*crLHS64;
const double crLHS72 = crLHS32*crLHS37;
const double crLHS73 = crLHS10*crLHS72;
const double crLHS74 = N[0]*crLHS32;
const double crLHS75 = crLHS71*crLHS74;
const double crLHS76 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] - crLHS18*crLHS69 + crLHS25*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1)) - crLHS40*crLHS42 + crLHS6*(N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1)) - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1));
const double crLHS77 = crLHS48*crLHS76;
const double crLHS78 = crLHS51*crLHS77;
const double crLHS79 = crLHS58*crLHS78;
const double crLHS80 = crLHS47*crLHS78;
const double crLHS81 = DN(0,0)*N[0];
const double crLHS82 = crLHS56*crLHS77;
const double crLHS83 = C(0,0)*DN(1,0) + C(0,2)*DN(1,1);
const double crLHS84 = C(0,2)*DN(1,0);
const double crLHS85 = C(2,2)*DN(1,1) + crLHS84;
const double crLHS86 = N[1]*crLHS6;
const double crLHS87 = DN(1,0)*crLHS18;
const double crLHS88 = DN(1,1)*crLHS23;
const double crLHS89 = crLHS87 + crLHS88;
const double crLHS90 = crLHS89*rho;
const double crLHS91 = crLHS38*rho;
const double crLHS92 = crLHS43*crLHS45;
const double crLHS93 = crLHS47*crLHS52;
const double crLHS94 = N[1]*crLHS12;
const double crLHS95 = N[1]*crLHS27 + crLHS94;
const double crLHS96 = -N[1]*crLHS35 + crLHS95;
const double crLHS97 = DN(0,0)*DN(1,0);
const double crLHS98 = DN(0,0)*N[1];
const double crLHS99 = crLHS32*crLHS41*rho;
const double crLHS100 = DN(1,0)*N[0];
const double crLHS101 = crLHS49*crLHS56;
const double crLHS102 = N[1]*crLHS37;
const double crLHS103 = N[1]*crLHS14 + crLHS100*crLHS99 - crLHS101*crLHS94 - crLHS102*crLHS93 + crLHS9*crLHS97 + crLHS98*crLHS99;
const double crLHS104 = C(0,1)*DN(1,1) + crLHS84;
const double crLHS105 = C(1,2)*DN(1,1);
const double crLHS106 = C(2,2)*DN(1,0) + crLHS105;
const double crLHS107 = -DN(0,0)*DN(1,1)*crLHS9;
const double crLHS108 = DN(1,1)*N[0];
const double crLHS109 = N[0]*crLHS72;
const double crLHS110 = crLHS109*crLHS71;
const double crLHS111 = -1.0*DN(0,0)*N[1]*crLHS31*crLHS76*rho - 1.0*DN(1,0)*N[0]*crLHS31*crLHS76*rho - N[0]*N[1]*crLHS64*rho + N[1]*crLHS110 + crLHS102*crLHS80 + crLHS70*crLHS94 + crLHS82*crLHS94;
const double crLHS112 = crLHS45*crLHS49;
const double crLHS113 = C(0,0)*DN(2,0) + C(0,2)*DN(2,1);
const double crLHS114 = C(0,2)*DN(2,0);
const double crLHS115 = C(2,2)*DN(2,1) + crLHS114;
const double crLHS116 = N[2]*crLHS6;
const double crLHS117 = DN(2,0)*crLHS18;
const double crLHS118 = DN(2,1)*crLHS23;
const double crLHS119 = crLHS117 + crLHS118;
const double crLHS120 = crLHS119*rho;
const double crLHS121 = N[2]*crLHS12;
const double crLHS122 = N[2]*crLHS27 + crLHS121;
const double crLHS123 = -N[2]*crLHS35 + crLHS122;
const double crLHS124 = DN(0,0)*DN(2,0);
const double crLHS125 = DN(0,0)*N[2];
const double crLHS126 = DN(2,0)*N[0];
const double crLHS127 = N[2]*crLHS37;
const double crLHS128 = N[2]*crLHS14 - crLHS101*crLHS121 + crLHS124*crLHS9 + crLHS125*crLHS99 + crLHS126*crLHS99 - crLHS127*crLHS93;
const double crLHS129 = C(0,1)*DN(2,1) + crLHS114;
const double crLHS130 = C(1,2)*DN(2,1);
const double crLHS131 = C(2,2)*DN(2,0) + crLHS130;
const double crLHS132 = -DN(0,0)*DN(2,1)*crLHS9;
const double crLHS133 = DN(2,1)*N[0];
const double crLHS134 = -1.0*DN(0,0)*N[2]*crLHS31*crLHS76*rho - 1.0*DN(2,0)*N[0]*crLHS31*crLHS76*rho - N[0]*N[2]*crLHS64*rho + N[2]*crLHS110 + crLHS121*crLHS70 + crLHS121*crLHS82 + crLHS127*crLHS80;
const double crLHS135 = C(0,1)*DN(0,0) + crLHS62;
const double crLHS136 = crLHS67*inverse_speed;
const double crLHS137 = crLHS136*crLHS23;
const double crLHS138 = crLHS32*crLHS39*rho;
const double crLHS139 = crLHS39*crLHS50;
const double crLHS140 = crLHS139*crLHS74;
const double crLHS141 = crLHS4*crLHS49;
const double crLHS142 = crLHS23*inverse_speed;
const double crLHS143 = crLHS142*crLHS54;
const double crLHS144 = crLHS142*crLHS52;
const double crLHS145 = crLHS23*crLHS44;
const double crLHS146 = C(1,1)*DN(0,1) + C(1,2)*DN(0,0);
const double crLHS147 = pow(DN(0,1), 2);
const double crLHS148 = crLHS36*crLHS42;
const double crLHS149 = crLHS32*(crLHS148 + crLHS28);
const double crLHS150 = crLHS149*crLHS37;
const double crLHS151 = crLHS145*crLHS78;
const double crLHS152 = crLHS4*crLHS77;
const double crLHS153 = crLHS141*crLHS142;
const double crLHS154 = crLHS45*crLHS77;
const double crLHS155 = C(0,1)*DN(1,0) + crLHS105;
const double crLHS156 = -DN(0,1)*DN(1,0)*crLHS9;
const double crLHS157 = crLHS145*crLHS52;
const double crLHS158 = crLHS109*crLHS139;
const double crLHS159 = -1.0*DN(0,1)*N[1]*crLHS31*crLHS41*rho - 1.0*DN(1,1)*N[0]*crLHS31*crLHS41*rho - N[0]*N[1]*crLHS39*rho + N[1]*crLHS158 + crLHS102*crLHS157 + crLHS138*crLHS94 + crLHS153*crLHS94;
const double crLHS160 = C(1,1)*DN(1,1) + C(1,2)*DN(1,0);
const double crLHS161 = crLHS150*rho;
const double crLHS162 = DN(0,1)*DN(1,1);
const double crLHS163 = DN(0,1)*N[1];
const double crLHS164 = crLHS32*crLHS76*rho;
const double crLHS165 = crLHS142*crLHS152;
const double crLHS166 = N[1]*crLHS148 - crLHS102*crLHS151 + crLHS108*crLHS164 + crLHS162*crLHS9 + crLHS163*crLHS164 - crLHS165*crLHS94;
const double crLHS167 = C(0,1)*DN(2,0) + crLHS130;
const double crLHS168 = -DN(0,1)*DN(2,0)*crLHS9;
const double crLHS169 = -1.0*DN(0,1)*N[2]*crLHS31*crLHS41*rho - 1.0*DN(2,1)*N[0]*crLHS31*crLHS41*rho - N[0]*N[2]*crLHS39*rho + N[2]*crLHS158 + crLHS121*crLHS138 + crLHS121*crLHS153 + crLHS127*crLHS157;
const double crLHS170 = C(1,1)*DN(2,1) + C(1,2)*DN(2,0);
const double crLHS171 = DN(0,1)*DN(2,1);
const double crLHS172 = DN(0,1)*N[2];
const double crLHS173 = N[2]*crLHS148 - crLHS121*crLHS165 - crLHS127*crLHS151 + crLHS133*crLHS164 + crLHS164*crLHS172 + crLHS171*crLHS9;
const double crLHS174 = crLHS12*crLHS32;
const double crLHS175 = crLHS32*crLHS35;
const double crLHS176 = gauss_weight*(N[0] + crLHS174 + crLHS175 + crLHS36*crLHS72);
const double crLHS177 = crLHS32*gauss_weight;
const double crLHS178 = crLHS32*crLHS6;
const double crLHS179 = crLHS72*rho;
const double crLHS180 = crLHS32*crLHS90;
const double crLHS181 = -crLHS177*(crLHS162 + crLHS97);
const double crLHS182 = crLHS120*crLHS32;
const double crLHS183 = -crLHS177*(crLHS124 + crLHS171);
const double crLHS184 = N[1]*crLHS13;
const double crLHS185 = N[1]*crLHS26;
const double crLHS186 = crLHS185 + crLHS86 - crLHS87*rho - crLHS88*rho;
const double crLHS187 = crLHS184 + crLHS186;
const double crLHS188 = crLHS187*crLHS32;
const double crLHS189 = crLHS188*crLHS37;
const double crLHS190 = N[1]*crLHS136;
const double crLHS191 = N[1]*crLHS55;
const double crLHS192 = -crLHS36*crLHS89 + crLHS95;
const double crLHS193 = N[1]*crLHS32;
const double crLHS194 = crLHS193*crLHS71;
const double crLHS195 = crLHS191*crLHS78;
const double crLHS196 = N[1]*inverse_speed;
const double crLHS197 = crLHS141*crLHS196;
const double crLHS198 = pow(DN(1,0), 2);
const double crLHS199 = pow(N[1], 2);
const double crLHS200 = crLHS189*rho;
const double crLHS201 = N[1]*crLHS59;
const double crLHS202 = crLHS199*crLHS6;
const double crLHS203 = crLHS199*crLHS37;
const double crLHS204 = N[1]*crLHS90 - bdf0*crLHS199*rho*time_coeff - crLHS199*crLHS6;
const double crLHS205 = -DN(1,0)*DN(1,1)*crLHS9;
const double crLHS206 = DN(1,1)*N[1];
const double crLHS207 = crLHS199*crLHS72;
const double crLHS208 = crLHS203*crLHS78;
const double crLHS209 = DN(1,0)*N[1];
const double crLHS210 = N[2]*crLHS86;
const double crLHS211 = N[2]*crLHS185 + crLHS210;
const double crLHS212 = -N[2]*crLHS90 + crLHS211;
const double crLHS213 = DN(1,0)*DN(2,0);
const double crLHS214 = DN(1,0)*N[2];
const double crLHS215 = DN(2,0)*N[1];
const double crLHS216 = N[1]*N[2];
const double crLHS217 = crLHS216*crLHS37;
const double crLHS218 = N[2]*crLHS184 - crLHS101*crLHS210 + crLHS213*crLHS9 + crLHS214*crLHS99 + crLHS215*crLHS99 - crLHS217*crLHS59;
const double crLHS219 = -DN(1,0)*DN(2,1)*crLHS9;
const double crLHS220 = DN(2,1)*N[1];
const double crLHS221 = crLHS216*crLHS72;
const double crLHS222 = crLHS217*crLHS78;
const double crLHS223 = -1.0*DN(1,0)*N[2]*crLHS31*crLHS76*rho - 1.0*DN(2,0)*N[1]*crLHS31*crLHS76*rho - N[1]*N[2]*crLHS64*rho + crLHS210*crLHS70 + crLHS210*crLHS82 + crLHS221*crLHS71 + crLHS222*crLHS55;
const double crLHS224 = crLHS139*crLHS193;
const double crLHS225 = N[1]*crLHS142;
const double crLHS226 = crLHS42*rho;
const double crLHS227 = N[1]*crLHS226;
const double crLHS228 = crLHS186 + crLHS227;
const double crLHS229 = crLHS228*crLHS32;
const double crLHS230 = crLHS229*crLHS37;
const double crLHS231 = crLHS225*crLHS78;
const double crLHS232 = crLHS152*crLHS196;
const double crLHS233 = N[1]*crLHS144;
const double crLHS234 = pow(DN(1,1), 2);
const double crLHS235 = crLHS230*rho;
const double crLHS236 = -DN(1,1)*DN(2,0)*crLHS9;
const double crLHS237 = -1.0*DN(1,1)*N[2]*crLHS31*crLHS41*rho - 1.0*DN(2,1)*N[1]*crLHS31*crLHS41*rho - N[1]*N[2]*crLHS39*rho + crLHS138*crLHS210 + crLHS139*crLHS221 + crLHS144*crLHS217 + crLHS153*crLHS210;
const double crLHS238 = DN(1,1)*DN(2,1);
const double crLHS239 = DN(1,1)*N[2];
const double crLHS240 = N[2]*crLHS227 - crLHS142*crLHS222 + crLHS164*crLHS220 + crLHS164*crLHS239 - crLHS165*crLHS210 + crLHS238*crLHS9;
const double crLHS241 = crLHS32*crLHS86;
const double crLHS242 = gauss_weight*(N[1]*crLHS179 + N[1] + crLHS180 + crLHS241);
const double crLHS243 = -crLHS177*(crLHS213 + crLHS238);
const double crLHS244 = N[2]*crLHS26 + crLHS116 - crLHS117*rho - crLHS118*rho;
const double crLHS245 = N[2]*crLHS13 + crLHS244;
const double crLHS246 = crLHS245*crLHS32;
const double crLHS247 = crLHS246*crLHS37;
const double crLHS248 = N[2]*crLHS136;
const double crLHS249 = N[2]*crLHS55;
const double crLHS250 = -crLHS119*crLHS36 + crLHS122;
const double crLHS251 = N[2]*crLHS32;
const double crLHS252 = crLHS251*crLHS71;
const double crLHS253 = crLHS249*crLHS78;
const double crLHS254 = N[2]*inverse_speed;
const double crLHS255 = crLHS141*crLHS254;
const double crLHS256 = crLHS247*rho;
const double crLHS257 = N[2]*crLHS59;
const double crLHS258 = -N[1]*crLHS120 + crLHS211;
const double crLHS259 = pow(DN(2,0), 2);
const double crLHS260 = pow(N[2], 2);
const double crLHS261 = crLHS260*crLHS6;
const double crLHS262 = crLHS260*crLHS37;
const double crLHS263 = N[2]*crLHS120 - bdf0*crLHS260*rho*time_coeff - crLHS260*crLHS6;
const double crLHS264 = -DN(2,0)*DN(2,1)*crLHS9;
const double crLHS265 = DN(2,1)*N[2];
const double crLHS266 = crLHS260*crLHS72;
const double crLHS267 = crLHS262*crLHS78;
const double crLHS268 = DN(2,0)*N[2];
const double crLHS269 = crLHS139*crLHS251;
const double crLHS270 = N[2]*crLHS142;
const double crLHS271 = N[2]*crLHS226 + crLHS244;
const double crLHS272 = crLHS271*crLHS32;
const double crLHS273 = crLHS272*crLHS37;
const double crLHS274 = crLHS270*crLHS78;
const double crLHS275 = crLHS152*crLHS254;
const double crLHS276 = N[2]*crLHS144;
const double crLHS277 = crLHS273*rho;
const double crLHS278 = pow(DN(2,1), 2);
const double crLHS279 = gauss_weight*(N[2]*crLHS179 + N[2] + crLHS116*crLHS32 + crLHS182);
rLHS(0,0)+=gauss_weight*(2.0*DN(0,0)*N[0]*crLHS31*crLHS41*rho + DN(0,0)*crLHS0 + DN(0,1)*crLHS2 + crLHS10*crLHS11*rho - crLHS12*crLHS33 + crLHS3*crLHS9 - crLHS33*crLHS35 - crLHS36*crLHS38 - crLHS43*crLHS46 - crLHS47*crLHS53 - crLHS49*crLHS57 - crLHS58*crLHS59 - crLHS60);
rLHS(0,1)+=gauss_weight*(2.0*DN(0,0)*N[0]*crLHS31*crLHS76*rho + DN(0,0)*crLHS61 + DN(0,1)*crLHS63 + crLHS10*crLHS64*rho - crLHS34*crLHS75 - crLHS34*crLHS80 - crLHS54*crLHS70 - crLHS55*crLHS79 - crLHS57*crLHS77 - crLHS65 - crLHS66*crLHS68 - crLHS71*crLHS73);
rLHS(0,2)+=gauss_weight*(DN(0,0)*crLHS33 + crLHS46*crLHS49 + crLHS66*crLHS70 + crLHS66*crLHS82 + crLHS81);
rLHS(0,3)+=gauss_weight*(DN(0,0)*crLHS83 + DN(0,1)*crLHS85 - N[1]*crLHS91 + crLHS103 - crLHS33*crLHS86 - crLHS33*crLHS90 - crLHS87*crLHS92 - crLHS89*crLHS93 + crLHS96);
rLHS(0,4)+=gauss_weight*(DN(0,0)*crLHS104 + DN(0,1)*crLHS106 - crLHS107 - crLHS108*crLHS68 - crLHS111 - crLHS75*crLHS89 - crLHS80*crLHS89);
rLHS(0,5)+=gauss_weight*(DN(1,0)*crLHS33 + crLHS108*crLHS70 + crLHS108*crLHS82 + crLHS112*crLHS87 + crLHS98);
rLHS(0,6)+=gauss_weight*(DN(0,0)*crLHS113 + DN(0,1)*crLHS115 - N[2]*crLHS91 - crLHS116*crLHS33 - crLHS117*crLHS92 - crLHS119*crLHS93 - crLHS120*crLHS33 + crLHS123 + crLHS128);
rLHS(0,7)+=gauss_weight*(DN(0,0)*crLHS129 + DN(0,1)*crLHS131 - crLHS119*crLHS75 - crLHS119*crLHS80 - crLHS132 - crLHS133*crLHS68 - crLHS134);
rLHS(0,8)+=gauss_weight*(DN(2,0)*crLHS33 + crLHS112*crLHS117 + crLHS125 + crLHS133*crLHS70 + crLHS133*crLHS82);
rLHS(1,0)+=gauss_weight*(DN(0,0)*crLHS2 + 2.0*DN(0,1)*N[0]*crLHS31*crLHS41*rho + DN(0,1)*crLHS135 + crLHS10*crLHS39*rho - crLHS137*crLHS81 - crLHS138*crLHS54 - crLHS139*crLHS73 - crLHS140*crLHS34 - crLHS141*crLHS143 - crLHS144*crLHS58 - crLHS145*crLHS53 - crLHS65);
rLHS(1,1)+=gauss_weight*(DN(0,0)*crLHS63 + 2.0*DN(0,1)*N[0]*crLHS31*crLHS76*rho + DN(0,1)*crLHS146 + crLHS10*crLHS42*rho - crLHS12*crLHS149 - crLHS142*crLHS79 - crLHS143*crLHS152 + crLHS147*crLHS9 - crLHS149*crLHS35 - crLHS150*crLHS36 - crLHS151*crLHS34 - crLHS24*crLHS92 - crLHS60);
rLHS(1,2)+=gauss_weight*(DN(0,1)*crLHS149 + crLHS138*crLHS81 + crLHS153*crLHS81 + crLHS154*crLHS24 + crLHS66);
rLHS(1,3)+=gauss_weight*(DN(0,0)*crLHS85 + DN(0,1)*crLHS155 - crLHS100*crLHS137 - crLHS140*crLHS89 - crLHS156 - crLHS157*crLHS89 - crLHS159);
rLHS(1,4)+=gauss_weight*(DN(0,0)*crLHS106 + DN(0,1)*crLHS160 - N[1]*crLHS161 - crLHS149*crLHS86 - crLHS149*crLHS90 - crLHS151*crLHS89 + crLHS166 - crLHS88*crLHS92 + crLHS96);
rLHS(1,5)+=gauss_weight*(DN(1,1)*crLHS149 + crLHS100*crLHS138 + crLHS100*crLHS153 + crLHS154*crLHS88 + crLHS163);
rLHS(1,6)+=gauss_weight*(DN(0,0)*crLHS115 + DN(0,1)*crLHS167 - crLHS119*crLHS140 - crLHS119*crLHS157 - crLHS126*crLHS137 - crLHS168 - crLHS169);
rLHS(1,7)+=gauss_weight*(DN(0,0)*crLHS131 + DN(0,1)*crLHS170 - N[2]*crLHS161 - crLHS116*crLHS149 - crLHS118*crLHS92 - crLHS119*crLHS151 - crLHS120*crLHS149 + crLHS123 + crLHS173);
rLHS(1,8)+=gauss_weight*(DN(2,1)*crLHS149 + crLHS118*crLHS154 + crLHS126*crLHS138 + crLHS126*crLHS153 + crLHS172);
rLHS(2,0)+=DN(0,0)*crLHS176;
rLHS(2,1)+=DN(0,1)*crLHS176;
rLHS(2,2)+=-crLHS177*(crLHS147 + crLHS3);
rLHS(2,3)+=gauss_weight*(DN(0,0)*crLHS180 + crLHS100 + crLHS178*crLHS98 + crLHS179*crLHS98);
rLHS(2,4)+=gauss_weight*(DN(0,1)*crLHS180 + crLHS108 + crLHS163*crLHS178 + crLHS163*crLHS179);
rLHS(2,5)+=crLHS181;
rLHS(2,6)+=gauss_weight*(DN(0,0)*crLHS182 + crLHS125*crLHS178 + crLHS125*crLHS179 + crLHS126);
rLHS(2,7)+=gauss_weight*(DN(0,1)*crLHS182 + crLHS133 + crLHS172*crLHS178 + crLHS172*crLHS179);
rLHS(2,8)+=crLHS183;
rLHS(3,0)+=gauss_weight*(DN(1,0)*crLHS0 + DN(1,1)*crLHS2 + crLHS103 - crLHS174*crLHS187 - crLHS175*crLHS187 - crLHS189*crLHS36 - crLHS19*crLHS190 - crLHS191*crLHS53 + crLHS192);
rLHS(3,1)+=gauss_weight*(DN(1,0)*crLHS61 + DN(1,1)*crLHS63 - crLHS111 - crLHS156 - crLHS163*crLHS68 - crLHS194*crLHS34 - crLHS195*crLHS34);
rLHS(3,2)+=gauss_weight*(DN(0,0)*crLHS188 + crLHS100 + crLHS163*crLHS70 + crLHS163*crLHS82 + crLHS19*crLHS197);
rLHS(3,3)+=gauss_weight*(2.0*DN(1,0)*N[1]*crLHS31*crLHS41*rho + DN(1,0)*crLHS83 + DN(1,1)*crLHS85 - N[1]*crLHS200 - crLHS101*crLHS202 + crLHS11*crLHS199*rho - crLHS188*crLHS86 - crLHS188*crLHS90 - crLHS190*crLHS87 + crLHS198*crLHS9 - crLHS201*crLHS89 - crLHS203*crLHS59 - crLHS204);
rLHS(3,4)+=gauss_weight*(2.0*DN(1,0)*N[1]*crLHS31*crLHS76*rho + DN(1,0)*crLHS104 + DN(1,1)*crLHS106 - crLHS194*crLHS89 - crLHS195*crLHS89 + crLHS199*crLHS64*rho - crLHS202*crLHS70 - crLHS202*crLHS82 - crLHS205 - crLHS206*crLHS68 - crLHS207*crLHS71 - crLHS208*crLHS55);
rLHS(3,5)+=gauss_weight*(DN(1,0)*crLHS188 + crLHS197*crLHS87 + crLHS206*crLHS70 + crLHS206*crLHS82 + crLHS209);
rLHS(3,6)+=gauss_weight*(DN(1,0)*crLHS113 + DN(1,1)*crLHS115 - N[2]*crLHS200 - crLHS116*crLHS188 - crLHS117*crLHS190 - crLHS119*crLHS201 - crLHS120*crLHS188 + crLHS212 + crLHS218);
rLHS(3,7)+=gauss_weight*(DN(1,0)*crLHS129 + DN(1,1)*crLHS131 - crLHS119*crLHS194 - crLHS119*crLHS195 - crLHS219 - crLHS220*crLHS68 - crLHS223);
rLHS(3,8)+=gauss_weight*(DN(2,0)*crLHS188 + crLHS117*crLHS197 + crLHS214 + crLHS220*crLHS70 + crLHS220*crLHS82);
rLHS(4,0)+=gauss_weight*(DN(1,0)*crLHS2 + DN(1,1)*crLHS135 - crLHS107 - crLHS137*crLHS98 - crLHS159 - crLHS224*crLHS34 - crLHS225*crLHS53);
rLHS(4,1)+=gauss_weight*(DN(1,0)*crLHS63 + DN(1,1)*crLHS146 + crLHS166 - crLHS174*crLHS228 - crLHS175*crLHS228 - crLHS190*crLHS24 + crLHS192 - crLHS230*crLHS36 - crLHS231*crLHS34);
rLHS(4,2)+=gauss_weight*(DN(0,1)*crLHS229 + crLHS108 + crLHS138*crLHS98 + crLHS153*crLHS98 + crLHS232*crLHS24);
rLHS(4,3)+=gauss_weight*(DN(1,0)*crLHS85 + 2.0*DN(1,1)*N[1]*crLHS31*crLHS41*rho + DN(1,1)*crLHS155 - crLHS137*crLHS209 - crLHS138*crLHS202 - crLHS139*crLHS207 - crLHS144*crLHS203 - crLHS153*crLHS202 + crLHS199*crLHS39*rho - crLHS205 - crLHS224*crLHS89 - crLHS233*crLHS89);
rLHS(4,4)+=gauss_weight*(DN(1,0)*crLHS106 + 2.0*DN(1,1)*N[1]*crLHS31*crLHS76*rho + DN(1,1)*crLHS160 - N[1]*crLHS235 - crLHS142*crLHS208 - crLHS165*crLHS202 - crLHS190*crLHS88 + crLHS199*crLHS42*rho - crLHS204 - crLHS229*crLHS86 - crLHS229*crLHS90 - crLHS231*crLHS89 + crLHS234*crLHS9);
rLHS(4,5)+=gauss_weight*(DN(1,1)*crLHS229 + crLHS138*crLHS209 + crLHS153*crLHS209 + crLHS206 + crLHS232*crLHS88);
rLHS(4,6)+=gauss_weight*(DN(1,0)*crLHS115 + DN(1,1)*crLHS167 - crLHS119*crLHS224 - crLHS119*crLHS233 - crLHS137*crLHS215 - crLHS236 - crLHS237);
rLHS(4,7)+=gauss_weight*(DN(1,0)*crLHS131 + DN(1,1)*crLHS170 - N[2]*crLHS235 - crLHS116*crLHS229 - crLHS118*crLHS190 - crLHS119*crLHS231 - crLHS120*crLHS229 + crLHS212 + crLHS240);
rLHS(4,8)+=gauss_weight*(DN(2,1)*crLHS229 + crLHS118*crLHS232 + crLHS138*crLHS215 + crLHS153*crLHS215 + crLHS239);
rLHS(5,0)+=gauss_weight*(DN(1,0)*crLHS174 + DN(1,0)*crLHS175 + crLHS100*crLHS179 + crLHS98);
rLHS(5,1)+=gauss_weight*(DN(1,1)*crLHS174 + DN(1,1)*crLHS175 + crLHS108*crLHS179 + crLHS163);
rLHS(5,2)+=crLHS181;
rLHS(5,3)+=DN(1,0)*crLHS242;
rLHS(5,4)+=DN(1,1)*crLHS242;
rLHS(5,5)+=-crLHS177*(crLHS198 + crLHS234);
rLHS(5,6)+=gauss_weight*(DN(1,0)*crLHS182 + crLHS178*crLHS214 + crLHS179*crLHS214 + crLHS215);
rLHS(5,7)+=gauss_weight*(DN(1,1)*crLHS182 + crLHS178*crLHS239 + crLHS179*crLHS239 + crLHS220);
rLHS(5,8)+=crLHS243;
rLHS(6,0)+=gauss_weight*(DN(2,0)*crLHS0 + DN(2,1)*crLHS2 + crLHS128 - crLHS174*crLHS245 - crLHS175*crLHS245 - crLHS19*crLHS248 - crLHS247*crLHS36 - crLHS249*crLHS53 + crLHS250);
rLHS(6,1)+=gauss_weight*(DN(2,0)*crLHS61 + DN(2,1)*crLHS63 - crLHS134 - crLHS168 - crLHS172*crLHS68 - crLHS252*crLHS34 - crLHS253*crLHS34);
rLHS(6,2)+=gauss_weight*(DN(0,0)*crLHS246 + crLHS126 + crLHS172*crLHS70 + crLHS172*crLHS82 + crLHS19*crLHS255);
rLHS(6,3)+=gauss_weight*(DN(2,0)*crLHS83 + DN(2,1)*crLHS85 - N[1]*crLHS256 - crLHS180*crLHS245 + crLHS218 - crLHS241*crLHS245 - crLHS248*crLHS87 - crLHS257*crLHS89 + crLHS258);
rLHS(6,4)+=gauss_weight*(DN(2,0)*crLHS104 + DN(2,1)*crLHS106 - crLHS223 - crLHS236 - crLHS239*crLHS68 - crLHS252*crLHS89 - crLHS253*crLHS89);
rLHS(6,5)+=gauss_weight*(DN(1,0)*crLHS246 + crLHS215 + crLHS239*crLHS70 + crLHS239*crLHS82 + crLHS255*crLHS87);
rLHS(6,6)+=gauss_weight*(2.0*DN(2,0)*N[2]*crLHS31*crLHS41*rho + DN(2,0)*crLHS113 + DN(2,1)*crLHS115 - N[2]*crLHS256 - crLHS101*crLHS261 + crLHS11*crLHS260*rho - crLHS116*crLHS246 - crLHS117*crLHS248 - crLHS119*crLHS257 - crLHS120*crLHS246 + crLHS259*crLHS9 - crLHS262*crLHS59 - crLHS263);
rLHS(6,7)+=gauss_weight*(2.0*DN(2,0)*N[2]*crLHS31*crLHS76*rho + DN(2,0)*crLHS129 + DN(2,1)*crLHS131 - crLHS119*crLHS252 - crLHS119*crLHS253 + crLHS260*crLHS64*rho - crLHS261*crLHS70 - crLHS261*crLHS82 - crLHS264 - crLHS265*crLHS68 - crLHS266*crLHS71 - crLHS267*crLHS55);
rLHS(6,8)+=gauss_weight*(DN(2,0)*crLHS246 + crLHS117*crLHS255 + crLHS265*crLHS70 + crLHS265*crLHS82 + crLHS268);
rLHS(7,0)+=gauss_weight*(DN(2,0)*crLHS2 + DN(2,1)*crLHS135 - crLHS125*crLHS137 - crLHS132 - crLHS169 - crLHS269*crLHS34 - crLHS270*crLHS53);
rLHS(7,1)+=gauss_weight*(DN(2,0)*crLHS63 + DN(2,1)*crLHS146 + crLHS173 - crLHS174*crLHS271 - crLHS175*crLHS271 - crLHS24*crLHS248 + crLHS250 - crLHS273*crLHS36 - crLHS274*crLHS34);
rLHS(7,2)+=gauss_weight*(DN(0,1)*crLHS272 + crLHS125*crLHS138 + crLHS125*crLHS153 + crLHS133 + crLHS24*crLHS275);
rLHS(7,3)+=gauss_weight*(DN(2,0)*crLHS85 + DN(2,1)*crLHS155 - crLHS137*crLHS214 - crLHS219 - crLHS237 - crLHS269*crLHS89 - crLHS276*crLHS89);
rLHS(7,4)+=gauss_weight*(DN(2,0)*crLHS106 + DN(2,1)*crLHS160 - N[1]*crLHS277 - crLHS180*crLHS271 + crLHS240 - crLHS241*crLHS271 - crLHS248*crLHS88 + crLHS258 - crLHS274*crLHS89);
rLHS(7,5)+=gauss_weight*(DN(1,1)*crLHS272 + crLHS138*crLHS214 + crLHS153*crLHS214 + crLHS220 + crLHS275*crLHS88);
rLHS(7,6)+=gauss_weight*(DN(2,0)*crLHS115 + 2.0*DN(2,1)*N[2]*crLHS31*crLHS41*rho + DN(2,1)*crLHS167 - crLHS119*crLHS269 - crLHS119*crLHS276 - crLHS137*crLHS268 - crLHS138*crLHS261 - crLHS139*crLHS266 - crLHS144*crLHS262 - crLHS153*crLHS261 + crLHS260*crLHS39*rho - crLHS264);
rLHS(7,7)+=gauss_weight*(DN(2,0)*crLHS131 + 2.0*DN(2,1)*N[2]*crLHS31*crLHS76*rho + DN(2,1)*crLHS170 - N[2]*crLHS277 - crLHS116*crLHS272 - crLHS118*crLHS248 - crLHS119*crLHS274 - crLHS120*crLHS272 - crLHS142*crLHS267 - crLHS165*crLHS261 + crLHS260*crLHS42*rho - crLHS263 + crLHS278*crLHS9);
rLHS(7,8)+=gauss_weight*(DN(2,1)*crLHS272 + crLHS118*crLHS275 + crLHS138*crLHS268 + crLHS153*crLHS268 + crLHS265);
rLHS(8,0)+=gauss_weight*(DN(2,0)*crLHS174 + DN(2,0)*crLHS175 + crLHS125 + crLHS126*crLHS179);
rLHS(8,1)+=gauss_weight*(DN(2,1)*crLHS174 + DN(2,1)*crLHS175 + crLHS133*crLHS179 + crLHS172);
rLHS(8,2)+=crLHS183;
rLHS(8,3)+=gauss_weight*(DN(2,0)*crLHS180 + DN(2,0)*crLHS241 + crLHS179*crLHS215 + crLHS214);
rLHS(8,4)+=gauss_weight*(DN(2,1)*crLHS180 + DN(2,1)*crLHS241 + crLHS179*crLHS220 + crLHS239);
rLHS(8,5)+=crLHS243;
rLHS(8,6)+=DN(2,0)*crLHS279;
rLHS(8,7)+=DN(2,1)*crLHS279;
rLHS(8,8)+=-crLHS177*(crLHS259 + crLHS278);
    
}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointLHSContributionAdjoint(
    FluidTopologyOptimizationElementData<3,4,true>& rData,
    MatrixType& rLHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,4>& c = rData.SoundVelocity;

    const array_1d<double,4> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    

    const double bdf0 = rData.bdf0;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const auto& acceleration = rData.PrimalAcceleration;
    
    // Get constitutive matrix
    const BoundedMatrix<double,6,6>& C = rData.C;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;


    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,3,4> v_conv_ns = rData.Convection_velocity_adj; // CONVECTIVE VELOCITY FOR THE ADJOINT IS THE PRIMAL NS SOLUTION
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& p = rData.Pressure;
    const auto& f = rData.BodyForce;
    const double speed = RelativeSpeed(rData);
    const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT NAVIER-STOKES ELEMENTAL LHS MATRIX
    const double crLHS0 = C(0,0)*DN(0,0) + C(0,3)*DN(0,1) + C(0,5)*DN(0,2);
const double crLHS1 = C(0,3)*DN(0,0);
const double crLHS2 = C(3,3)*DN(0,1) + C(3,5)*DN(0,2) + crLHS1;
const double crLHS3 = C(0,5)*DN(0,0);
const double crLHS4 = C(3,5)*DN(0,1) + C(5,5)*DN(0,2) + crLHS3;
const double crLHS5 = pow(DN(0,0), 2);
const double crLHS6 = rho*stab_c2;
const double crLHS7 = crLHS6*speed;
const double crLHS8 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2] + N[3]*alpha[3];
const double crLHS9 = crLHS8*stab_c3;
const double crLHS10 = h/stab_c1;
const double crLHS11 = crLHS10*(crLHS7 + crLHS9*h) + mu;
const double crLHS12 = pow(N[0], 2);
const double crLHS13 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0) + DN(3,0)*v_conv_ns(3,0);
const double crLHS14 = crLHS13*rho;
const double crLHS15 = N[0]*crLHS8;
const double crLHS16 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crLHS17 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crLHS18 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crLHS19 = mesh_velocity(3,0) - v_conv_ns(3,0);
const double crLHS20 = N[0]*crLHS16 + N[1]*crLHS17 + N[2]*crLHS18 + N[3]*crLHS19;
const double crLHS21 = DN(0,0)*crLHS20;
const double crLHS22 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crLHS23 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crLHS24 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crLHS25 = mesh_velocity(3,1) - v_conv_ns(3,1);
const double crLHS26 = N[0]*crLHS22 + N[1]*crLHS23 + N[2]*crLHS24 + N[3]*crLHS25;
const double crLHS27 = DN(0,1)*crLHS26;
const double crLHS28 = mesh_velocity(0,2) - v_conv_ns(0,2);
const double crLHS29 = mesh_velocity(1,2) - v_conv_ns(1,2);
const double crLHS30 = mesh_velocity(2,2) - v_conv_ns(2,2);
const double crLHS31 = mesh_velocity(3,2) - v_conv_ns(3,2);
const double crLHS32 = N[0]*crLHS28 + N[1]*crLHS29 + N[2]*crLHS30 + N[3]*crLHS31;
const double crLHS33 = DN(0,2)*crLHS32;
const double crLHS34 = -N[0]*bdf0*rho*time_coeff - N[0]*crLHS8 + crLHS21*rho + crLHS27*rho + crLHS33*rho;
const double crLHS35 = rho*time_coeff;
const double crLHS36 = 1.0/h;
const double crLHS37 = crLHS35*dyn_tau/dt + crLHS36*crLHS7 + crLHS9 + mu*stab_c1/pow(h, 2);
const double crLHS38 = 1.0/crLHS37;
const double crLHS39 = 1.0*crLHS38;
const double crLHS40 = crLHS39*(N[0]*crLHS13*rho - crLHS34);
const double crLHS41 = crLHS21 + crLHS27 + crLHS33;
const double crLHS42 = crLHS41*rho;
const double crLHS43 = DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0) + DN(3,1)*v_conv_ns(3,0);
const double crLHS44 = crLHS26*rho;
const double crLHS45 = DN(0,2)*v_conv_ns(0,0) + DN(1,2)*v_conv_ns(1,0) + DN(2,2)*v_conv_ns(2,0) + DN(3,2)*v_conv_ns(3,0);
const double crLHS46 = crLHS32*rho;
const double crLHS47 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + DN(3,0)*p[3] - crLHS14*crLHS20 + crLHS35*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0) + N[3]*acceleration(3,0)) - crLHS43*crLHS44 - crLHS45*crLHS46 + crLHS8*(N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0) + N[3]*v_conv_ns(3,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0) + N[3]*f(3,0));
const double crLHS48 = crLHS47*rho;
const double crLHS49 = DN(0,0)*N[0];
const double crLHS50 = 2.0*crLHS38;
const double crLHS51 = N[0]*rho;
const double crLHS52 = DN(0,0)*crLHS16 + DN(0,1)*crLHS22 + DN(0,2)*crLHS28 + DN(1,0)*crLHS17 + DN(1,1)*crLHS23 + DN(1,2)*crLHS29 + DN(2,0)*crLHS18 + DN(2,1)*crLHS24 + DN(2,2)*crLHS30 + DN(3,0)*crLHS19 + DN(3,1)*crLHS25 + DN(3,2)*crLHS31;
const double crLHS53 = crLHS40*crLHS52;
const double crLHS54 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1) + DN(3,1)*v_conv_ns(3,1);
const double crLHS55 = DN(0,2)*v_conv_ns(0,2) + DN(1,2)*v_conv_ns(1,2) + DN(2,2)*v_conv_ns(2,2) + DN(3,2)*v_conv_ns(3,2);
const double crLHS56 = crLHS10*(crLHS13 + crLHS54 + crLHS55);
const double crLHS57 = N[0]*inverse_speed;
const double crLHS58 = crLHS57*crLHS6;
const double crLHS59 = crLHS21*crLHS58;
const double crLHS60 = crLHS20*crLHS57;
const double crLHS61 = 1.0*crLHS36/pow(crLHS37, 2);
const double crLHS62 = crLHS47*crLHS61;
const double crLHS63 = pow(rho, 2);
const double crLHS64 = crLHS63*stab_c2;
const double crLHS65 = crLHS62*crLHS64;
const double crLHS66 = crLHS41*crLHS65;
const double crLHS67 = crLHS12*crLHS8;
const double crLHS68 = crLHS20*inverse_speed;
const double crLHS69 = crLHS6*crLHS68;
const double crLHS70 = crLHS67*crLHS69;
const double crLHS71 = crLHS12*crLHS52;
const double crLHS72 = crLHS65*crLHS68;
const double crLHS73 = bdf0*crLHS35;
const double crLHS74 = -N[0]*crLHS42 + crLHS12*crLHS73 + crLHS67;
const double crLHS75 = C(0,1)*DN(0,1) + C(0,4)*DN(0,2) + crLHS1;
const double crLHS76 = C(1,3)*DN(0,1);
const double crLHS77 = C(3,3)*DN(0,0) + C(3,4)*DN(0,2) + crLHS76;
const double crLHS78 = C(3,5)*DN(0,0);
const double crLHS79 = C(4,5)*DN(0,2);
const double crLHS80 = C(1,5)*DN(0,1) + crLHS78 + crLHS79;
const double crLHS81 = DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1) + DN(3,0)*v_conv_ns(3,1);
const double crLHS82 = -DN(0,0)*DN(0,1)*crLHS11;
const double crLHS83 = crLHS81*rho;
const double crLHS84 = crLHS39*crLHS67;
const double crLHS85 = DN(0,1)*N[0];
const double crLHS86 = crLHS56*crLHS6;
const double crLHS87 = crLHS68*crLHS86;
const double crLHS88 = crLHS63*crLHS81;
const double crLHS89 = crLHS39*crLHS52;
const double crLHS90 = crLHS12*crLHS89;
const double crLHS91 = N[0]*crLHS39;
const double crLHS92 = crLHS41*crLHS91;
const double crLHS93 = DN(0,2)*v_conv_ns(0,1) + DN(1,2)*v_conv_ns(1,1) + DN(2,2)*v_conv_ns(2,1) + DN(3,2)*v_conv_ns(3,1);
const double crLHS94 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + DN(3,1)*p[3] - crLHS20*crLHS83 + crLHS35*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1) + N[3]*acceleration(3,1)) - crLHS44*crLHS54 - crLHS46*crLHS93 + crLHS8*(N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1) + N[3]*v_conv_ns(3,1)) - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1) + N[3]*f(3,1));
const double crLHS95 = crLHS61*crLHS94;
const double crLHS96 = crLHS64*crLHS95;
const double crLHS97 = crLHS68*crLHS71;
const double crLHS98 = crLHS41*crLHS60;
const double crLHS99 = C(0,2)*DN(0,2) + C(0,4)*DN(0,1) + crLHS3;
const double crLHS100 = C(3,4)*DN(0,1);
const double crLHS101 = C(2,3)*DN(0,2) + crLHS100 + crLHS78;
const double crLHS102 = C(2,5)*DN(0,2);
const double crLHS103 = C(4,5)*DN(0,1) + C(5,5)*DN(0,0) + crLHS102;
const double crLHS104 = DN(0,0)*v_conv_ns(0,2) + DN(1,0)*v_conv_ns(1,2) + DN(2,0)*v_conv_ns(2,2) + DN(3,0)*v_conv_ns(3,2);
const double crLHS105 = -DN(0,0)*DN(0,2)*crLHS11;
const double crLHS106 = crLHS104*rho;
const double crLHS107 = DN(0,2)*N[0];
const double crLHS108 = crLHS104*crLHS63;
const double crLHS109 = DN(0,1)*v_conv_ns(0,2) + DN(1,1)*v_conv_ns(1,2) + DN(2,1)*v_conv_ns(2,2) + DN(3,1)*v_conv_ns(3,2);
const double crLHS110 = DN(0,2)*p[0] + DN(1,2)*p[1] + DN(2,2)*p[2] + DN(3,2)*p[3] - crLHS106*crLHS20 - crLHS109*crLHS44 + crLHS35*(N[0]*acceleration(0,2) + N[1]*acceleration(1,2) + N[2]*acceleration(2,2) + N[3]*acceleration(3,2)) - crLHS46*crLHS55 + crLHS8*(N[0]*v_conv_ns(0,2) + N[1]*v_conv_ns(1,2) + N[2]*v_conv_ns(2,2) + N[3]*v_conv_ns(3,2)) - rho*(N[0]*f(0,2) + N[1]*f(1,2) + N[2]*f(2,2) + N[3]*f(3,2));
const double crLHS111 = crLHS110*crLHS61;
const double crLHS112 = crLHS111*crLHS64;
const double crLHS113 = crLHS39*crLHS83;
const double crLHS114 = crLHS106*crLHS39;
const double crLHS115 = crLHS69*crLHS95;
const double crLHS116 = crLHS111*crLHS69;
const double crLHS117 = C(0,0)*DN(1,0) + C(0,3)*DN(1,1) + C(0,5)*DN(1,2);
const double crLHS118 = C(0,3)*DN(1,0);
const double crLHS119 = C(3,3)*DN(1,1) + C(3,5)*DN(1,2) + crLHS118;
const double crLHS120 = C(0,5)*DN(1,0);
const double crLHS121 = C(3,5)*DN(1,1) + C(5,5)*DN(1,2) + crLHS120;
const double crLHS122 = N[1]*crLHS8;
const double crLHS123 = DN(1,0)*crLHS20;
const double crLHS124 = DN(1,1)*crLHS26;
const double crLHS125 = DN(1,2)*crLHS32;
const double crLHS126 = crLHS123 + crLHS124 + crLHS125;
const double crLHS127 = crLHS126*rho;
const double crLHS128 = N[1]*rho;
const double crLHS129 = crLHS56*crLHS58;
const double crLHS130 = crLHS126*crLHS60;
const double crLHS131 = N[1]*crLHS15;
const double crLHS132 = N[0]*crLHS73;
const double crLHS133 = N[1]*crLHS132 + crLHS131;
const double crLHS134 = -N[1]*crLHS42 + crLHS133;
const double crLHS135 = DN(0,0)*DN(1,0);
const double crLHS136 = N[0]*crLHS14;
const double crLHS137 = DN(0,0)*N[1];
const double crLHS138 = crLHS39*crLHS48;
const double crLHS139 = DN(1,0)*N[0];
const double crLHS140 = crLHS62*crLHS69;
const double crLHS141 = N[0]*N[1];
const double crLHS142 = crLHS141*crLHS52;
const double crLHS143 = N[1]*crLHS136 + crLHS11*crLHS135 - crLHS131*crLHS140 + crLHS137*crLHS138 + crLHS138*crLHS139 - crLHS142*crLHS72;
const double crLHS144 = C(0,1)*DN(1,1) + C(0,4)*DN(1,2) + crLHS118;
const double crLHS145 = C(1,3)*DN(1,1);
const double crLHS146 = C(3,3)*DN(1,0) + C(3,4)*DN(1,2) + crLHS145;
const double crLHS147 = C(3,5)*DN(1,0);
const double crLHS148 = C(4,5)*DN(1,2);
const double crLHS149 = C(1,5)*DN(1,1) + crLHS147 + crLHS148;
const double crLHS150 = DN(0,0)*crLHS11;
const double crLHS151 = DN(1,1)*crLHS150;
const double crLHS152 = crLHS126*crLHS91;
const double crLHS153 = DN(1,1)*N[0];
const double crLHS154 = crLHS39*rho;
const double crLHS155 = crLHS154*crLHS94;
const double crLHS156 = crLHS141*crLHS89;
const double crLHS157 = crLHS142*crLHS68;
const double crLHS158 = -crLHS113*crLHS131 - crLHS115*crLHS131 + crLHS137*crLHS155 + crLHS139*crLHS155 + crLHS141*crLHS83 - crLHS156*crLHS88 - crLHS157*crLHS96;
const double crLHS159 = C(0,2)*DN(1,2) + C(0,4)*DN(1,1) + crLHS120;
const double crLHS160 = C(3,4)*DN(1,1);
const double crLHS161 = C(2,3)*DN(1,2) + crLHS147 + crLHS160;
const double crLHS162 = C(2,5)*DN(1,2);
const double crLHS163 = C(4,5)*DN(1,1) + C(5,5)*DN(1,0) + crLHS162;
const double crLHS164 = DN(1,2)*crLHS150;
const double crLHS165 = DN(1,2)*N[0];
const double crLHS166 = crLHS110*crLHS154;
const double crLHS167 = crLHS106*crLHS141 - crLHS108*crLHS156 - crLHS112*crLHS157 - crLHS114*crLHS131 - crLHS116*crLHS131 + crLHS137*crLHS166 + crLHS139*crLHS166;
const double crLHS168 = crLHS58*crLHS62;
const double crLHS169 = C(0,0)*DN(2,0) + C(0,3)*DN(2,1) + C(0,5)*DN(2,2);
const double crLHS170 = C(0,3)*DN(2,0);
const double crLHS171 = C(3,3)*DN(2,1) + C(3,5)*DN(2,2) + crLHS170;
const double crLHS172 = C(0,5)*DN(2,0);
const double crLHS173 = C(3,5)*DN(2,1) + C(5,5)*DN(2,2) + crLHS172;
const double crLHS174 = N[2]*crLHS8;
const double crLHS175 = DN(2,0)*crLHS20;
const double crLHS176 = DN(2,1)*crLHS26;
const double crLHS177 = DN(2,2)*crLHS32;
const double crLHS178 = crLHS175 + crLHS176 + crLHS177;
const double crLHS179 = crLHS178*rho;
const double crLHS180 = N[2]*rho;
const double crLHS181 = crLHS178*crLHS60;
const double crLHS182 = N[2]*crLHS15;
const double crLHS183 = N[2]*crLHS132 + crLHS182;
const double crLHS184 = -N[2]*crLHS42 + crLHS183;
const double crLHS185 = DN(0,0)*DN(2,0);
const double crLHS186 = DN(0,0)*N[2];
const double crLHS187 = DN(2,0)*N[0];
const double crLHS188 = N[0]*N[2];
const double crLHS189 = crLHS188*crLHS52;
const double crLHS190 = N[2]*crLHS136 + crLHS11*crLHS185 + crLHS138*crLHS186 + crLHS138*crLHS187 - crLHS140*crLHS182 - crLHS189*crLHS72;
const double crLHS191 = C(0,1)*DN(2,1) + C(0,4)*DN(2,2) + crLHS170;
const double crLHS192 = C(1,3)*DN(2,1);
const double crLHS193 = C(3,3)*DN(2,0) + C(3,4)*DN(2,2) + crLHS192;
const double crLHS194 = C(3,5)*DN(2,0);
const double crLHS195 = C(4,5)*DN(2,2);
const double crLHS196 = C(1,5)*DN(2,1) + crLHS194 + crLHS195;
const double crLHS197 = DN(2,1)*crLHS150;
const double crLHS198 = crLHS178*crLHS91;
const double crLHS199 = DN(2,1)*N[0];
const double crLHS200 = crLHS188*crLHS89;
const double crLHS201 = crLHS189*crLHS68;
const double crLHS202 = -crLHS113*crLHS182 - crLHS115*crLHS182 + crLHS155*crLHS186 + crLHS155*crLHS187 + crLHS188*crLHS83 - crLHS200*crLHS88 - crLHS201*crLHS96;
const double crLHS203 = C(0,2)*DN(2,2) + C(0,4)*DN(2,1) + crLHS172;
const double crLHS204 = C(3,4)*DN(2,1);
const double crLHS205 = C(2,3)*DN(2,2) + crLHS194 + crLHS204;
const double crLHS206 = C(2,5)*DN(2,2);
const double crLHS207 = C(4,5)*DN(2,1) + C(5,5)*DN(2,0) + crLHS206;
const double crLHS208 = DN(2,2)*crLHS150;
const double crLHS209 = DN(2,2)*N[0];
const double crLHS210 = crLHS106*crLHS188 - crLHS108*crLHS200 - crLHS112*crLHS201 - crLHS114*crLHS182 - crLHS116*crLHS182 + crLHS166*crLHS186 + crLHS166*crLHS187;
const double crLHS211 = C(0,0)*DN(3,0) + C(0,3)*DN(3,1) + C(0,5)*DN(3,2);
const double crLHS212 = C(0,3)*DN(3,0);
const double crLHS213 = C(3,3)*DN(3,1) + C(3,5)*DN(3,2) + crLHS212;
const double crLHS214 = C(0,5)*DN(3,0);
const double crLHS215 = C(3,5)*DN(3,1) + C(5,5)*DN(3,2) + crLHS214;
const double crLHS216 = N[3]*crLHS8;
const double crLHS217 = DN(3,0)*crLHS20;
const double crLHS218 = DN(3,1)*crLHS26;
const double crLHS219 = DN(3,2)*crLHS32;
const double crLHS220 = crLHS217 + crLHS218 + crLHS219;
const double crLHS221 = crLHS220*rho;
const double crLHS222 = N[3]*rho;
const double crLHS223 = crLHS220*crLHS60;
const double crLHS224 = N[3]*crLHS15;
const double crLHS225 = N[3]*crLHS132 + crLHS224;
const double crLHS226 = -N[3]*crLHS42 + crLHS225;
const double crLHS227 = DN(0,0)*DN(3,0);
const double crLHS228 = DN(0,0)*N[3];
const double crLHS229 = DN(3,0)*N[0];
const double crLHS230 = N[0]*N[3];
const double crLHS231 = crLHS230*crLHS52;
const double crLHS232 = N[3]*crLHS136 + crLHS11*crLHS227 + crLHS138*crLHS228 + crLHS138*crLHS229 - crLHS140*crLHS224 - crLHS231*crLHS72;
const double crLHS233 = C(0,1)*DN(3,1) + C(0,4)*DN(3,2) + crLHS212;
const double crLHS234 = C(1,3)*DN(3,1);
const double crLHS235 = C(3,3)*DN(3,0) + C(3,4)*DN(3,2) + crLHS234;
const double crLHS236 = C(3,5)*DN(3,0);
const double crLHS237 = C(4,5)*DN(3,2);
const double crLHS238 = C(1,5)*DN(3,1) + crLHS236 + crLHS237;
const double crLHS239 = DN(3,1)*crLHS150;
const double crLHS240 = crLHS220*crLHS91;
const double crLHS241 = DN(3,1)*N[0];
const double crLHS242 = crLHS230*crLHS89;
const double crLHS243 = crLHS231*crLHS68;
const double crLHS244 = -crLHS113*crLHS224 - crLHS115*crLHS224 + crLHS155*crLHS228 + crLHS155*crLHS229 + crLHS230*crLHS83 - crLHS242*crLHS88 - crLHS243*crLHS96;
const double crLHS245 = C(0,2)*DN(3,2) + C(0,4)*DN(3,1) + crLHS214;
const double crLHS246 = C(3,4)*DN(3,1);
const double crLHS247 = C(2,3)*DN(3,2) + crLHS236 + crLHS246;
const double crLHS248 = C(2,5)*DN(3,2);
const double crLHS249 = C(4,5)*DN(3,1) + C(5,5)*DN(3,0) + crLHS248;
const double crLHS250 = DN(3,2)*crLHS150;
const double crLHS251 = DN(3,2)*N[0];
const double crLHS252 = crLHS106*crLHS230 - crLHS108*crLHS242 - crLHS112*crLHS243 - crLHS114*crLHS224 - crLHS116*crLHS224 + crLHS166*crLHS228 + crLHS166*crLHS229;
const double crLHS253 = C(0,1)*DN(0,0) + C(1,5)*DN(0,2) + crLHS76;
const double crLHS254 = C(0,4)*DN(0,0) + crLHS100 + crLHS79;
const double crLHS255 = crLHS84*rho;
const double crLHS256 = crLHS86*inverse_speed;
const double crLHS257 = crLHS256*crLHS26;
const double crLHS258 = crLHS43*crLHS63;
const double crLHS259 = crLHS26*inverse_speed;
const double crLHS260 = crLHS259*crLHS6;
const double crLHS261 = crLHS260*crLHS67;
const double crLHS262 = crLHS259*crLHS71;
const double crLHS263 = crLHS26*crLHS57;
const double crLHS264 = C(1,1)*DN(0,1) + C(1,3)*DN(0,0) + C(1,4)*DN(0,2);
const double crLHS265 = C(1,4)*DN(0,1);
const double crLHS266 = C(3,4)*DN(0,0) + C(4,4)*DN(0,2) + crLHS265;
const double crLHS267 = pow(DN(0,1), 2);
const double crLHS268 = crLHS12*rho;
const double crLHS269 = crLHS39*(N[0]*crLHS54*rho - crLHS34);
const double crLHS270 = crLHS269*crLHS52;
const double crLHS271 = crLHS263*crLHS41;
const double crLHS272 = C(1,2)*DN(0,2) + C(1,5)*DN(0,0) + crLHS265;
const double crLHS273 = C(2,4)*DN(0,2);
const double crLHS274 = C(4,4)*DN(0,1) + C(4,5)*DN(0,0) + crLHS273;
const double crLHS275 = -DN(0,1)*DN(0,2)*crLHS11;
const double crLHS276 = crLHS109*crLHS63;
const double crLHS277 = crLHS154*crLHS43;
const double crLHS278 = crLHS109*crLHS154;
const double crLHS279 = crLHS260*crLHS62;
const double crLHS280 = crLHS58*crLHS95;
const double crLHS281 = crLHS111*crLHS260;
const double crLHS282 = C(0,1)*DN(1,0) + C(1,5)*DN(1,2) + crLHS145;
const double crLHS283 = C(0,4)*DN(1,0) + crLHS148 + crLHS160;
const double crLHS284 = DN(0,1)*crLHS11;
const double crLHS285 = DN(1,0)*crLHS284;
const double crLHS286 = crLHS126*crLHS263;
const double crLHS287 = N[1]*crLHS51;
const double crLHS288 = DN(0,1)*N[1];
const double crLHS289 = crLHS142*crLHS259;
const double crLHS290 = -crLHS131*crLHS277 - crLHS131*crLHS279 + crLHS138*crLHS153 + crLHS138*crLHS288 - crLHS156*crLHS258 + crLHS287*crLHS43 - crLHS289*crLHS65;
const double crLHS291 = C(1,1)*DN(1,1) + C(1,3)*DN(1,0) + C(1,4)*DN(1,2);
const double crLHS292 = C(1,4)*DN(1,1);
const double crLHS293 = C(3,4)*DN(1,0) + C(4,4)*DN(1,2) + crLHS292;
const double crLHS294 = DN(0,1)*DN(1,1);
const double crLHS295 = crLHS51*crLHS54;
const double crLHS296 = crLHS260*crLHS95;
const double crLHS297 = N[1]*crLHS295 + crLHS11*crLHS294 - crLHS131*crLHS296 + crLHS153*crLHS155 + crLHS155*crLHS288 - crLHS289*crLHS96;
const double crLHS298 = C(1,2)*DN(1,2) + C(1,5)*DN(1,0) + crLHS292;
const double crLHS299 = C(2,4)*DN(1,2);
const double crLHS300 = C(4,4)*DN(1,1) + C(4,5)*DN(1,0) + crLHS299;
const double crLHS301 = DN(1,2)*crLHS284;
const double crLHS302 = crLHS109*crLHS287 - crLHS112*crLHS289 - crLHS131*crLHS278 - crLHS131*crLHS281 + crLHS153*crLHS166 - crLHS156*crLHS276 + crLHS166*crLHS288;
const double crLHS303 = C(0,1)*DN(2,0) + C(1,5)*DN(2,2) + crLHS192;
const double crLHS304 = C(0,4)*DN(2,0) + crLHS195 + crLHS204;
const double crLHS305 = DN(2,0)*crLHS284;
const double crLHS306 = crLHS178*crLHS263;
const double crLHS307 = N[2]*crLHS51;
const double crLHS308 = DN(0,1)*N[2];
const double crLHS309 = crLHS189*crLHS259;
const double crLHS310 = crLHS138*crLHS199 + crLHS138*crLHS308 - crLHS182*crLHS277 - crLHS182*crLHS279 - crLHS200*crLHS258 + crLHS307*crLHS43 - crLHS309*crLHS65;
const double crLHS311 = C(1,1)*DN(2,1) + C(1,3)*DN(2,0) + C(1,4)*DN(2,2);
const double crLHS312 = C(1,4)*DN(2,1);
const double crLHS313 = C(3,4)*DN(2,0) + C(4,4)*DN(2,2) + crLHS312;
const double crLHS314 = DN(0,1)*DN(2,1);
const double crLHS315 = N[2]*crLHS295 + crLHS11*crLHS314 + crLHS155*crLHS199 + crLHS155*crLHS308 - crLHS182*crLHS296 - crLHS309*crLHS96;
const double crLHS316 = C(1,2)*DN(2,2) + C(1,5)*DN(2,0) + crLHS312;
const double crLHS317 = C(2,4)*DN(2,2);
const double crLHS318 = C(4,4)*DN(2,1) + C(4,5)*DN(2,0) + crLHS317;
const double crLHS319 = DN(2,2)*crLHS284;
const double crLHS320 = crLHS109*crLHS307 - crLHS112*crLHS309 + crLHS166*crLHS199 + crLHS166*crLHS308 - crLHS182*crLHS278 - crLHS182*crLHS281 - crLHS200*crLHS276;
const double crLHS321 = C(0,1)*DN(3,0) + C(1,5)*DN(3,2) + crLHS234;
const double crLHS322 = C(0,4)*DN(3,0) + crLHS237 + crLHS246;
const double crLHS323 = DN(3,0)*crLHS284;
const double crLHS324 = crLHS220*crLHS263;
const double crLHS325 = N[3]*crLHS51;
const double crLHS326 = DN(0,1)*N[3];
const double crLHS327 = crLHS231*crLHS259;
const double crLHS328 = crLHS138*crLHS241 + crLHS138*crLHS326 - crLHS224*crLHS277 - crLHS224*crLHS279 - crLHS242*crLHS258 + crLHS325*crLHS43 - crLHS327*crLHS65;
const double crLHS329 = C(1,1)*DN(3,1) + C(1,3)*DN(3,0) + C(1,4)*DN(3,2);
const double crLHS330 = C(1,4)*DN(3,1);
const double crLHS331 = C(3,4)*DN(3,0) + C(4,4)*DN(3,2) + crLHS330;
const double crLHS332 = DN(0,1)*DN(3,1);
const double crLHS333 = N[3]*crLHS295 + crLHS11*crLHS332 + crLHS155*crLHS241 + crLHS155*crLHS326 - crLHS224*crLHS296 - crLHS327*crLHS96;
const double crLHS334 = C(1,2)*DN(3,2) + C(1,5)*DN(3,0) + crLHS330;
const double crLHS335 = C(2,4)*DN(3,2);
const double crLHS336 = C(4,4)*DN(3,1) + C(4,5)*DN(3,0) + crLHS335;
const double crLHS337 = DN(3,2)*crLHS284;
const double crLHS338 = crLHS109*crLHS325 - crLHS112*crLHS327 + crLHS166*crLHS241 + crLHS166*crLHS326 - crLHS224*crLHS278 - crLHS224*crLHS281 - crLHS242*crLHS276;
const double crLHS339 = C(0,2)*DN(0,0) + C(2,3)*DN(0,1) + crLHS102;
const double crLHS340 = crLHS256*crLHS32;
const double crLHS341 = crLHS45*crLHS63;
const double crLHS342 = crLHS32*inverse_speed;
const double crLHS343 = crLHS342*crLHS6;
const double crLHS344 = crLHS343*crLHS67;
const double crLHS345 = crLHS342*crLHS71;
const double crLHS346 = crLHS32*crLHS57;
const double crLHS347 = C(1,2)*DN(0,1) + C(2,3)*DN(0,0) + crLHS273;
const double crLHS348 = crLHS63*crLHS93;
const double crLHS349 = crLHS346*crLHS41;
const double crLHS350 = C(2,2)*DN(0,2) + C(2,4)*DN(0,1) + C(2,5)*DN(0,0);
const double crLHS351 = pow(DN(0,2), 2);
const double crLHS352 = crLHS39*(N[0]*crLHS55*rho - crLHS34);
const double crLHS353 = crLHS352*crLHS52;
const double crLHS354 = crLHS154*crLHS45;
const double crLHS355 = crLHS154*crLHS93;
const double crLHS356 = crLHS343*crLHS62;
const double crLHS357 = crLHS343*crLHS95;
const double crLHS358 = crLHS111*crLHS58;
const double crLHS359 = C(0,2)*DN(1,0) + C(2,3)*DN(1,1) + crLHS162;
const double crLHS360 = DN(0,2)*crLHS11;
const double crLHS361 = DN(1,0)*crLHS360;
const double crLHS362 = crLHS126*crLHS346;
const double crLHS363 = DN(0,2)*N[1];
const double crLHS364 = crLHS142*crLHS342;
const double crLHS365 = -crLHS131*crLHS354 - crLHS131*crLHS356 + crLHS138*crLHS165 + crLHS138*crLHS363 - crLHS156*crLHS341 + crLHS287*crLHS45 - crLHS364*crLHS65;
const double crLHS366 = C(1,2)*DN(1,1) + C(2,3)*DN(1,0) + crLHS299;
const double crLHS367 = DN(1,1)*crLHS360;
const double crLHS368 = -crLHS131*crLHS355 - crLHS131*crLHS357 + crLHS155*crLHS165 + crLHS155*crLHS363 - crLHS156*crLHS348 + crLHS287*crLHS93 - crLHS364*crLHS96;
const double crLHS369 = C(2,2)*DN(1,2) + C(2,4)*DN(1,1) + C(2,5)*DN(1,0);
const double crLHS370 = DN(0,2)*DN(1,2);
const double crLHS371 = crLHS51*crLHS55;
const double crLHS372 = crLHS111*crLHS343;
const double crLHS373 = N[1]*crLHS371 + crLHS11*crLHS370 - crLHS112*crLHS364 - crLHS131*crLHS372 + crLHS165*crLHS166 + crLHS166*crLHS363;
const double crLHS374 = C(0,2)*DN(2,0) + C(2,3)*DN(2,1) + crLHS206;
const double crLHS375 = DN(2,0)*crLHS360;
const double crLHS376 = crLHS178*crLHS346;
const double crLHS377 = DN(0,2)*N[2];
const double crLHS378 = crLHS189*crLHS342;
const double crLHS379 = crLHS138*crLHS209 + crLHS138*crLHS377 - crLHS182*crLHS354 - crLHS182*crLHS356 - crLHS200*crLHS341 + crLHS307*crLHS45 - crLHS378*crLHS65;
const double crLHS380 = C(1,2)*DN(2,1) + C(2,3)*DN(2,0) + crLHS317;
const double crLHS381 = DN(2,1)*crLHS360;
const double crLHS382 = crLHS155*crLHS209 + crLHS155*crLHS377 - crLHS182*crLHS355 - crLHS182*crLHS357 - crLHS200*crLHS348 + crLHS307*crLHS93 - crLHS378*crLHS96;
const double crLHS383 = C(2,2)*DN(2,2) + C(2,4)*DN(2,1) + C(2,5)*DN(2,0);
const double crLHS384 = DN(0,2)*DN(2,2);
const double crLHS385 = N[2]*crLHS371 + crLHS11*crLHS384 - crLHS112*crLHS378 + crLHS166*crLHS209 + crLHS166*crLHS377 - crLHS182*crLHS372;
const double crLHS386 = C(0,2)*DN(3,0) + C(2,3)*DN(3,1) + crLHS248;
const double crLHS387 = DN(3,0)*crLHS360;
const double crLHS388 = crLHS220*crLHS346;
const double crLHS389 = DN(0,2)*N[3];
const double crLHS390 = crLHS231*crLHS342;
const double crLHS391 = crLHS138*crLHS251 + crLHS138*crLHS389 - crLHS224*crLHS354 - crLHS224*crLHS356 - crLHS242*crLHS341 + crLHS325*crLHS45 - crLHS390*crLHS65;
const double crLHS392 = C(1,2)*DN(3,1) + C(2,3)*DN(3,0) + crLHS335;
const double crLHS393 = DN(3,1)*crLHS360;
const double crLHS394 = crLHS155*crLHS251 + crLHS155*crLHS389 - crLHS224*crLHS355 - crLHS224*crLHS357 - crLHS242*crLHS348 + crLHS325*crLHS93 - crLHS390*crLHS96;
const double crLHS395 = C(2,2)*DN(3,2) + C(2,4)*DN(3,1) + C(2,5)*DN(3,0);
const double crLHS396 = DN(0,2)*DN(3,2);
const double crLHS397 = N[3]*crLHS371 + crLHS11*crLHS396 - crLHS112*crLHS390 + crLHS166*crLHS251 + crLHS166*crLHS389 - crLHS224*crLHS372;
const double crLHS398 = crLHS15*crLHS39;
const double crLHS399 = crLHS39*crLHS42;
const double crLHS400 = gauss_weight*(N[0] + crLHS398 + crLHS399 + crLHS51*crLHS89);
const double crLHS401 = crLHS39*gauss_weight;
const double crLHS402 = crLHS39*crLHS8;
const double crLHS403 = crLHS89*rho;
const double crLHS404 = crLHS127*crLHS39;
const double crLHS405 = -crLHS401*(crLHS135 + crLHS294 + crLHS370);
const double crLHS406 = crLHS179*crLHS39;
const double crLHS407 = -crLHS401*(crLHS185 + crLHS314 + crLHS384);
const double crLHS408 = crLHS221*crLHS39;
const double crLHS409 = -crLHS401*(crLHS227 + crLHS332 + crLHS396);
const double crLHS410 = -N[1]*bdf0*rho*time_coeff - N[1]*crLHS8 + crLHS123*rho + crLHS124*rho + crLHS125*rho;
const double crLHS411 = N[1]*crLHS13*rho - crLHS410;
const double crLHS412 = crLHS39*crLHS411;
const double crLHS413 = crLHS412*crLHS52;
const double crLHS414 = N[1]*crLHS256;
const double crLHS415 = N[1]*crLHS68;
const double crLHS416 = -crLHS126*crLHS51 + crLHS133;
const double crLHS417 = N[1]*crLHS39;
const double crLHS418 = crLHS41*crLHS417;
const double crLHS419 = crLHS41*crLHS415;
const double crLHS420 = crLHS6*inverse_speed;
const double crLHS421 = N[1]*crLHS420;
const double crLHS422 = crLHS421*crLHS62;
const double crLHS423 = pow(DN(1,0), 2);
const double crLHS424 = pow(N[1], 2);
const double crLHS425 = DN(1,0)*N[1];
const double crLHS426 = N[1]*crLHS72;
const double crLHS427 = crLHS424*crLHS8;
const double crLHS428 = crLHS424*crLHS52;
const double crLHS429 = -N[1]*crLHS127 + crLHS424*crLHS73 + crLHS427;
const double crLHS430 = -DN(1,0)*DN(1,1)*crLHS11;
const double crLHS431 = DN(1,1)*N[1];
const double crLHS432 = crLHS424*crLHS89;
const double crLHS433 = crLHS126*crLHS417;
const double crLHS434 = crLHS428*crLHS68;
const double crLHS435 = crLHS126*crLHS415;
const double crLHS436 = -DN(1,0)*DN(1,2)*crLHS11;
const double crLHS437 = DN(1,2)*N[1];
const double crLHS438 = N[2]*crLHS122;
const double crLHS439 = N[1]*crLHS73;
const double crLHS440 = N[2]*crLHS439 + crLHS438;
const double crLHS441 = -N[2]*crLHS127 + crLHS440;
const double crLHS442 = DN(1,0)*DN(2,0);
const double crLHS443 = N[1]*crLHS14;
const double crLHS444 = DN(1,0)*N[2];
const double crLHS445 = DN(2,0)*N[1];
const double crLHS446 = N[1]*N[2];
const double crLHS447 = crLHS446*crLHS52;
const double crLHS448 = N[2]*crLHS443 + crLHS11*crLHS442 + crLHS138*crLHS444 + crLHS138*crLHS445 - crLHS140*crLHS438 - crLHS447*crLHS72;
const double crLHS449 = DN(1,0)*crLHS11;
const double crLHS450 = DN(2,1)*crLHS449;
const double crLHS451 = crLHS178*crLHS417;
const double crLHS452 = DN(2,1)*N[1];
const double crLHS453 = crLHS178*crLHS415;
const double crLHS454 = crLHS446*crLHS89;
const double crLHS455 = crLHS447*crLHS68;
const double crLHS456 = -crLHS113*crLHS438 - crLHS115*crLHS438 + crLHS155*crLHS444 + crLHS155*crLHS445 + crLHS446*crLHS83 - crLHS454*crLHS88 - crLHS455*crLHS96;
const double crLHS457 = DN(2,2)*crLHS449;
const double crLHS458 = DN(2,2)*N[1];
const double crLHS459 = crLHS106*crLHS446 - crLHS108*crLHS454 - crLHS112*crLHS455 - crLHS114*crLHS438 - crLHS116*crLHS438 + crLHS166*crLHS444 + crLHS166*crLHS445;
const double crLHS460 = N[3]*crLHS122;
const double crLHS461 = N[3]*crLHS439 + crLHS460;
const double crLHS462 = -N[3]*crLHS127 + crLHS461;
const double crLHS463 = DN(1,0)*DN(3,0);
const double crLHS464 = DN(1,0)*N[3];
const double crLHS465 = DN(3,0)*N[1];
const double crLHS466 = N[1]*N[3];
const double crLHS467 = crLHS466*crLHS52;
const double crLHS468 = N[3]*crLHS443 + crLHS11*crLHS463 + crLHS138*crLHS464 + crLHS138*crLHS465 - crLHS140*crLHS460 - crLHS467*crLHS72;
const double crLHS469 = DN(3,1)*crLHS449;
const double crLHS470 = crLHS220*crLHS417;
const double crLHS471 = DN(3,1)*N[1];
const double crLHS472 = crLHS220*crLHS415;
const double crLHS473 = crLHS466*crLHS89;
const double crLHS474 = crLHS467*crLHS68;
const double crLHS475 = -crLHS113*crLHS460 - crLHS115*crLHS460 + crLHS155*crLHS464 + crLHS155*crLHS465 + crLHS466*crLHS83 - crLHS473*crLHS88 - crLHS474*crLHS96;
const double crLHS476 = DN(3,2)*crLHS449;
const double crLHS477 = DN(3,2)*N[1];
const double crLHS478 = crLHS106*crLHS466 - crLHS108*crLHS473 - crLHS112*crLHS474 - crLHS114*crLHS460 - crLHS116*crLHS460 + crLHS166*crLHS464 + crLHS166*crLHS465;
const double crLHS479 = N[1]*crLHS259;
const double crLHS480 = N[1]*crLHS54*rho - crLHS410;
const double crLHS481 = crLHS39*crLHS480;
const double crLHS482 = crLHS481*crLHS52;
const double crLHS483 = crLHS41*crLHS479;
const double crLHS484 = crLHS421*crLHS95;
const double crLHS485 = crLHS259*crLHS428;
const double crLHS486 = crLHS126*crLHS479;
const double crLHS487 = pow(DN(1,1), 2);
const double crLHS488 = crLHS54*rho;
const double crLHS489 = -DN(1,1)*DN(1,2)*crLHS11;
const double crLHS490 = DN(1,1)*crLHS11;
const double crLHS491 = DN(2,0)*crLHS490;
const double crLHS492 = crLHS178*crLHS479;
const double crLHS493 = N[2]*crLHS128;
const double crLHS494 = DN(1,1)*N[2];
const double crLHS495 = crLHS259*crLHS447;
const double crLHS496 = crLHS138*crLHS452 + crLHS138*crLHS494 - crLHS258*crLHS454 - crLHS277*crLHS438 - crLHS279*crLHS438 + crLHS43*crLHS493 - crLHS495*crLHS65;
const double crLHS497 = DN(1,1)*DN(2,1);
const double crLHS498 = N[1]*crLHS488;
const double crLHS499 = N[2]*crLHS498 + crLHS11*crLHS497 + crLHS155*crLHS452 + crLHS155*crLHS494 - crLHS296*crLHS438 - crLHS495*crLHS96;
const double crLHS500 = DN(2,2)*crLHS490;
const double crLHS501 = crLHS109*crLHS493 - crLHS112*crLHS495 + crLHS166*crLHS452 + crLHS166*crLHS494 - crLHS276*crLHS454 - crLHS278*crLHS438 - crLHS281*crLHS438;
const double crLHS502 = DN(3,0)*crLHS490;
const double crLHS503 = crLHS220*crLHS479;
const double crLHS504 = N[3]*crLHS128;
const double crLHS505 = DN(1,1)*N[3];
const double crLHS506 = crLHS259*crLHS467;
const double crLHS507 = crLHS138*crLHS471 + crLHS138*crLHS505 - crLHS258*crLHS473 - crLHS277*crLHS460 - crLHS279*crLHS460 + crLHS43*crLHS504 - crLHS506*crLHS65;
const double crLHS508 = DN(1,1)*DN(3,1);
const double crLHS509 = N[3]*crLHS498 + crLHS11*crLHS508 + crLHS155*crLHS471 + crLHS155*crLHS505 - crLHS296*crLHS460 - crLHS506*crLHS96;
const double crLHS510 = DN(3,2)*crLHS490;
const double crLHS511 = crLHS109*crLHS504 - crLHS112*crLHS506 + crLHS166*crLHS471 + crLHS166*crLHS505 - crLHS276*crLHS473 - crLHS278*crLHS460 - crLHS281*crLHS460;
const double crLHS512 = N[1]*crLHS342;
const double crLHS513 = crLHS41*crLHS512;
const double crLHS514 = N[1]*crLHS55*rho - crLHS410;
const double crLHS515 = crLHS39*crLHS514;
const double crLHS516 = crLHS515*crLHS52;
const double crLHS517 = crLHS111*crLHS421;
const double crLHS518 = crLHS342*crLHS428;
const double crLHS519 = crLHS126*crLHS512;
const double crLHS520 = pow(DN(1,2), 2);
const double crLHS521 = DN(1,2)*crLHS11;
const double crLHS522 = DN(2,0)*crLHS521;
const double crLHS523 = crLHS178*crLHS512;
const double crLHS524 = DN(1,2)*N[2];
const double crLHS525 = crLHS342*crLHS447;
const double crLHS526 = crLHS138*crLHS458 + crLHS138*crLHS524 - crLHS341*crLHS454 - crLHS354*crLHS438 - crLHS356*crLHS438 + crLHS45*crLHS493 - crLHS525*crLHS65;
const double crLHS527 = DN(2,1)*crLHS521;
const double crLHS528 = crLHS155*crLHS458 + crLHS155*crLHS524 - crLHS348*crLHS454 - crLHS355*crLHS438 - crLHS357*crLHS438 + crLHS493*crLHS93 - crLHS525*crLHS96;
const double crLHS529 = DN(1,2)*DN(2,2);
const double crLHS530 = crLHS128*crLHS55;
const double crLHS531 = N[2]*crLHS530 + crLHS11*crLHS529 - crLHS112*crLHS525 + crLHS166*crLHS458 + crLHS166*crLHS524 - crLHS372*crLHS438;
const double crLHS532 = DN(3,0)*crLHS521;
const double crLHS533 = crLHS220*crLHS512;
const double crLHS534 = DN(1,2)*N[3];
const double crLHS535 = crLHS342*crLHS467;
const double crLHS536 = crLHS138*crLHS477 + crLHS138*crLHS534 - crLHS341*crLHS473 - crLHS354*crLHS460 - crLHS356*crLHS460 + crLHS45*crLHS504 - crLHS535*crLHS65;
const double crLHS537 = DN(3,1)*crLHS521;
const double crLHS538 = crLHS155*crLHS477 + crLHS155*crLHS534 - crLHS348*crLHS473 - crLHS355*crLHS460 - crLHS357*crLHS460 + crLHS504*crLHS93 - crLHS535*crLHS96;
const double crLHS539 = DN(1,2)*DN(3,2);
const double crLHS540 = N[3]*crLHS530 + crLHS11*crLHS539 - crLHS112*crLHS535 + crLHS166*crLHS477 + crLHS166*crLHS534 - crLHS372*crLHS460;
const double crLHS541 = crLHS122*crLHS39;
const double crLHS542 = gauss_weight*(N[1] + crLHS128*crLHS89 + crLHS404 + crLHS541);
const double crLHS543 = -crLHS401*(crLHS442 + crLHS497 + crLHS529);
const double crLHS544 = -crLHS401*(crLHS463 + crLHS508 + crLHS539);
const double crLHS545 = -N[2]*bdf0*rho*time_coeff - N[2]*crLHS8 + crLHS175*rho + crLHS176*rho + crLHS177*rho;
const double crLHS546 = N[2]*crLHS13*rho - crLHS545;
const double crLHS547 = crLHS39*crLHS546;
const double crLHS548 = crLHS52*crLHS547;
const double crLHS549 = N[2]*crLHS256;
const double crLHS550 = N[2]*crLHS68;
const double crLHS551 = -crLHS178*crLHS51 + crLHS183;
const double crLHS552 = N[2]*crLHS39;
const double crLHS553 = crLHS41*crLHS552;
const double crLHS554 = crLHS41*crLHS550;
const double crLHS555 = N[2]*crLHS420;
const double crLHS556 = crLHS555*crLHS62;
const double crLHS557 = N[2]*crLHS72;
const double crLHS558 = -crLHS128*crLHS178 + crLHS440;
const double crLHS559 = crLHS126*crLHS552;
const double crLHS560 = crLHS126*crLHS550;
const double crLHS561 = pow(DN(2,0), 2);
const double crLHS562 = pow(N[2], 2);
const double crLHS563 = DN(2,0)*N[2];
const double crLHS564 = crLHS562*crLHS8;
const double crLHS565 = crLHS52*crLHS562;
const double crLHS566 = -N[2]*crLHS179 + crLHS562*crLHS73 + crLHS564;
const double crLHS567 = -DN(2,0)*DN(2,1)*crLHS11;
const double crLHS568 = DN(2,1)*N[2];
const double crLHS569 = crLHS562*crLHS89;
const double crLHS570 = crLHS178*crLHS552;
const double crLHS571 = crLHS565*crLHS68;
const double crLHS572 = crLHS178*crLHS550;
const double crLHS573 = -DN(2,0)*DN(2,2)*crLHS11;
const double crLHS574 = DN(2,2)*N[2];
const double crLHS575 = N[3]*crLHS174;
const double crLHS576 = N[2]*N[3]*crLHS73 + crLHS575;
const double crLHS577 = -N[3]*crLHS179 + crLHS576;
const double crLHS578 = DN(2,0)*DN(3,0);
const double crLHS579 = DN(2,0)*N[3];
const double crLHS580 = DN(3,0)*N[2];
const double crLHS581 = N[2]*N[3];
const double crLHS582 = crLHS52*crLHS581;
const double crLHS583 = N[2]*N[3]*crLHS14 + crLHS11*crLHS578 + crLHS138*crLHS579 + crLHS138*crLHS580 - crLHS140*crLHS575 - crLHS582*crLHS72;
const double crLHS584 = DN(2,0)*crLHS11;
const double crLHS585 = DN(3,1)*crLHS584;
const double crLHS586 = crLHS220*crLHS552;
const double crLHS587 = DN(3,1)*N[2];
const double crLHS588 = crLHS220*crLHS550;
const double crLHS589 = crLHS581*crLHS89;
const double crLHS590 = crLHS582*crLHS68;
const double crLHS591 = -crLHS113*crLHS575 - crLHS115*crLHS575 + crLHS155*crLHS579 + crLHS155*crLHS580 + crLHS581*crLHS83 - crLHS589*crLHS88 - crLHS590*crLHS96;
const double crLHS592 = DN(3,2)*crLHS584;
const double crLHS593 = DN(3,2)*N[2];
const double crLHS594 = crLHS106*crLHS581 - crLHS108*crLHS589 - crLHS112*crLHS590 - crLHS114*crLHS575 - crLHS116*crLHS575 + crLHS166*crLHS579 + crLHS166*crLHS580;
const double crLHS595 = N[2]*crLHS259;
const double crLHS596 = N[2]*crLHS54*rho - crLHS545;
const double crLHS597 = crLHS39*crLHS596;
const double crLHS598 = crLHS52*crLHS597;
const double crLHS599 = crLHS41*crLHS595;
const double crLHS600 = crLHS555*crLHS95;
const double crLHS601 = crLHS126*crLHS595;
const double crLHS602 = crLHS259*crLHS565;
const double crLHS603 = crLHS178*crLHS595;
const double crLHS604 = pow(DN(2,1), 2);
const double crLHS605 = -DN(2,1)*DN(2,2)*crLHS11;
const double crLHS606 = DN(2,1)*crLHS11;
const double crLHS607 = DN(3,0)*crLHS606;
const double crLHS608 = crLHS220*crLHS595;
const double crLHS609 = N[3]*crLHS180;
const double crLHS610 = DN(2,1)*N[3];
const double crLHS611 = crLHS259*crLHS582;
const double crLHS612 = crLHS138*crLHS587 + crLHS138*crLHS610 - crLHS258*crLHS589 - crLHS277*crLHS575 - crLHS279*crLHS575 + crLHS43*crLHS609 - crLHS611*crLHS65;
const double crLHS613 = DN(2,1)*DN(3,1);
const double crLHS614 = N[2]*N[3]*crLHS488 + crLHS11*crLHS613 + crLHS155*crLHS587 + crLHS155*crLHS610 - crLHS296*crLHS575 - crLHS611*crLHS96;
const double crLHS615 = DN(3,2)*crLHS606;
const double crLHS616 = crLHS109*crLHS609 - crLHS112*crLHS611 + crLHS166*crLHS587 + crLHS166*crLHS610 - crLHS276*crLHS589 - crLHS278*crLHS575 - crLHS281*crLHS575;
const double crLHS617 = N[2]*crLHS342;
const double crLHS618 = crLHS41*crLHS617;
const double crLHS619 = N[2]*crLHS55*rho - crLHS545;
const double crLHS620 = crLHS39*crLHS619;
const double crLHS621 = crLHS52*crLHS620;
const double crLHS622 = crLHS111*crLHS555;
const double crLHS623 = crLHS126*crLHS617;
const double crLHS624 = crLHS342*crLHS565;
const double crLHS625 = crLHS178*crLHS617;
const double crLHS626 = pow(DN(2,2), 2);
const double crLHS627 = DN(2,2)*crLHS11;
const double crLHS628 = DN(3,0)*crLHS627;
const double crLHS629 = crLHS220*crLHS617;
const double crLHS630 = DN(2,2)*N[3];
const double crLHS631 = crLHS342*crLHS582;
const double crLHS632 = crLHS138*crLHS593 + crLHS138*crLHS630 - crLHS341*crLHS589 - crLHS354*crLHS575 - crLHS356*crLHS575 + crLHS45*crLHS609 - crLHS631*crLHS65;
const double crLHS633 = DN(3,1)*crLHS627;
const double crLHS634 = crLHS155*crLHS593 + crLHS155*crLHS630 - crLHS348*crLHS589 - crLHS355*crLHS575 - crLHS357*crLHS575 + crLHS609*crLHS93 - crLHS631*crLHS96;
const double crLHS635 = DN(2,2)*DN(3,2);
const double crLHS636 = N[3]*crLHS180*crLHS55 + crLHS11*crLHS635 - crLHS112*crLHS631 + crLHS166*crLHS593 + crLHS166*crLHS630 - crLHS372*crLHS575;
const double crLHS637 = crLHS174*crLHS39;
const double crLHS638 = gauss_weight*(N[2] + crLHS180*crLHS89 + crLHS406 + crLHS637);
const double crLHS639 = -crLHS401*(crLHS578 + crLHS613 + crLHS635);
const double crLHS640 = -N[3]*bdf0*rho*time_coeff - N[3]*crLHS8 + crLHS217*rho + crLHS218*rho + crLHS219*rho;
const double crLHS641 = N[3]*crLHS13*rho - crLHS640;
const double crLHS642 = crLHS39*crLHS641;
const double crLHS643 = crLHS52*crLHS642;
const double crLHS644 = N[3]*crLHS256;
const double crLHS645 = N[3]*crLHS68;
const double crLHS646 = -crLHS220*crLHS51 + crLHS225;
const double crLHS647 = N[3]*crLHS39;
const double crLHS648 = crLHS41*crLHS647;
const double crLHS649 = crLHS41*crLHS645;
const double crLHS650 = N[3]*crLHS420;
const double crLHS651 = crLHS62*crLHS650;
const double crLHS652 = N[3]*crLHS72;
const double crLHS653 = -crLHS128*crLHS220 + crLHS461;
const double crLHS654 = crLHS126*crLHS647;
const double crLHS655 = crLHS126*crLHS645;
const double crLHS656 = -crLHS180*crLHS220 + crLHS576;
const double crLHS657 = crLHS178*crLHS647;
const double crLHS658 = crLHS178*crLHS645;
const double crLHS659 = pow(DN(3,0), 2);
const double crLHS660 = pow(N[3], 2);
const double crLHS661 = DN(3,0)*N[3];
const double crLHS662 = crLHS660*crLHS8;
const double crLHS663 = crLHS52*crLHS660;
const double crLHS664 = -crLHS220*crLHS222 + crLHS660*crLHS73 + crLHS662;
const double crLHS665 = -DN(3,0)*DN(3,1)*crLHS11;
const double crLHS666 = DN(3,1)*N[3];
const double crLHS667 = crLHS660*crLHS89;
const double crLHS668 = crLHS220*crLHS647;
const double crLHS669 = crLHS663*crLHS68;
const double crLHS670 = crLHS220*crLHS645;
const double crLHS671 = -DN(3,0)*DN(3,2)*crLHS11;
const double crLHS672 = DN(3,2)*N[3];
const double crLHS673 = N[3]*crLHS259;
const double crLHS674 = N[3]*crLHS54*rho - crLHS640;
const double crLHS675 = crLHS39*crLHS674;
const double crLHS676 = crLHS52*crLHS675;
const double crLHS677 = crLHS41*crLHS673;
const double crLHS678 = crLHS650*crLHS95;
const double crLHS679 = crLHS126*crLHS673;
const double crLHS680 = crLHS178*crLHS673;
const double crLHS681 = crLHS259*crLHS663;
const double crLHS682 = crLHS220*crLHS673;
const double crLHS683 = pow(DN(3,1), 2);
const double crLHS684 = -DN(3,1)*DN(3,2)*crLHS11;
const double crLHS685 = N[3]*crLHS342;
const double crLHS686 = crLHS41*crLHS685;
const double crLHS687 = N[3]*crLHS55*rho - crLHS640;
const double crLHS688 = crLHS39*crLHS687;
const double crLHS689 = crLHS52*crLHS688;
const double crLHS690 = crLHS111*crLHS650;
const double crLHS691 = crLHS126*crLHS685;
const double crLHS692 = crLHS178*crLHS685;
const double crLHS693 = crLHS342*crLHS663;
const double crLHS694 = crLHS220*crLHS685;
const double crLHS695 = pow(DN(3,2), 2);
const double crLHS696 = gauss_weight*(N[3] + crLHS216*crLHS39 + crLHS222*crLHS89 + crLHS408);
rLHS(0,0)+=gauss_weight*(DN(0,0)*crLHS0 + DN(0,1)*crLHS2 + DN(0,2)*crLHS4 + crLHS11*crLHS5 + crLHS12*crLHS14 - crLHS15*crLHS40 - crLHS40*crLHS42 + crLHS48*crLHS49*crLHS50 - crLHS51*crLHS53 - crLHS56*crLHS59 - crLHS60*crLHS66 - crLHS62*crLHS70 - crLHS71*crLHS72 + crLHS74);
rLHS(0,1)+=gauss_weight*(2.0*DN(0,0)*N[0]*crLHS38*crLHS94*rho + DN(0,0)*crLHS75 + DN(0,1)*crLHS77 + DN(0,2)*crLHS80 + crLHS12*crLHS81*rho - crLHS70*crLHS95 - crLHS82 - crLHS83*crLHS84 - crLHS85*crLHS87 - crLHS88*crLHS90 - crLHS88*crLHS92 - crLHS96*crLHS97 - crLHS96*crLHS98);
rLHS(0,2)+=gauss_weight*(2.0*DN(0,0)*N[0]*crLHS110*crLHS38*rho + DN(0,0)*crLHS99 + DN(0,1)*crLHS101 + DN(0,2)*crLHS103 + crLHS104*crLHS12*rho - crLHS105 - crLHS106*crLHS84 - crLHS107*crLHS87 - crLHS108*crLHS90 - crLHS108*crLHS92 - crLHS111*crLHS70 - crLHS112*crLHS97 - crLHS112*crLHS98);
rLHS(0,3)+=gauss_weight*(DN(0,0)*crLHS40 + crLHS107*crLHS114 + crLHS107*crLHS116 + crLHS113*crLHS85 + crLHS115*crLHS85 + crLHS49 + crLHS59*crLHS62);
rLHS(0,4)+=gauss_weight*(DN(0,0)*crLHS117 + DN(0,1)*crLHS119 + DN(0,2)*crLHS121 - crLHS122*crLHS40 - crLHS123*crLHS129 - crLHS127*crLHS40 - crLHS128*crLHS53 - crLHS130*crLHS65 + crLHS134 + crLHS143);
rLHS(0,5)+=gauss_weight*(DN(0,0)*crLHS144 + DN(0,1)*crLHS146 + DN(0,2)*crLHS149 - crLHS130*crLHS96 + crLHS151 - crLHS152*crLHS88 - crLHS153*crLHS87 + crLHS158);
rLHS(0,6)+=gauss_weight*(DN(0,0)*crLHS159 + DN(0,1)*crLHS161 + DN(0,2)*crLHS163 - crLHS108*crLHS152 - crLHS112*crLHS130 + crLHS164 - crLHS165*crLHS87 + crLHS167);
rLHS(0,7)+=gauss_weight*(DN(1,0)*crLHS40 + crLHS113*crLHS153 + crLHS114*crLHS165 + crLHS115*crLHS153 + crLHS116*crLHS165 + crLHS123*crLHS168 + crLHS137);
rLHS(0,8)+=gauss_weight*(DN(0,0)*crLHS169 + DN(0,1)*crLHS171 + DN(0,2)*crLHS173 - crLHS129*crLHS175 - crLHS174*crLHS40 - crLHS179*crLHS40 - crLHS180*crLHS53 - crLHS181*crLHS65 + crLHS184 + crLHS190);
rLHS(0,9)+=gauss_weight*(DN(0,0)*crLHS191 + DN(0,1)*crLHS193 + DN(0,2)*crLHS196 - crLHS181*crLHS96 + crLHS197 - crLHS198*crLHS88 - crLHS199*crLHS87 + crLHS202);
rLHS(0,10)+=gauss_weight*(DN(0,0)*crLHS203 + DN(0,1)*crLHS205 + DN(0,2)*crLHS207 - crLHS108*crLHS198 - crLHS112*crLHS181 + crLHS208 - crLHS209*crLHS87 + crLHS210);
rLHS(0,11)+=gauss_weight*(DN(2,0)*crLHS40 + crLHS113*crLHS199 + crLHS114*crLHS209 + crLHS115*crLHS199 + crLHS116*crLHS209 + crLHS168*crLHS175 + crLHS186);
rLHS(0,12)+=gauss_weight*(DN(0,0)*crLHS211 + DN(0,1)*crLHS213 + DN(0,2)*crLHS215 - crLHS129*crLHS217 - crLHS216*crLHS40 - crLHS221*crLHS40 - crLHS222*crLHS53 - crLHS223*crLHS65 + crLHS226 + crLHS232);
rLHS(0,13)+=gauss_weight*(DN(0,0)*crLHS233 + DN(0,1)*crLHS235 + DN(0,2)*crLHS238 - crLHS223*crLHS96 + crLHS239 - crLHS240*crLHS88 - crLHS241*crLHS87 + crLHS244);
rLHS(0,14)+=gauss_weight*(DN(0,0)*crLHS245 + DN(0,1)*crLHS247 + DN(0,2)*crLHS249 - crLHS108*crLHS240 - crLHS112*crLHS223 + crLHS250 - crLHS251*crLHS87 + crLHS252);
rLHS(0,15)+=gauss_weight*(DN(3,0)*crLHS40 + crLHS113*crLHS241 + crLHS114*crLHS251 + crLHS115*crLHS241 + crLHS116*crLHS251 + crLHS168*crLHS217 + crLHS228);
rLHS(1,0)+=gauss_weight*(DN(0,0)*crLHS2 + 2.0*DN(0,1)*N[0]*crLHS38*crLHS47*rho + DN(0,1)*crLHS253 + DN(0,2)*crLHS254 + crLHS12*crLHS43*rho - crLHS255*crLHS43 - crLHS257*crLHS49 - crLHS258*crLHS90 - crLHS258*crLHS92 - crLHS261*crLHS62 - crLHS262*crLHS65 - crLHS263*crLHS66 - crLHS82);
rLHS(1,1)+=gauss_weight*(DN(0,0)*crLHS77 + DN(0,1)*crLHS264 + DN(0,2)*crLHS266 + crLHS11*crLHS267 - crLHS129*crLHS27 - crLHS15*crLHS269 - crLHS261*crLHS95 - crLHS262*crLHS96 + crLHS268*crLHS54 - crLHS269*crLHS42 - crLHS270*crLHS51 - crLHS271*crLHS96 + crLHS50*crLHS85*crLHS94*rho + crLHS74);
rLHS(1,2)+=gauss_weight*(DN(0,0)*crLHS101 + 2.0*DN(0,1)*N[0]*crLHS110*crLHS38*rho + DN(0,1)*crLHS272 + DN(0,2)*crLHS274 - crLHS107*crLHS257 + crLHS109*crLHS12*rho - crLHS109*crLHS255 - crLHS111*crLHS261 - crLHS112*crLHS262 - crLHS112*crLHS271 - crLHS275 - crLHS276*crLHS90 - crLHS276*crLHS92);
rLHS(1,3)+=gauss_weight*(DN(0,1)*crLHS269 + crLHS107*crLHS278 + crLHS107*crLHS281 + crLHS27*crLHS280 + crLHS277*crLHS49 + crLHS279*crLHS49 + crLHS85);
rLHS(1,4)+=gauss_weight*(DN(0,0)*crLHS119 + DN(0,1)*crLHS282 + DN(0,2)*crLHS283 - crLHS139*crLHS257 - crLHS152*crLHS258 + crLHS285 - crLHS286*crLHS65 + crLHS290);
rLHS(1,5)+=gauss_weight*(DN(0,0)*crLHS146 + DN(0,1)*crLHS291 + DN(0,2)*crLHS293 - crLHS122*crLHS269 - crLHS124*crLHS129 - crLHS127*crLHS269 - crLHS128*crLHS270 + crLHS134 - crLHS286*crLHS96 + crLHS297);
rLHS(1,6)+=gauss_weight*(DN(0,0)*crLHS161 + DN(0,1)*crLHS298 + DN(0,2)*crLHS300 - crLHS112*crLHS286 - crLHS152*crLHS276 - crLHS165*crLHS257 + crLHS301 + crLHS302);
rLHS(1,7)+=gauss_weight*(DN(1,1)*crLHS269 + crLHS124*crLHS280 + crLHS139*crLHS277 + crLHS139*crLHS279 + crLHS165*crLHS278 + crLHS165*crLHS281 + crLHS288);
rLHS(1,8)+=gauss_weight*(DN(0,0)*crLHS171 + DN(0,1)*crLHS303 + DN(0,2)*crLHS304 - crLHS187*crLHS257 - crLHS198*crLHS258 + crLHS305 - crLHS306*crLHS65 + crLHS310);
rLHS(1,9)+=gauss_weight*(DN(0,0)*crLHS193 + DN(0,1)*crLHS311 + DN(0,2)*crLHS313 - crLHS129*crLHS176 - crLHS174*crLHS269 - crLHS179*crLHS269 - crLHS180*crLHS270 + crLHS184 - crLHS306*crLHS96 + crLHS315);
rLHS(1,10)+=gauss_weight*(DN(0,0)*crLHS205 + DN(0,1)*crLHS316 + DN(0,2)*crLHS318 - crLHS112*crLHS306 - crLHS198*crLHS276 - crLHS209*crLHS257 + crLHS319 + crLHS320);
rLHS(1,11)+=gauss_weight*(DN(2,1)*crLHS269 + crLHS176*crLHS280 + crLHS187*crLHS277 + crLHS187*crLHS279 + crLHS209*crLHS278 + crLHS209*crLHS281 + crLHS308);
rLHS(1,12)+=gauss_weight*(DN(0,0)*crLHS213 + DN(0,1)*crLHS321 + DN(0,2)*crLHS322 - crLHS229*crLHS257 - crLHS240*crLHS258 + crLHS323 - crLHS324*crLHS65 + crLHS328);
rLHS(1,13)+=gauss_weight*(DN(0,0)*crLHS235 + DN(0,1)*crLHS329 + DN(0,2)*crLHS331 - crLHS129*crLHS218 - crLHS216*crLHS269 - crLHS221*crLHS269 - crLHS222*crLHS270 + crLHS226 - crLHS324*crLHS96 + crLHS333);
rLHS(1,14)+=gauss_weight*(DN(0,0)*crLHS247 + DN(0,1)*crLHS334 + DN(0,2)*crLHS336 - crLHS112*crLHS324 - crLHS240*crLHS276 - crLHS251*crLHS257 + crLHS337 + crLHS338);
rLHS(1,15)+=gauss_weight*(DN(3,1)*crLHS269 + crLHS218*crLHS280 + crLHS229*crLHS277 + crLHS229*crLHS279 + crLHS251*crLHS278 + crLHS251*crLHS281 + crLHS326);
rLHS(2,0)+=gauss_weight*(DN(0,0)*crLHS4 + DN(0,1)*crLHS254 + 2.0*DN(0,2)*N[0]*crLHS38*crLHS47*rho + DN(0,2)*crLHS339 - crLHS105 + crLHS12*crLHS45*rho - crLHS255*crLHS45 - crLHS340*crLHS49 - crLHS341*crLHS90 - crLHS341*crLHS92 - crLHS344*crLHS62 - crLHS345*crLHS65 - crLHS346*crLHS66);
rLHS(2,1)+=gauss_weight*(DN(0,0)*crLHS80 + DN(0,1)*crLHS266 + 2.0*DN(0,2)*N[0]*crLHS38*crLHS94*rho + DN(0,2)*crLHS347 + crLHS12*crLHS93*rho - crLHS255*crLHS93 - crLHS275 - crLHS340*crLHS85 - crLHS344*crLHS95 - crLHS345*crLHS96 - crLHS348*crLHS90 - crLHS348*crLHS92 - crLHS349*crLHS96);
rLHS(2,2)+=gauss_weight*(DN(0,0)*crLHS103 + DN(0,1)*crLHS274 + DN(0,2)*crLHS350 + crLHS107*crLHS110*crLHS50*rho + crLHS11*crLHS351 - crLHS111*crLHS344 - crLHS112*crLHS345 - crLHS112*crLHS349 - crLHS129*crLHS33 - crLHS15*crLHS352 + crLHS268*crLHS55 - crLHS352*crLHS42 - crLHS353*crLHS51 + crLHS74);
rLHS(2,3)+=gauss_weight*(DN(0,2)*crLHS352 + crLHS107 + crLHS33*crLHS358 + crLHS354*crLHS49 + crLHS355*crLHS85 + crLHS356*crLHS49 + crLHS357*crLHS85);
rLHS(2,4)+=gauss_weight*(DN(0,0)*crLHS121 + DN(0,1)*crLHS283 + DN(0,2)*crLHS359 - crLHS139*crLHS340 - crLHS152*crLHS341 + crLHS361 - crLHS362*crLHS65 + crLHS365);
rLHS(2,5)+=gauss_weight*(DN(0,0)*crLHS149 + DN(0,1)*crLHS293 + DN(0,2)*crLHS366 - crLHS152*crLHS348 - crLHS153*crLHS340 - crLHS362*crLHS96 + crLHS367 + crLHS368);
rLHS(2,6)+=gauss_weight*(DN(0,0)*crLHS163 + DN(0,1)*crLHS300 + DN(0,2)*crLHS369 - crLHS112*crLHS362 - crLHS122*crLHS352 - crLHS125*crLHS129 - crLHS127*crLHS352 - crLHS128*crLHS353 + crLHS134 + crLHS373);
rLHS(2,7)+=gauss_weight*(DN(1,2)*crLHS352 + crLHS125*crLHS358 + crLHS139*crLHS354 + crLHS139*crLHS356 + crLHS153*crLHS355 + crLHS153*crLHS357 + crLHS363);
rLHS(2,8)+=gauss_weight*(DN(0,0)*crLHS173 + DN(0,1)*crLHS304 + DN(0,2)*crLHS374 - crLHS187*crLHS340 - crLHS198*crLHS341 + crLHS375 - crLHS376*crLHS65 + crLHS379);
rLHS(2,9)+=gauss_weight*(DN(0,0)*crLHS196 + DN(0,1)*crLHS313 + DN(0,2)*crLHS380 - crLHS198*crLHS348 - crLHS199*crLHS340 - crLHS376*crLHS96 + crLHS381 + crLHS382);
rLHS(2,10)+=gauss_weight*(DN(0,0)*crLHS207 + DN(0,1)*crLHS318 + DN(0,2)*crLHS383 - crLHS112*crLHS376 - crLHS129*crLHS177 - crLHS174*crLHS352 - crLHS179*crLHS352 - crLHS180*crLHS353 + crLHS184 + crLHS385);
rLHS(2,11)+=gauss_weight*(DN(2,2)*crLHS352 + crLHS177*crLHS358 + crLHS187*crLHS354 + crLHS187*crLHS356 + crLHS199*crLHS355 + crLHS199*crLHS357 + crLHS377);
rLHS(2,12)+=gauss_weight*(DN(0,0)*crLHS215 + DN(0,1)*crLHS322 + DN(0,2)*crLHS386 - crLHS229*crLHS340 - crLHS240*crLHS341 + crLHS387 - crLHS388*crLHS65 + crLHS391);
rLHS(2,13)+=gauss_weight*(DN(0,0)*crLHS238 + DN(0,1)*crLHS331 + DN(0,2)*crLHS392 - crLHS240*crLHS348 - crLHS241*crLHS340 - crLHS388*crLHS96 + crLHS393 + crLHS394);
rLHS(2,14)+=gauss_weight*(DN(0,0)*crLHS249 + DN(0,1)*crLHS336 + DN(0,2)*crLHS395 - crLHS112*crLHS388 - crLHS129*crLHS219 - crLHS216*crLHS352 - crLHS221*crLHS352 - crLHS222*crLHS353 + crLHS226 + crLHS397);
rLHS(2,15)+=gauss_weight*(DN(3,2)*crLHS352 + crLHS219*crLHS358 + crLHS229*crLHS354 + crLHS229*crLHS356 + crLHS241*crLHS355 + crLHS241*crLHS357 + crLHS389);
rLHS(3,0)+=DN(0,0)*crLHS400;
rLHS(3,1)+=DN(0,1)*crLHS400;
rLHS(3,2)+=DN(0,2)*crLHS400;
rLHS(3,3)+=-crLHS401*(crLHS267 + crLHS351 + crLHS5);
rLHS(3,4)+=gauss_weight*(DN(0,0)*crLHS404 + crLHS137*crLHS402 + crLHS137*crLHS403 + crLHS139);
rLHS(3,5)+=gauss_weight*(DN(0,1)*crLHS404 + crLHS153 + crLHS288*crLHS402 + crLHS288*crLHS403);
rLHS(3,6)+=gauss_weight*(DN(0,2)*crLHS404 + crLHS165 + crLHS363*crLHS402 + crLHS363*crLHS403);
rLHS(3,7)+=crLHS405;
rLHS(3,8)+=gauss_weight*(DN(0,0)*crLHS406 + crLHS186*crLHS402 + crLHS186*crLHS403 + crLHS187);
rLHS(3,9)+=gauss_weight*(DN(0,1)*crLHS406 + crLHS199 + crLHS308*crLHS402 + crLHS308*crLHS403);
rLHS(3,10)+=gauss_weight*(DN(0,2)*crLHS406 + crLHS209 + crLHS377*crLHS402 + crLHS377*crLHS403);
rLHS(3,11)+=crLHS407;
rLHS(3,12)+=gauss_weight*(DN(0,0)*crLHS408 + crLHS228*crLHS402 + crLHS228*crLHS403 + crLHS229);
rLHS(3,13)+=gauss_weight*(DN(0,1)*crLHS408 + crLHS241 + crLHS326*crLHS402 + crLHS326*crLHS403);
rLHS(3,14)+=gauss_weight*(DN(0,2)*crLHS408 + crLHS251 + crLHS389*crLHS402 + crLHS389*crLHS403);
rLHS(3,15)+=crLHS409;
rLHS(4,0)+=gauss_weight*(DN(1,0)*crLHS0 + DN(1,1)*crLHS2 + DN(1,2)*crLHS4 + crLHS143 - crLHS21*crLHS414 - crLHS398*crLHS411 - crLHS399*crLHS411 - crLHS413*crLHS51 - crLHS415*crLHS66 + crLHS416);
rLHS(4,1)+=gauss_weight*(DN(1,0)*crLHS75 + DN(1,1)*crLHS77 + DN(1,2)*crLHS80 + crLHS158 + crLHS285 - crLHS288*crLHS87 - crLHS418*crLHS88 - crLHS419*crLHS96);
rLHS(4,2)+=gauss_weight*(DN(1,0)*crLHS99 + DN(1,1)*crLHS101 + DN(1,2)*crLHS103 - crLHS108*crLHS418 - crLHS112*crLHS419 + crLHS167 + crLHS361 - crLHS363*crLHS87);
rLHS(4,3)+=gauss_weight*(DN(0,0)*crLHS412 + crLHS113*crLHS288 + crLHS114*crLHS363 + crLHS115*crLHS288 + crLHS116*crLHS363 + crLHS139 + crLHS21*crLHS422);
rLHS(4,4)+=gauss_weight*(DN(1,0)*crLHS117 + DN(1,1)*crLHS119 + DN(1,2)*crLHS121 + crLHS11*crLHS423 - crLHS122*crLHS412 - crLHS123*crLHS414 - crLHS126*crLHS426 - crLHS127*crLHS412 - crLHS128*crLHS413 + crLHS14*crLHS424 - crLHS140*crLHS427 + crLHS425*crLHS48*crLHS50 - crLHS428*crLHS72 + crLHS429);
rLHS(4,5)+=gauss_weight*(2.0*DN(1,0)*N[1]*crLHS38*crLHS94*rho + DN(1,0)*crLHS144 + DN(1,1)*crLHS146 + DN(1,2)*crLHS149 - crLHS113*crLHS427 - crLHS115*crLHS427 + crLHS424*crLHS81*rho - crLHS430 - crLHS431*crLHS87 - crLHS432*crLHS88 - crLHS433*crLHS88 - crLHS434*crLHS96 - crLHS435*crLHS96);
rLHS(4,6)+=gauss_weight*(2.0*DN(1,0)*N[1]*crLHS110*crLHS38*rho + DN(1,0)*crLHS159 + DN(1,1)*crLHS161 + DN(1,2)*crLHS163 + crLHS104*crLHS424*rho - crLHS108*crLHS432 - crLHS108*crLHS433 - crLHS112*crLHS434 - crLHS112*crLHS435 - crLHS114*crLHS427 - crLHS116*crLHS427 - crLHS436 - crLHS437*crLHS87);
rLHS(4,7)+=gauss_weight*(DN(1,0)*crLHS412 + crLHS113*crLHS431 + crLHS114*crLHS437 + crLHS115*crLHS431 + crLHS116*crLHS437 + crLHS123*crLHS422 + crLHS425);
rLHS(4,8)+=gauss_weight*(DN(1,0)*crLHS169 + DN(1,1)*crLHS171 + DN(1,2)*crLHS173 - crLHS174*crLHS412 - crLHS175*crLHS414 - crLHS178*crLHS426 - crLHS179*crLHS412 - crLHS180*crLHS413 + crLHS441 + crLHS448);
rLHS(4,9)+=gauss_weight*(DN(1,0)*crLHS191 + DN(1,1)*crLHS193 + DN(1,2)*crLHS196 + crLHS450 - crLHS451*crLHS88 - crLHS452*crLHS87 - crLHS453*crLHS96 + crLHS456);
rLHS(4,10)+=gauss_weight*(DN(1,0)*crLHS203 + DN(1,1)*crLHS205 + DN(1,2)*crLHS207 - crLHS108*crLHS451 - crLHS112*crLHS453 + crLHS457 - crLHS458*crLHS87 + crLHS459);
rLHS(4,11)+=gauss_weight*(DN(2,0)*crLHS412 + crLHS113*crLHS452 + crLHS114*crLHS458 + crLHS115*crLHS452 + crLHS116*crLHS458 + crLHS175*crLHS422 + crLHS444);
rLHS(4,12)+=gauss_weight*(DN(1,0)*crLHS211 + DN(1,1)*crLHS213 + DN(1,2)*crLHS215 - crLHS216*crLHS412 - crLHS217*crLHS414 - crLHS220*crLHS426 - crLHS221*crLHS412 - crLHS222*crLHS413 + crLHS462 + crLHS468);
rLHS(4,13)+=gauss_weight*(DN(1,0)*crLHS233 + DN(1,1)*crLHS235 + DN(1,2)*crLHS238 + crLHS469 - crLHS470*crLHS88 - crLHS471*crLHS87 - crLHS472*crLHS96 + crLHS475);
rLHS(4,14)+=gauss_weight*(DN(1,0)*crLHS245 + DN(1,1)*crLHS247 + DN(1,2)*crLHS249 - crLHS108*crLHS470 - crLHS112*crLHS472 + crLHS476 - crLHS477*crLHS87 + crLHS478);
rLHS(4,15)+=gauss_weight*(DN(3,0)*crLHS412 + crLHS113*crLHS471 + crLHS114*crLHS477 + crLHS115*crLHS471 + crLHS116*crLHS477 + crLHS217*crLHS422 + crLHS464);
rLHS(5,0)+=gauss_weight*(DN(1,0)*crLHS2 + DN(1,1)*crLHS253 + DN(1,2)*crLHS254 - crLHS137*crLHS257 + crLHS151 - crLHS258*crLHS418 + crLHS290 - crLHS479*crLHS66);
rLHS(5,1)+=gauss_weight*(DN(1,0)*crLHS77 + DN(1,1)*crLHS264 + DN(1,2)*crLHS266 - crLHS27*crLHS414 + crLHS297 - crLHS398*crLHS480 - crLHS399*crLHS480 + crLHS416 - crLHS482*crLHS51 - crLHS483*crLHS96);
rLHS(5,2)+=gauss_weight*(DN(1,0)*crLHS101 + DN(1,1)*crLHS272 + DN(1,2)*crLHS274 - crLHS112*crLHS483 - crLHS257*crLHS363 - crLHS276*crLHS418 + crLHS302 + crLHS367);
rLHS(5,3)+=gauss_weight*(DN(0,1)*crLHS481 + crLHS137*crLHS277 + crLHS137*crLHS279 + crLHS153 + crLHS27*crLHS484 + crLHS278*crLHS363 + crLHS281*crLHS363);
rLHS(5,4)+=gauss_weight*(DN(1,0)*crLHS119 + 2.0*DN(1,1)*N[1]*crLHS38*crLHS47*rho + DN(1,1)*crLHS282 + DN(1,2)*crLHS283 - crLHS257*crLHS425 - crLHS258*crLHS432 - crLHS258*crLHS433 - crLHS277*crLHS427 - crLHS279*crLHS427 + crLHS424*crLHS43*rho - crLHS430 - crLHS485*crLHS65 - crLHS486*crLHS65);
rLHS(5,5)+=gauss_weight*(DN(1,0)*crLHS146 + DN(1,1)*crLHS291 + DN(1,2)*crLHS293 + crLHS11*crLHS487 - crLHS122*crLHS481 - crLHS124*crLHS414 - crLHS127*crLHS481 - crLHS128*crLHS482 - crLHS296*crLHS427 + crLHS424*crLHS488 + crLHS429 + crLHS431*crLHS50*crLHS94*rho - crLHS485*crLHS96 - crLHS486*crLHS96);
rLHS(5,6)+=gauss_weight*(DN(1,0)*crLHS161 + 2.0*DN(1,1)*N[1]*crLHS110*crLHS38*rho + DN(1,1)*crLHS298 + DN(1,2)*crLHS300 + crLHS109*crLHS424*rho - crLHS112*crLHS485 - crLHS112*crLHS486 - crLHS257*crLHS437 - crLHS276*crLHS432 - crLHS276*crLHS433 - crLHS278*crLHS427 - crLHS281*crLHS427 - crLHS489);
rLHS(5,7)+=gauss_weight*(DN(1,1)*crLHS481 + crLHS124*crLHS484 + crLHS277*crLHS425 + crLHS278*crLHS437 + crLHS279*crLHS425 + crLHS281*crLHS437 + crLHS431);
rLHS(5,8)+=gauss_weight*(DN(1,0)*crLHS171 + DN(1,1)*crLHS303 + DN(1,2)*crLHS304 - crLHS257*crLHS445 - crLHS258*crLHS451 + crLHS491 - crLHS492*crLHS65 + crLHS496);
rLHS(5,9)+=gauss_weight*(DN(1,0)*crLHS193 + DN(1,1)*crLHS311 + DN(1,2)*crLHS313 - crLHS174*crLHS481 - crLHS176*crLHS414 - crLHS179*crLHS481 - crLHS180*crLHS482 + crLHS441 - crLHS492*crLHS96 + crLHS499);
rLHS(5,10)+=gauss_weight*(DN(1,0)*crLHS205 + DN(1,1)*crLHS316 + DN(1,2)*crLHS318 - crLHS112*crLHS492 - crLHS257*crLHS458 - crLHS276*crLHS451 + crLHS500 + crLHS501);
rLHS(5,11)+=gauss_weight*(DN(2,1)*crLHS481 + crLHS176*crLHS484 + crLHS277*crLHS445 + crLHS278*crLHS458 + crLHS279*crLHS445 + crLHS281*crLHS458 + crLHS494);
rLHS(5,12)+=gauss_weight*(DN(1,0)*crLHS213 + DN(1,1)*crLHS321 + DN(1,2)*crLHS322 - crLHS257*crLHS465 - crLHS258*crLHS470 + crLHS502 - crLHS503*crLHS65 + crLHS507);
rLHS(5,13)+=gauss_weight*(DN(1,0)*crLHS235 + DN(1,1)*crLHS329 + DN(1,2)*crLHS331 - crLHS216*crLHS481 - crLHS218*crLHS414 - crLHS221*crLHS481 - crLHS222*crLHS482 + crLHS462 - crLHS503*crLHS96 + crLHS509);
rLHS(5,14)+=gauss_weight*(DN(1,0)*crLHS247 + DN(1,1)*crLHS334 + DN(1,2)*crLHS336 - crLHS112*crLHS503 - crLHS257*crLHS477 - crLHS276*crLHS470 + crLHS510 + crLHS511);
rLHS(5,15)+=gauss_weight*(DN(3,1)*crLHS481 + crLHS218*crLHS484 + crLHS277*crLHS465 + crLHS278*crLHS477 + crLHS279*crLHS465 + crLHS281*crLHS477 + crLHS505);
rLHS(6,0)+=gauss_weight*(DN(1,0)*crLHS4 + DN(1,1)*crLHS254 + DN(1,2)*crLHS339 - crLHS137*crLHS340 + crLHS164 - crLHS341*crLHS418 + crLHS365 - crLHS512*crLHS66);
rLHS(6,1)+=gauss_weight*(DN(1,0)*crLHS80 + DN(1,1)*crLHS266 + DN(1,2)*crLHS347 - crLHS288*crLHS340 + crLHS301 - crLHS348*crLHS418 + crLHS368 - crLHS513*crLHS96);
rLHS(6,2)+=gauss_weight*(DN(1,0)*crLHS103 + DN(1,1)*crLHS274 + DN(1,2)*crLHS350 - crLHS112*crLHS513 - crLHS33*crLHS414 + crLHS373 - crLHS398*crLHS514 - crLHS399*crLHS514 + crLHS416 - crLHS51*crLHS516);
rLHS(6,3)+=gauss_weight*(DN(0,2)*crLHS515 + crLHS137*crLHS354 + crLHS137*crLHS356 + crLHS165 + crLHS288*crLHS355 + crLHS288*crLHS357 + crLHS33*crLHS517);
rLHS(6,4)+=gauss_weight*(DN(1,0)*crLHS121 + DN(1,1)*crLHS283 + 2.0*DN(1,2)*N[1]*crLHS38*crLHS47*rho + DN(1,2)*crLHS359 - crLHS340*crLHS425 - crLHS341*crLHS432 - crLHS341*crLHS433 - crLHS354*crLHS427 - crLHS356*crLHS427 + crLHS424*crLHS45*rho - crLHS436 - crLHS518*crLHS65 - crLHS519*crLHS65);
rLHS(6,5)+=gauss_weight*(DN(1,0)*crLHS149 + DN(1,1)*crLHS293 + 2.0*DN(1,2)*N[1]*crLHS38*crLHS94*rho + DN(1,2)*crLHS366 - crLHS340*crLHS431 - crLHS348*crLHS432 - crLHS348*crLHS433 - crLHS355*crLHS427 - crLHS357*crLHS427 + crLHS424*crLHS93*rho - crLHS489 - crLHS518*crLHS96 - crLHS519*crLHS96);
rLHS(6,6)+=gauss_weight*(DN(1,0)*crLHS163 + DN(1,1)*crLHS300 + DN(1,2)*crLHS369 + crLHS11*crLHS520 + crLHS110*crLHS437*crLHS50*rho - crLHS112*crLHS518 - crLHS112*crLHS519 - crLHS122*crLHS515 - crLHS125*crLHS414 - crLHS127*crLHS515 - crLHS128*crLHS516 - crLHS372*crLHS427 + crLHS424*crLHS55*rho + crLHS429);
rLHS(6,7)+=gauss_weight*(DN(1,2)*crLHS515 + crLHS125*crLHS517 + crLHS354*crLHS425 + crLHS355*crLHS431 + crLHS356*crLHS425 + crLHS357*crLHS431 + crLHS437);
rLHS(6,8)+=gauss_weight*(DN(1,0)*crLHS173 + DN(1,1)*crLHS304 + DN(1,2)*crLHS374 - crLHS340*crLHS445 - crLHS341*crLHS451 + crLHS522 - crLHS523*crLHS65 + crLHS526);
rLHS(6,9)+=gauss_weight*(DN(1,0)*crLHS196 + DN(1,1)*crLHS313 + DN(1,2)*crLHS380 - crLHS340*crLHS452 - crLHS348*crLHS451 - crLHS523*crLHS96 + crLHS527 + crLHS528);
rLHS(6,10)+=gauss_weight*(DN(1,0)*crLHS207 + DN(1,1)*crLHS318 + DN(1,2)*crLHS383 - crLHS112*crLHS523 - crLHS174*crLHS515 - crLHS177*crLHS414 - crLHS179*crLHS515 - crLHS180*crLHS516 + crLHS441 + crLHS531);
rLHS(6,11)+=gauss_weight*(DN(2,2)*crLHS515 + crLHS177*crLHS517 + crLHS354*crLHS445 + crLHS355*crLHS452 + crLHS356*crLHS445 + crLHS357*crLHS452 + crLHS524);
rLHS(6,12)+=gauss_weight*(DN(1,0)*crLHS215 + DN(1,1)*crLHS322 + DN(1,2)*crLHS386 - crLHS340*crLHS465 - crLHS341*crLHS470 + crLHS532 - crLHS533*crLHS65 + crLHS536);
rLHS(6,13)+=gauss_weight*(DN(1,0)*crLHS238 + DN(1,1)*crLHS331 + DN(1,2)*crLHS392 - crLHS340*crLHS471 - crLHS348*crLHS470 - crLHS533*crLHS96 + crLHS537 + crLHS538);
rLHS(6,14)+=gauss_weight*(DN(1,0)*crLHS249 + DN(1,1)*crLHS336 + DN(1,2)*crLHS395 - crLHS112*crLHS533 - crLHS216*crLHS515 - crLHS219*crLHS414 - crLHS221*crLHS515 - crLHS222*crLHS516 + crLHS462 + crLHS540);
rLHS(6,15)+=gauss_weight*(DN(3,2)*crLHS515 + crLHS219*crLHS517 + crLHS354*crLHS465 + crLHS355*crLHS471 + crLHS356*crLHS465 + crLHS357*crLHS471 + crLHS534);
rLHS(7,0)+=gauss_weight*(DN(1,0)*crLHS398 + DN(1,0)*crLHS399 + crLHS137 + crLHS139*crLHS403);
rLHS(7,1)+=gauss_weight*(DN(1,1)*crLHS398 + DN(1,1)*crLHS399 + crLHS153*crLHS403 + crLHS288);
rLHS(7,2)+=gauss_weight*(DN(1,2)*crLHS398 + DN(1,2)*crLHS399 + crLHS165*crLHS403 + crLHS363);
rLHS(7,3)+=crLHS405;
rLHS(7,4)+=DN(1,0)*crLHS542;
rLHS(7,5)+=DN(1,1)*crLHS542;
rLHS(7,6)+=DN(1,2)*crLHS542;
rLHS(7,7)+=-crLHS401*(crLHS423 + crLHS487 + crLHS520);
rLHS(7,8)+=gauss_weight*(DN(1,0)*crLHS406 + crLHS402*crLHS444 + crLHS403*crLHS444 + crLHS445);
rLHS(7,9)+=gauss_weight*(DN(1,1)*crLHS406 + crLHS402*crLHS494 + crLHS403*crLHS494 + crLHS452);
rLHS(7,10)+=gauss_weight*(DN(1,2)*crLHS406 + crLHS402*crLHS524 + crLHS403*crLHS524 + crLHS458);
rLHS(7,11)+=crLHS543;
rLHS(7,12)+=gauss_weight*(DN(1,0)*crLHS408 + crLHS402*crLHS464 + crLHS403*crLHS464 + crLHS465);
rLHS(7,13)+=gauss_weight*(DN(1,1)*crLHS408 + crLHS402*crLHS505 + crLHS403*crLHS505 + crLHS471);
rLHS(7,14)+=gauss_weight*(DN(1,2)*crLHS408 + crLHS402*crLHS534 + crLHS403*crLHS534 + crLHS477);
rLHS(7,15)+=crLHS544;
rLHS(8,0)+=gauss_weight*(DN(2,0)*crLHS0 + DN(2,1)*crLHS2 + DN(2,2)*crLHS4 + crLHS190 - crLHS21*crLHS549 - crLHS398*crLHS546 - crLHS399*crLHS546 - crLHS51*crLHS548 - crLHS550*crLHS66 + crLHS551);
rLHS(8,1)+=gauss_weight*(DN(2,0)*crLHS75 + DN(2,1)*crLHS77 + DN(2,2)*crLHS80 + crLHS202 + crLHS305 - crLHS308*crLHS87 - crLHS553*crLHS88 - crLHS554*crLHS96);
rLHS(8,2)+=gauss_weight*(DN(2,0)*crLHS99 + DN(2,1)*crLHS101 + DN(2,2)*crLHS103 - crLHS108*crLHS553 - crLHS112*crLHS554 + crLHS210 + crLHS375 - crLHS377*crLHS87);
rLHS(8,3)+=gauss_weight*(DN(0,0)*crLHS547 + crLHS113*crLHS308 + crLHS114*crLHS377 + crLHS115*crLHS308 + crLHS116*crLHS377 + crLHS187 + crLHS21*crLHS556);
rLHS(8,4)+=gauss_weight*(DN(2,0)*crLHS117 + DN(2,1)*crLHS119 + DN(2,2)*crLHS121 - crLHS123*crLHS549 - crLHS126*crLHS557 - crLHS128*crLHS548 - crLHS404*crLHS546 + crLHS448 - crLHS541*crLHS546 + crLHS558);
rLHS(8,5)+=gauss_weight*(DN(2,0)*crLHS144 + DN(2,1)*crLHS146 + DN(2,2)*crLHS149 + crLHS456 + crLHS491 - crLHS494*crLHS87 - crLHS559*crLHS88 - crLHS560*crLHS96);
rLHS(8,6)+=gauss_weight*(DN(2,0)*crLHS159 + DN(2,1)*crLHS161 + DN(2,2)*crLHS163 - crLHS108*crLHS559 - crLHS112*crLHS560 + crLHS459 + crLHS522 - crLHS524*crLHS87);
rLHS(8,7)+=gauss_weight*(DN(1,0)*crLHS547 + crLHS113*crLHS494 + crLHS114*crLHS524 + crLHS115*crLHS494 + crLHS116*crLHS524 + crLHS123*crLHS556 + crLHS445);
rLHS(8,8)+=gauss_weight*(DN(2,0)*crLHS169 + DN(2,1)*crLHS171 + DN(2,2)*crLHS173 + crLHS11*crLHS561 + crLHS14*crLHS562 - crLHS140*crLHS564 - crLHS174*crLHS547 - crLHS175*crLHS549 - crLHS178*crLHS557 - crLHS179*crLHS547 - crLHS180*crLHS548 + crLHS48*crLHS50*crLHS563 - crLHS565*crLHS72 + crLHS566);
rLHS(8,9)+=gauss_weight*(2.0*DN(2,0)*N[2]*crLHS38*crLHS94*rho + DN(2,0)*crLHS191 + DN(2,1)*crLHS193 + DN(2,2)*crLHS196 - crLHS113*crLHS564 - crLHS115*crLHS564 + crLHS562*crLHS81*rho - crLHS567 - crLHS568*crLHS87 - crLHS569*crLHS88 - crLHS570*crLHS88 - crLHS571*crLHS96 - crLHS572*crLHS96);
rLHS(8,10)+=gauss_weight*(2.0*DN(2,0)*N[2]*crLHS110*crLHS38*rho + DN(2,0)*crLHS203 + DN(2,1)*crLHS205 + DN(2,2)*crLHS207 + crLHS104*crLHS562*rho - crLHS108*crLHS569 - crLHS108*crLHS570 - crLHS112*crLHS571 - crLHS112*crLHS572 - crLHS114*crLHS564 - crLHS116*crLHS564 - crLHS573 - crLHS574*crLHS87);
rLHS(8,11)+=gauss_weight*(DN(2,0)*crLHS547 + crLHS113*crLHS568 + crLHS114*crLHS574 + crLHS115*crLHS568 + crLHS116*crLHS574 + crLHS175*crLHS556 + crLHS563);
rLHS(8,12)+=gauss_weight*(DN(2,0)*crLHS211 + DN(2,1)*crLHS213 + DN(2,2)*crLHS215 - crLHS216*crLHS547 - crLHS217*crLHS549 - crLHS220*crLHS557 - crLHS221*crLHS547 - crLHS222*crLHS548 + crLHS577 + crLHS583);
rLHS(8,13)+=gauss_weight*(DN(2,0)*crLHS233 + DN(2,1)*crLHS235 + DN(2,2)*crLHS238 + crLHS585 - crLHS586*crLHS88 - crLHS587*crLHS87 - crLHS588*crLHS96 + crLHS591);
rLHS(8,14)+=gauss_weight*(DN(2,0)*crLHS245 + DN(2,1)*crLHS247 + DN(2,2)*crLHS249 - crLHS108*crLHS586 - crLHS112*crLHS588 + crLHS592 - crLHS593*crLHS87 + crLHS594);
rLHS(8,15)+=gauss_weight*(DN(3,0)*crLHS547 + crLHS113*crLHS587 + crLHS114*crLHS593 + crLHS115*crLHS587 + crLHS116*crLHS593 + crLHS217*crLHS556 + crLHS579);
rLHS(9,0)+=gauss_weight*(DN(2,0)*crLHS2 + DN(2,1)*crLHS253 + DN(2,2)*crLHS254 - crLHS186*crLHS257 + crLHS197 - crLHS258*crLHS553 + crLHS310 - crLHS595*crLHS66);
rLHS(9,1)+=gauss_weight*(DN(2,0)*crLHS77 + DN(2,1)*crLHS264 + DN(2,2)*crLHS266 - crLHS27*crLHS549 + crLHS315 - crLHS398*crLHS596 - crLHS399*crLHS596 - crLHS51*crLHS598 + crLHS551 - crLHS599*crLHS96);
rLHS(9,2)+=gauss_weight*(DN(2,0)*crLHS101 + DN(2,1)*crLHS272 + DN(2,2)*crLHS274 - crLHS112*crLHS599 - crLHS257*crLHS377 - crLHS276*crLHS553 + crLHS320 + crLHS381);
rLHS(9,3)+=gauss_weight*(DN(0,1)*crLHS597 + crLHS186*crLHS277 + crLHS186*crLHS279 + crLHS199 + crLHS27*crLHS600 + crLHS278*crLHS377 + crLHS281*crLHS377);
rLHS(9,4)+=gauss_weight*(DN(2,0)*crLHS119 + DN(2,1)*crLHS282 + DN(2,2)*crLHS283 - crLHS257*crLHS444 - crLHS258*crLHS559 + crLHS450 + crLHS496 - crLHS601*crLHS65);
rLHS(9,5)+=gauss_weight*(DN(2,0)*crLHS146 + DN(2,1)*crLHS291 + DN(2,2)*crLHS293 - crLHS124*crLHS549 - crLHS128*crLHS598 - crLHS404*crLHS596 + crLHS499 - crLHS541*crLHS596 + crLHS558 - crLHS601*crLHS96);
rLHS(9,6)+=gauss_weight*(DN(2,0)*crLHS161 + DN(2,1)*crLHS298 + DN(2,2)*crLHS300 - crLHS112*crLHS601 - crLHS257*crLHS524 - crLHS276*crLHS559 + crLHS501 + crLHS527);
rLHS(9,7)+=gauss_weight*(DN(1,1)*crLHS597 + crLHS124*crLHS600 + crLHS277*crLHS444 + crLHS278*crLHS524 + crLHS279*crLHS444 + crLHS281*crLHS524 + crLHS452);
rLHS(9,8)+=gauss_weight*(DN(2,0)*crLHS171 + 2.0*DN(2,1)*N[2]*crLHS38*crLHS47*rho + DN(2,1)*crLHS303 + DN(2,2)*crLHS304 - crLHS257*crLHS563 - crLHS258*crLHS569 - crLHS258*crLHS570 - crLHS277*crLHS564 - crLHS279*crLHS564 + crLHS43*crLHS562*rho - crLHS567 - crLHS602*crLHS65 - crLHS603*crLHS65);
rLHS(9,9)+=gauss_weight*(DN(2,0)*crLHS193 + DN(2,1)*crLHS311 + DN(2,2)*crLHS313 + crLHS11*crLHS604 - crLHS174*crLHS597 - crLHS176*crLHS549 - crLHS179*crLHS597 - crLHS180*crLHS598 - crLHS296*crLHS564 + crLHS488*crLHS562 + crLHS50*crLHS568*crLHS94*rho + crLHS566 - crLHS602*crLHS96 - crLHS603*crLHS96);
rLHS(9,10)+=gauss_weight*(DN(2,0)*crLHS205 + 2.0*DN(2,1)*N[2]*crLHS110*crLHS38*rho + DN(2,1)*crLHS316 + DN(2,2)*crLHS318 + crLHS109*crLHS562*rho - crLHS112*crLHS602 - crLHS112*crLHS603 - crLHS257*crLHS574 - crLHS276*crLHS569 - crLHS276*crLHS570 - crLHS278*crLHS564 - crLHS281*crLHS564 - crLHS605);
rLHS(9,11)+=gauss_weight*(DN(2,1)*crLHS597 + crLHS176*crLHS600 + crLHS277*crLHS563 + crLHS278*crLHS574 + crLHS279*crLHS563 + crLHS281*crLHS574 + crLHS568);
rLHS(9,12)+=gauss_weight*(DN(2,0)*crLHS213 + DN(2,1)*crLHS321 + DN(2,2)*crLHS322 - crLHS257*crLHS580 - crLHS258*crLHS586 + crLHS607 - crLHS608*crLHS65 + crLHS612);
rLHS(9,13)+=gauss_weight*(DN(2,0)*crLHS235 + DN(2,1)*crLHS329 + DN(2,2)*crLHS331 - crLHS216*crLHS597 - crLHS218*crLHS549 - crLHS221*crLHS597 - crLHS222*crLHS598 + crLHS577 - crLHS608*crLHS96 + crLHS614);
rLHS(9,14)+=gauss_weight*(DN(2,0)*crLHS247 + DN(2,1)*crLHS334 + DN(2,2)*crLHS336 - crLHS112*crLHS608 - crLHS257*crLHS593 - crLHS276*crLHS586 + crLHS615 + crLHS616);
rLHS(9,15)+=gauss_weight*(DN(3,1)*crLHS597 + crLHS218*crLHS600 + crLHS277*crLHS580 + crLHS278*crLHS593 + crLHS279*crLHS580 + crLHS281*crLHS593 + crLHS610);
rLHS(10,0)+=gauss_weight*(DN(2,0)*crLHS4 + DN(2,1)*crLHS254 + DN(2,2)*crLHS339 - crLHS186*crLHS340 + crLHS208 - crLHS341*crLHS553 + crLHS379 - crLHS617*crLHS66);
rLHS(10,1)+=gauss_weight*(DN(2,0)*crLHS80 + DN(2,1)*crLHS266 + DN(2,2)*crLHS347 - crLHS308*crLHS340 + crLHS319 - crLHS348*crLHS553 + crLHS382 - crLHS618*crLHS96);
rLHS(10,2)+=gauss_weight*(DN(2,0)*crLHS103 + DN(2,1)*crLHS274 + DN(2,2)*crLHS350 - crLHS112*crLHS618 - crLHS33*crLHS549 + crLHS385 - crLHS398*crLHS619 - crLHS399*crLHS619 - crLHS51*crLHS621 + crLHS551);
rLHS(10,3)+=gauss_weight*(DN(0,2)*crLHS620 + crLHS186*crLHS354 + crLHS186*crLHS356 + crLHS209 + crLHS308*crLHS355 + crLHS308*crLHS357 + crLHS33*crLHS622);
rLHS(10,4)+=gauss_weight*(DN(2,0)*crLHS121 + DN(2,1)*crLHS283 + DN(2,2)*crLHS359 - crLHS340*crLHS444 - crLHS341*crLHS559 + crLHS457 + crLHS526 - crLHS623*crLHS65);
rLHS(10,5)+=gauss_weight*(DN(2,0)*crLHS149 + DN(2,1)*crLHS293 + DN(2,2)*crLHS366 - crLHS340*crLHS494 - crLHS348*crLHS559 + crLHS500 + crLHS528 - crLHS623*crLHS96);
rLHS(10,6)+=gauss_weight*(DN(2,0)*crLHS163 + DN(2,1)*crLHS300 + DN(2,2)*crLHS369 - crLHS112*crLHS623 - crLHS125*crLHS549 - crLHS128*crLHS621 - crLHS404*crLHS619 + crLHS531 - crLHS541*crLHS619 + crLHS558);
rLHS(10,7)+=gauss_weight*(DN(1,2)*crLHS620 + crLHS125*crLHS622 + crLHS354*crLHS444 + crLHS355*crLHS494 + crLHS356*crLHS444 + crLHS357*crLHS494 + crLHS458);
rLHS(10,8)+=gauss_weight*(DN(2,0)*crLHS173 + DN(2,1)*crLHS304 + 2.0*DN(2,2)*N[2]*crLHS38*crLHS47*rho + DN(2,2)*crLHS374 - crLHS340*crLHS563 - crLHS341*crLHS569 - crLHS341*crLHS570 - crLHS354*crLHS564 - crLHS356*crLHS564 + crLHS45*crLHS562*rho - crLHS573 - crLHS624*crLHS65 - crLHS625*crLHS65);
rLHS(10,9)+=gauss_weight*(DN(2,0)*crLHS196 + DN(2,1)*crLHS313 + 2.0*DN(2,2)*N[2]*crLHS38*crLHS94*rho + DN(2,2)*crLHS380 - crLHS340*crLHS568 - crLHS348*crLHS569 - crLHS348*crLHS570 - crLHS355*crLHS564 - crLHS357*crLHS564 + crLHS562*crLHS93*rho - crLHS605 - crLHS624*crLHS96 - crLHS625*crLHS96);
rLHS(10,10)+=gauss_weight*(DN(2,0)*crLHS207 + DN(2,1)*crLHS318 + DN(2,2)*crLHS383 + crLHS11*crLHS626 + crLHS110*crLHS50*crLHS574*rho - crLHS112*crLHS624 - crLHS112*crLHS625 - crLHS174*crLHS620 - crLHS177*crLHS549 - crLHS179*crLHS620 - crLHS180*crLHS621 - crLHS372*crLHS564 + crLHS55*crLHS562*rho + crLHS566);
rLHS(10,11)+=gauss_weight*(DN(2,2)*crLHS620 + crLHS177*crLHS622 + crLHS354*crLHS563 + crLHS355*crLHS568 + crLHS356*crLHS563 + crLHS357*crLHS568 + crLHS574);
rLHS(10,12)+=gauss_weight*(DN(2,0)*crLHS215 + DN(2,1)*crLHS322 + DN(2,2)*crLHS386 - crLHS340*crLHS580 - crLHS341*crLHS586 + crLHS628 - crLHS629*crLHS65 + crLHS632);
rLHS(10,13)+=gauss_weight*(DN(2,0)*crLHS238 + DN(2,1)*crLHS331 + DN(2,2)*crLHS392 - crLHS340*crLHS587 - crLHS348*crLHS586 - crLHS629*crLHS96 + crLHS633 + crLHS634);
rLHS(10,14)+=gauss_weight*(DN(2,0)*crLHS249 + DN(2,1)*crLHS336 + DN(2,2)*crLHS395 - crLHS112*crLHS629 - crLHS216*crLHS620 - crLHS219*crLHS549 - crLHS221*crLHS620 - crLHS222*crLHS621 + crLHS577 + crLHS636);
rLHS(10,15)+=gauss_weight*(DN(3,2)*crLHS620 + crLHS219*crLHS622 + crLHS354*crLHS580 + crLHS355*crLHS587 + crLHS356*crLHS580 + crLHS357*crLHS587 + crLHS630);
rLHS(11,0)+=gauss_weight*(DN(2,0)*crLHS398 + DN(2,0)*crLHS399 + crLHS186 + crLHS187*crLHS403);
rLHS(11,1)+=gauss_weight*(DN(2,1)*crLHS398 + DN(2,1)*crLHS399 + crLHS199*crLHS403 + crLHS308);
rLHS(11,2)+=gauss_weight*(DN(2,2)*crLHS398 + DN(2,2)*crLHS399 + crLHS209*crLHS403 + crLHS377);
rLHS(11,3)+=crLHS407;
rLHS(11,4)+=gauss_weight*(DN(2,0)*crLHS404 + DN(2,0)*crLHS541 + crLHS403*crLHS445 + crLHS444);
rLHS(11,5)+=gauss_weight*(DN(2,1)*crLHS404 + DN(2,1)*crLHS541 + crLHS403*crLHS452 + crLHS494);
rLHS(11,6)+=gauss_weight*(DN(2,2)*crLHS404 + DN(2,2)*crLHS541 + crLHS403*crLHS458 + crLHS524);
rLHS(11,7)+=crLHS543;
rLHS(11,8)+=DN(2,0)*crLHS638;
rLHS(11,9)+=DN(2,1)*crLHS638;
rLHS(11,10)+=DN(2,2)*crLHS638;
rLHS(11,11)+=-crLHS401*(crLHS561 + crLHS604 + crLHS626);
rLHS(11,12)+=gauss_weight*(DN(2,0)*crLHS408 + crLHS402*crLHS579 + crLHS403*crLHS579 + crLHS580);
rLHS(11,13)+=gauss_weight*(DN(2,1)*crLHS408 + crLHS402*crLHS610 + crLHS403*crLHS610 + crLHS587);
rLHS(11,14)+=gauss_weight*(DN(2,2)*crLHS408 + crLHS402*crLHS630 + crLHS403*crLHS630 + crLHS593);
rLHS(11,15)+=crLHS639;
rLHS(12,0)+=gauss_weight*(DN(3,0)*crLHS0 + DN(3,1)*crLHS2 + DN(3,2)*crLHS4 - crLHS21*crLHS644 + crLHS232 - crLHS398*crLHS641 - crLHS399*crLHS641 - crLHS51*crLHS643 - crLHS645*crLHS66 + crLHS646);
rLHS(12,1)+=gauss_weight*(DN(3,0)*crLHS75 + DN(3,1)*crLHS77 + DN(3,2)*crLHS80 + crLHS244 + crLHS323 - crLHS326*crLHS87 - crLHS648*crLHS88 - crLHS649*crLHS96);
rLHS(12,2)+=gauss_weight*(DN(3,0)*crLHS99 + DN(3,1)*crLHS101 + DN(3,2)*crLHS103 - crLHS108*crLHS648 - crLHS112*crLHS649 + crLHS252 + crLHS387 - crLHS389*crLHS87);
rLHS(12,3)+=gauss_weight*(DN(0,0)*crLHS642 + crLHS113*crLHS326 + crLHS114*crLHS389 + crLHS115*crLHS326 + crLHS116*crLHS389 + crLHS21*crLHS651 + crLHS229);
rLHS(12,4)+=gauss_weight*(DN(3,0)*crLHS117 + DN(3,1)*crLHS119 + DN(3,2)*crLHS121 - crLHS123*crLHS644 - crLHS126*crLHS652 - crLHS128*crLHS643 - crLHS404*crLHS641 + crLHS468 - crLHS541*crLHS641 + crLHS653);
rLHS(12,5)+=gauss_weight*(DN(3,0)*crLHS144 + DN(3,1)*crLHS146 + DN(3,2)*crLHS149 + crLHS475 + crLHS502 - crLHS505*crLHS87 - crLHS654*crLHS88 - crLHS655*crLHS96);
rLHS(12,6)+=gauss_weight*(DN(3,0)*crLHS159 + DN(3,1)*crLHS161 + DN(3,2)*crLHS163 - crLHS108*crLHS654 - crLHS112*crLHS655 + crLHS478 + crLHS532 - crLHS534*crLHS87);
rLHS(12,7)+=gauss_weight*(DN(1,0)*crLHS642 + crLHS113*crLHS505 + crLHS114*crLHS534 + crLHS115*crLHS505 + crLHS116*crLHS534 + crLHS123*crLHS651 + crLHS465);
rLHS(12,8)+=gauss_weight*(DN(3,0)*crLHS169 + DN(3,1)*crLHS171 + DN(3,2)*crLHS173 - crLHS175*crLHS644 - crLHS178*crLHS652 - crLHS180*crLHS643 - crLHS406*crLHS641 + crLHS583 - crLHS637*crLHS641 + crLHS656);
rLHS(12,9)+=gauss_weight*(DN(3,0)*crLHS191 + DN(3,1)*crLHS193 + DN(3,2)*crLHS196 + crLHS591 + crLHS607 - crLHS610*crLHS87 - crLHS657*crLHS88 - crLHS658*crLHS96);
rLHS(12,10)+=gauss_weight*(DN(3,0)*crLHS203 + DN(3,1)*crLHS205 + DN(3,2)*crLHS207 - crLHS108*crLHS657 - crLHS112*crLHS658 + crLHS594 + crLHS628 - crLHS630*crLHS87);
rLHS(12,11)+=gauss_weight*(DN(2,0)*crLHS642 + crLHS113*crLHS610 + crLHS114*crLHS630 + crLHS115*crLHS610 + crLHS116*crLHS630 + crLHS175*crLHS651 + crLHS580);
rLHS(12,12)+=gauss_weight*(DN(3,0)*crLHS211 + DN(3,1)*crLHS213 + DN(3,2)*crLHS215 + crLHS11*crLHS659 + crLHS14*crLHS660 - crLHS140*crLHS662 - crLHS216*crLHS642 - crLHS217*crLHS644 - crLHS220*crLHS652 - crLHS221*crLHS642 - crLHS222*crLHS643 + crLHS48*crLHS50*crLHS661 - crLHS663*crLHS72 + crLHS664);
rLHS(12,13)+=gauss_weight*(2.0*DN(3,0)*N[3]*crLHS38*crLHS94*rho + DN(3,0)*crLHS233 + DN(3,1)*crLHS235 + DN(3,2)*crLHS238 - crLHS113*crLHS662 - crLHS115*crLHS662 + crLHS660*crLHS81*rho - crLHS665 - crLHS666*crLHS87 - crLHS667*crLHS88 - crLHS668*crLHS88 - crLHS669*crLHS96 - crLHS670*crLHS96);
rLHS(12,14)+=gauss_weight*(2.0*DN(3,0)*N[3]*crLHS110*crLHS38*rho + DN(3,0)*crLHS245 + DN(3,1)*crLHS247 + DN(3,2)*crLHS249 + crLHS104*crLHS660*rho - crLHS108*crLHS667 - crLHS108*crLHS668 - crLHS112*crLHS669 - crLHS112*crLHS670 - crLHS114*crLHS662 - crLHS116*crLHS662 - crLHS671 - crLHS672*crLHS87);
rLHS(12,15)+=gauss_weight*(DN(3,0)*crLHS642 + crLHS113*crLHS666 + crLHS114*crLHS672 + crLHS115*crLHS666 + crLHS116*crLHS672 + crLHS217*crLHS651 + crLHS661);
rLHS(13,0)+=gauss_weight*(DN(3,0)*crLHS2 + DN(3,1)*crLHS253 + DN(3,2)*crLHS254 - crLHS228*crLHS257 + crLHS239 - crLHS258*crLHS648 + crLHS328 - crLHS66*crLHS673);
rLHS(13,1)+=gauss_weight*(DN(3,0)*crLHS77 + DN(3,1)*crLHS264 + DN(3,2)*crLHS266 - crLHS27*crLHS644 + crLHS333 - crLHS398*crLHS674 - crLHS399*crLHS674 - crLHS51*crLHS676 + crLHS646 - crLHS677*crLHS96);
rLHS(13,2)+=gauss_weight*(DN(3,0)*crLHS101 + DN(3,1)*crLHS272 + DN(3,2)*crLHS274 - crLHS112*crLHS677 - crLHS257*crLHS389 - crLHS276*crLHS648 + crLHS338 + crLHS393);
rLHS(13,3)+=gauss_weight*(DN(0,1)*crLHS675 + crLHS228*crLHS277 + crLHS228*crLHS279 + crLHS241 + crLHS27*crLHS678 + crLHS278*crLHS389 + crLHS281*crLHS389);
rLHS(13,4)+=gauss_weight*(DN(3,0)*crLHS119 + DN(3,1)*crLHS282 + DN(3,2)*crLHS283 - crLHS257*crLHS464 - crLHS258*crLHS654 + crLHS469 + crLHS507 - crLHS65*crLHS679);
rLHS(13,5)+=gauss_weight*(DN(3,0)*crLHS146 + DN(3,1)*crLHS291 + DN(3,2)*crLHS293 - crLHS124*crLHS644 - crLHS128*crLHS676 - crLHS404*crLHS674 + crLHS509 - crLHS541*crLHS674 + crLHS653 - crLHS679*crLHS96);
rLHS(13,6)+=gauss_weight*(DN(3,0)*crLHS161 + DN(3,1)*crLHS298 + DN(3,2)*crLHS300 - crLHS112*crLHS679 - crLHS257*crLHS534 - crLHS276*crLHS654 + crLHS511 + crLHS537);
rLHS(13,7)+=gauss_weight*(DN(1,1)*crLHS675 + crLHS124*crLHS678 + crLHS277*crLHS464 + crLHS278*crLHS534 + crLHS279*crLHS464 + crLHS281*crLHS534 + crLHS471);
rLHS(13,8)+=gauss_weight*(DN(3,0)*crLHS171 + DN(3,1)*crLHS303 + DN(3,2)*crLHS304 - crLHS257*crLHS579 - crLHS258*crLHS657 + crLHS585 + crLHS612 - crLHS65*crLHS680);
rLHS(13,9)+=gauss_weight*(DN(3,0)*crLHS193 + DN(3,1)*crLHS311 + DN(3,2)*crLHS313 - crLHS176*crLHS644 - crLHS180*crLHS676 - crLHS406*crLHS674 + crLHS614 - crLHS637*crLHS674 + crLHS656 - crLHS680*crLHS96);
rLHS(13,10)+=gauss_weight*(DN(3,0)*crLHS205 + DN(3,1)*crLHS316 + DN(3,2)*crLHS318 - crLHS112*crLHS680 - crLHS257*crLHS630 - crLHS276*crLHS657 + crLHS616 + crLHS633);
rLHS(13,11)+=gauss_weight*(DN(2,1)*crLHS675 + crLHS176*crLHS678 + crLHS277*crLHS579 + crLHS278*crLHS630 + crLHS279*crLHS579 + crLHS281*crLHS630 + crLHS587);
rLHS(13,12)+=gauss_weight*(DN(3,0)*crLHS213 + 2.0*DN(3,1)*N[3]*crLHS38*crLHS47*rho + DN(3,1)*crLHS321 + DN(3,2)*crLHS322 - crLHS257*crLHS661 - crLHS258*crLHS667 - crLHS258*crLHS668 - crLHS277*crLHS662 - crLHS279*crLHS662 + crLHS43*crLHS660*rho - crLHS65*crLHS681 - crLHS65*crLHS682 - crLHS665);
rLHS(13,13)+=gauss_weight*(DN(3,0)*crLHS235 + DN(3,1)*crLHS329 + DN(3,2)*crLHS331 + crLHS11*crLHS683 - crLHS216*crLHS675 - crLHS218*crLHS644 - crLHS221*crLHS675 - crLHS222*crLHS676 - crLHS296*crLHS662 + crLHS488*crLHS660 + crLHS50*crLHS666*crLHS94*rho + crLHS664 - crLHS681*crLHS96 - crLHS682*crLHS96);
rLHS(13,14)+=gauss_weight*(DN(3,0)*crLHS247 + 2.0*DN(3,1)*N[3]*crLHS110*crLHS38*rho + DN(3,1)*crLHS334 + DN(3,2)*crLHS336 + crLHS109*crLHS660*rho - crLHS112*crLHS681 - crLHS112*crLHS682 - crLHS257*crLHS672 - crLHS276*crLHS667 - crLHS276*crLHS668 - crLHS278*crLHS662 - crLHS281*crLHS662 - crLHS684);
rLHS(13,15)+=gauss_weight*(DN(3,1)*crLHS675 + crLHS218*crLHS678 + crLHS277*crLHS661 + crLHS278*crLHS672 + crLHS279*crLHS661 + crLHS281*crLHS672 + crLHS666);
rLHS(14,0)+=gauss_weight*(DN(3,0)*crLHS4 + DN(3,1)*crLHS254 + DN(3,2)*crLHS339 - crLHS228*crLHS340 + crLHS250 - crLHS341*crLHS648 + crLHS391 - crLHS66*crLHS685);
rLHS(14,1)+=gauss_weight*(DN(3,0)*crLHS80 + DN(3,1)*crLHS266 + DN(3,2)*crLHS347 - crLHS326*crLHS340 + crLHS337 - crLHS348*crLHS648 + crLHS394 - crLHS686*crLHS96);
rLHS(14,2)+=gauss_weight*(DN(3,0)*crLHS103 + DN(3,1)*crLHS274 + DN(3,2)*crLHS350 - crLHS112*crLHS686 - crLHS33*crLHS644 + crLHS397 - crLHS398*crLHS687 - crLHS399*crLHS687 - crLHS51*crLHS689 + crLHS646);
rLHS(14,3)+=gauss_weight*(DN(0,2)*crLHS688 + crLHS228*crLHS354 + crLHS228*crLHS356 + crLHS251 + crLHS326*crLHS355 + crLHS326*crLHS357 + crLHS33*crLHS690);
rLHS(14,4)+=gauss_weight*(DN(3,0)*crLHS121 + DN(3,1)*crLHS283 + DN(3,2)*crLHS359 - crLHS340*crLHS464 - crLHS341*crLHS654 + crLHS476 + crLHS536 - crLHS65*crLHS691);
rLHS(14,5)+=gauss_weight*(DN(3,0)*crLHS149 + DN(3,1)*crLHS293 + DN(3,2)*crLHS366 - crLHS340*crLHS505 - crLHS348*crLHS654 + crLHS510 + crLHS538 - crLHS691*crLHS96);
rLHS(14,6)+=gauss_weight*(DN(3,0)*crLHS163 + DN(3,1)*crLHS300 + DN(3,2)*crLHS369 - crLHS112*crLHS691 - crLHS125*crLHS644 - crLHS128*crLHS689 - crLHS404*crLHS687 + crLHS540 - crLHS541*crLHS687 + crLHS653);
rLHS(14,7)+=gauss_weight*(DN(1,2)*crLHS688 + crLHS125*crLHS690 + crLHS354*crLHS464 + crLHS355*crLHS505 + crLHS356*crLHS464 + crLHS357*crLHS505 + crLHS477);
rLHS(14,8)+=gauss_weight*(DN(3,0)*crLHS173 + DN(3,1)*crLHS304 + DN(3,2)*crLHS374 - crLHS340*crLHS579 - crLHS341*crLHS657 + crLHS592 + crLHS632 - crLHS65*crLHS692);
rLHS(14,9)+=gauss_weight*(DN(3,0)*crLHS196 + DN(3,1)*crLHS313 + DN(3,2)*crLHS380 - crLHS340*crLHS610 - crLHS348*crLHS657 + crLHS615 + crLHS634 - crLHS692*crLHS96);
rLHS(14,10)+=gauss_weight*(DN(3,0)*crLHS207 + DN(3,1)*crLHS318 + DN(3,2)*crLHS383 - crLHS112*crLHS692 - crLHS177*crLHS644 - crLHS180*crLHS689 - crLHS406*crLHS687 + crLHS636 - crLHS637*crLHS687 + crLHS656);
rLHS(14,11)+=gauss_weight*(DN(2,2)*crLHS688 + crLHS177*crLHS690 + crLHS354*crLHS579 + crLHS355*crLHS610 + crLHS356*crLHS579 + crLHS357*crLHS610 + crLHS593);
rLHS(14,12)+=gauss_weight*(DN(3,0)*crLHS215 + DN(3,1)*crLHS322 + 2.0*DN(3,2)*N[3]*crLHS38*crLHS47*rho + DN(3,2)*crLHS386 - crLHS340*crLHS661 - crLHS341*crLHS667 - crLHS341*crLHS668 - crLHS354*crLHS662 - crLHS356*crLHS662 + crLHS45*crLHS660*rho - crLHS65*crLHS693 - crLHS65*crLHS694 - crLHS671);
rLHS(14,13)+=gauss_weight*(DN(3,0)*crLHS238 + DN(3,1)*crLHS331 + 2.0*DN(3,2)*N[3]*crLHS38*crLHS94*rho + DN(3,2)*crLHS392 - crLHS340*crLHS666 - crLHS348*crLHS667 - crLHS348*crLHS668 - crLHS355*crLHS662 - crLHS357*crLHS662 + crLHS660*crLHS93*rho - crLHS684 - crLHS693*crLHS96 - crLHS694*crLHS96);
rLHS(14,14)+=gauss_weight*(DN(3,0)*crLHS249 + DN(3,1)*crLHS336 + DN(3,2)*crLHS395 + crLHS11*crLHS695 + crLHS110*crLHS50*crLHS672*rho - crLHS112*crLHS693 - crLHS112*crLHS694 - crLHS216*crLHS688 - crLHS219*crLHS644 - crLHS221*crLHS688 - crLHS222*crLHS689 - crLHS372*crLHS662 + crLHS55*crLHS660*rho + crLHS664);
rLHS(14,15)+=gauss_weight*(DN(3,2)*crLHS688 + crLHS219*crLHS690 + crLHS354*crLHS661 + crLHS355*crLHS666 + crLHS356*crLHS661 + crLHS357*crLHS666 + crLHS672);
rLHS(15,0)+=gauss_weight*(DN(3,0)*crLHS398 + DN(3,0)*crLHS399 + crLHS228 + crLHS229*crLHS403);
rLHS(15,1)+=gauss_weight*(DN(3,1)*crLHS398 + DN(3,1)*crLHS399 + crLHS241*crLHS403 + crLHS326);
rLHS(15,2)+=gauss_weight*(DN(3,2)*crLHS398 + DN(3,2)*crLHS399 + crLHS251*crLHS403 + crLHS389);
rLHS(15,3)+=crLHS409;
rLHS(15,4)+=gauss_weight*(DN(3,0)*crLHS404 + DN(3,0)*crLHS541 + crLHS403*crLHS465 + crLHS464);
rLHS(15,5)+=gauss_weight*(DN(3,1)*crLHS404 + DN(3,1)*crLHS541 + crLHS403*crLHS471 + crLHS505);
rLHS(15,6)+=gauss_weight*(DN(3,2)*crLHS404 + DN(3,2)*crLHS541 + crLHS403*crLHS477 + crLHS534);
rLHS(15,7)+=crLHS544;
rLHS(15,8)+=gauss_weight*(DN(3,0)*crLHS406 + DN(3,0)*crLHS637 + crLHS403*crLHS580 + crLHS579);
rLHS(15,9)+=gauss_weight*(DN(3,1)*crLHS406 + DN(3,1)*crLHS637 + crLHS403*crLHS587 + crLHS610);
rLHS(15,10)+=gauss_weight*(DN(3,2)*crLHS406 + DN(3,2)*crLHS637 + crLHS403*crLHS593 + crLHS630);
rLHS(15,11)+=crLHS639;
rLHS(15,12)+=DN(3,0)*crLHS696;
rLHS(15,13)+=DN(3,1)*crLHS696;
rLHS(15,14)+=DN(3,2)*crLHS696;
rLHS(15,15)+=-crLHS401*(crLHS659 + crLHS683 + crLHS695);

}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointRHSContributionAdjoint(
    FluidTopologyOptimizationElementData<2,3,true>& rData,
    VectorType& rRHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,3>& c = rData.SoundVelocity;

    const array_1d<double,3> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    

    const double bdf0 = rData.bdf0;
    const double bdf1 = rData.bdf1;
    const double bdf2 = rData.bdf2;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const auto& acceleration = rData.PrimalAcceleration;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;


    // Stabilization parameters
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    Vector functional_weights = rData.Functional_Weights; //  functional terms weights

    const BoundedMatrix<double,2,3>& v_adj = rData.Velocity_adj;
    const BoundedMatrix<double,2,3>& vn_adj = rData.Velocity_adj_OldStep1;
    const BoundedMatrix<double,2,3>& vnn_adj = rData.Velocity_adj_OldStep2;
    const BoundedMatrix<double,2,3>& vmesh_adj = rData.MeshVelocity_adj;
    const BoundedMatrix<double,2,3> v_conv_ns = rData.Convection_velocity_adj; // CONVECTIVE VELOCITY FOR THE ADJOINT IS THE PRIMAL NS SOLUTION
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& p = rData.Pressure;
    const auto& f = rData.BodyForce;
    const double speed = RelativeSpeed(rData);
    const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;
    const BoundedMatrix<double,2,3>& f_adj = rData.BodyForce_adj;
    const array_1d<double,3>& p_adj = rData.Pressure_adj;
    const BoundedMatrix<double,2,3> functional_v = rData.Functional_derivative_velocity;
    const array_1d<double,3>& functional_t = rData.Functional_derivative_transport_scalar;
    const array_1d<double,3>& functional_t_adj = rData.Functional_derivative_transport_scalar_adj;
    const array_1d<double,3> t_ConvCoeff = rData.TransportCouplingConvectionCoefficient;
    const auto& vn = rData.Velocity_OldStep1;
    const auto& vnn = rData.Velocity_OldStep2;
    const auto& pn_adj = rData.Pressure_adj_OldStep1;
    const auto& pnn_adj = rData.Pressure_adj_OldStep2;
    const array_1d<double,3>& stress_adj = rData.ShearStress;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT NAVIER-STOKES ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*p_adj[0] + N[1]*p_adj[1] + N[2]*p_adj[2];
const double crRHS1 = N[0]*f_adj(0,0) + N[1]*f_adj(1,0) + N[2]*f_adj(2,0);
const double crRHS2 = N[0]*rho;
const double crRHS3 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2];
const double crRHS4 = N[0]*v_adj(0,0) + N[1]*v_adj(1,0) + N[2]*v_adj(2,0);
const double crRHS5 = N[0]*functional_v(0,0) + N[1]*functional_v(1,0) + N[2]*functional_v(2,0);
const double crRHS6 = DN(0,1)*functional_v(0,0);
const double crRHS7 = DN(1,1)*functional_v(1,0);
const double crRHS8 = DN(2,1)*functional_v(2,0);
const double crRHS9 = DN(0,0)*functional_v(0,1) + DN(1,0)*functional_v(1,1) + DN(2,0)*functional_v(2,1);
const double crRHS10 = 2.0*functional_weights[2]*mu*(-crRHS6 - crRHS7 - crRHS8 + crRHS9);
const double crRHS11 = DN(0,0)*functional_t[0] + DN(1,0)*functional_t[1] + DN(2,0)*functional_t[2];
const double crRHS12 = N[0]*functional_t_adj[0] + N[1]*functional_t_adj[1] + N[2]*functional_t_adj[2];
const double crRHS13 = N[0]*t_ConvCoeff[0] + N[1]*t_ConvCoeff[1] + N[2]*t_ConvCoeff[2];
const double crRHS14 = N[0]*functional_t[0] + N[1]*functional_t[1] + N[2]*functional_t[2];
const double crRHS15 = 1.0*DN(0,0)*functional_v(0,0) + 1.0*DN(1,0)*functional_v(1,0) + 1.0*DN(2,0)*functional_v(2,0);
const double crRHS16 = 0.5*crRHS6 + 0.5*crRHS7 + 0.5*crRHS8 + 0.5*crRHS9;
const double crRHS17 = N[0]*(bdf0*v_adj(0,0) + bdf1*vn_adj(0,0) + bdf2*vnn_adj(0,0)) + N[1]*(bdf0*v_adj(1,0) + bdf1*vn_adj(1,0) + bdf2*vnn_adj(1,0)) + N[2]*(bdf0*v_adj(2,0) + bdf1*vn_adj(2,0) + bdf2*vnn_adj(2,0));
const double crRHS18 = DN(0,0)*v_adj(0,0) + DN(1,0)*v_adj(1,0) + DN(2,0)*v_adj(2,0);
const double crRHS19 = DN(0,1)*v_adj(0,1) + DN(1,1)*v_adj(1,1) + DN(2,1)*v_adj(2,1);
const double crRHS20 = crRHS18 + crRHS19;
const double crRHS21 = rho*stab_c2;
const double crRHS22 = crRHS21*speed;
const double crRHS23 = crRHS3*stab_c3;
const double crRHS24 = h/stab_c1;
const double crRHS25 = crRHS24*(crRHS22 + crRHS23*h) + mu;
const double crRHS26 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0);
const double crRHS27 = DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1);
const double crRHS28 = N[0]*v_adj(0,1) + N[1]*v_adj(1,1) + N[2]*v_adj(2,1);
const double crRHS29 = crRHS27*crRHS28;
const double crRHS30 = crRHS26*crRHS4 + crRHS29;
const double crRHS31 = DN(0,1)*p_adj[0] + DN(1,1)*p_adj[1] + DN(2,1)*p_adj[2];
const double crRHS32 = 1.0/h;
const double crRHS33 = rho*time_coeff;
const double crRHS34 = crRHS23 + crRHS33*dyn_tau/dt + mu*stab_c1/pow(h, 2);
const double crRHS35 = crRHS22*crRHS32 + crRHS34;
const double crRHS36 = 1.0/crRHS35;
const double crRHS37 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crRHS38 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crRHS39 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crRHS40 = N[0]*crRHS37 + N[1]*crRHS38 + N[2]*crRHS39;
const double crRHS41 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crRHS42 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crRHS43 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crRHS44 = N[0]*crRHS41 + N[1]*crRHS42 + N[2]*crRHS43;
const double crRHS45 = rho*(DN(0,0)*crRHS40 + DN(0,1)*crRHS44);
const double crRHS46 = N[0]*crRHS3;
const double crRHS47 = 1.0*crRHS36;
const double crRHS48 = crRHS47*rho;
const double crRHS49 = crRHS46*crRHS48;
const double crRHS50 = crRHS40*inverse_speed;
const double crRHS51 = N[0]*crRHS20;
const double crRHS52 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1);
const double crRHS53 = crRHS21*crRHS24*(crRHS26 + crRHS52);
const double crRHS54 = crRHS51*crRHS53;
const double crRHS55 = DN(0,0)*pn_adj[0] + DN(1,0)*pn_adj[1] + DN(2,0)*pn_adj[2];
const double crRHS56 = mesh_velocity(0,0) - vn(0,0);
const double crRHS57 = mesh_velocity(1,0) - vn(1,0);
const double crRHS58 = mesh_velocity(2,0) - vn(2,0);
const double crRHS59 = N[0]*crRHS56 + N[1]*crRHS57 + N[2]*crRHS58;
const double crRHS60 = mesh_velocity(0,1) - vn(0,1);
const double crRHS61 = mesh_velocity(1,1) - vn(1,1);
const double crRHS62 = mesh_velocity(2,1) - vn(2,1);
const double crRHS63 = N[0]*crRHS60 + N[1]*crRHS61 + N[2]*crRHS62;
const double crRHS64 = crRHS21*crRHS32;
const double crRHS65 = 1.0/(crRHS34 + crRHS64*sqrt(pow(crRHS59, 2) + pow(crRHS63, 2)));
const double crRHS66 = DN(0,0)*pnn_adj[0] + DN(1,0)*pnn_adj[1] + DN(2,0)*pnn_adj[2];
const double crRHS67 = mesh_velocity(0,0) - vnn(0,0);
const double crRHS68 = mesh_velocity(1,0) - vnn(1,0);
const double crRHS69 = mesh_velocity(2,0) - vnn(2,0);
const double crRHS70 = N[0]*crRHS67 + N[1]*crRHS68 + N[2]*crRHS69;
const double crRHS71 = mesh_velocity(0,1) - vnn(0,1);
const double crRHS72 = mesh_velocity(1,1) - vnn(1,1);
const double crRHS73 = mesh_velocity(2,1) - vnn(2,1);
const double crRHS74 = N[0]*crRHS71 + N[1]*crRHS72 + N[2]*crRHS73;
const double crRHS75 = 1.0/(crRHS34 + crRHS64*sqrt(pow(crRHS70, 2) + pow(crRHS74, 2)));
const double crRHS76 = DN(0,0)*crRHS37 + DN(0,1)*crRHS41 + DN(1,0)*crRHS38 + DN(1,1)*crRHS42 + DN(2,0)*crRHS39 + DN(2,1)*crRHS43;
const double crRHS77 = pow(rho, 2);
const double crRHS78 = crRHS47*crRHS77;
const double crRHS79 = N[0]*crRHS78;
const double crRHS80 = crRHS76*crRHS79;
const double crRHS81 = N[0]*vn_adj(0,0) + N[1]*vn_adj(1,0) + N[2]*vn_adj(2,0);
const double crRHS82 = bdf1*crRHS65;
const double crRHS83 = 1.0*crRHS82;
const double crRHS84 = crRHS33*crRHS46;
const double crRHS85 = crRHS83*crRHS84;
const double crRHS86 = N[0]*vnn_adj(0,0) + N[1]*vnn_adj(1,0) + N[2]*vnn_adj(2,0);
const double crRHS87 = bdf2*crRHS75;
const double crRHS88 = 1.0*crRHS87;
const double crRHS89 = crRHS84*crRHS88;
const double crRHS90 = DN(0,0)*v_adj(0,1) + DN(1,0)*v_adj(1,1) + DN(2,0)*v_adj(2,1);
const double crRHS91 = crRHS19*crRHS44 + crRHS40*crRHS90;
const double crRHS92 = crRHS27*crRHS91;
const double crRHS93 = DN(0,0)*p_adj[0] + DN(1,0)*p_adj[1] + DN(2,0)*p_adj[2];
const double crRHS94 = rho*(-N[0]*crRHS37 - N[1]*crRHS38 - N[2]*crRHS39);
const double crRHS95 = rho*(-N[0]*crRHS41 - N[1]*crRHS42 - N[2]*crRHS43);
const double crRHS96 = crRHS2*time_coeff;
const double crRHS97 = DN(0,0)*crRHS94 + DN(0,1)*crRHS95 + bdf0*crRHS96 + crRHS46;
const double crRHS98 = crRHS2*crRHS26 + crRHS97;
const double crRHS99 = crRHS47*crRHS98;
const double crRHS100 = crRHS3*crRHS4;
const double crRHS101 = DN(0,0)*crRHS56 + DN(0,1)*crRHS60 + DN(1,0)*crRHS57 + DN(1,1)*crRHS61 + DN(2,0)*crRHS58 + DN(2,1)*crRHS62;
const double crRHS102 = crRHS77*time_coeff;
const double crRHS103 = N[0]*crRHS102;
const double crRHS104 = crRHS103*crRHS83;
const double crRHS105 = crRHS101*crRHS104;
const double crRHS106 = DN(0,0)*crRHS67 + DN(0,1)*crRHS71 + DN(1,0)*crRHS68 + DN(1,1)*crRHS72 + DN(2,0)*crRHS69 + DN(2,1)*crRHS73;
const double crRHS107 = crRHS103*crRHS88;
const double crRHS108 = crRHS106*crRHS107;
const double crRHS109 = crRHS59*(DN(0,0)*vn_adj(0,0) + DN(1,0)*vn_adj(1,0) + DN(2,0)*vn_adj(2,0)) + crRHS63*(DN(0,1)*vn_adj(0,0) + DN(1,1)*vn_adj(1,0) + DN(2,1)*vn_adj(2,0));
const double crRHS110 = crRHS70*(DN(0,0)*vnn_adj(0,0) + DN(1,0)*vnn_adj(1,0) + DN(2,0)*vnn_adj(2,0)) + crRHS74*(DN(0,1)*vnn_adj(0,0) + DN(1,1)*vnn_adj(1,0) + DN(2,1)*vnn_adj(2,0));
const double crRHS111 = crRHS76*rho;
const double crRHS112 = crRHS111*crRHS4;
const double crRHS113 = DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0);
const double crRHS114 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + crRHS113*crRHS95 + crRHS26*crRHS94 + crRHS3*(N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0)) + crRHS33*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0));
const double crRHS115 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + crRHS27*crRHS94 + crRHS3*(N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1)) + crRHS33*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1)) + crRHS52*crRHS95 - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1));
const double crRHS116 = DN(0,1)*v_adj(0,0) + DN(1,1)*v_adj(1,0) + DN(2,1)*v_adj(2,0);
const double crRHS117 = crRHS116*crRHS44 + crRHS18*crRHS40;
const double crRHS118 = crRHS117*rho;
const double crRHS119 = pow(crRHS35, -2);
const double crRHS120 = 1.0*crRHS119;
const double crRHS121 = crRHS120*crRHS50;
const double crRHS122 = crRHS114*crRHS64;
const double crRHS123 = crRHS122*crRHS4*crRHS46;
const double crRHS124 = crRHS28*crRHS46;
const double crRHS125 = crRHS115*crRHS64;
const double crRHS126 = crRHS124*crRHS125;
const double crRHS127 = crRHS114*crRHS4;
const double crRHS128 = N[0]*crRHS120;
const double crRHS129 = crRHS128*crRHS50;
const double crRHS130 = crRHS32*crRHS77*stab_c2;
const double crRHS131 = crRHS129*crRHS130;
const double crRHS132 = crRHS131*crRHS76;
const double crRHS133 = crRHS115*crRHS28;
const double crRHS134 = crRHS114*crRHS117;
const double crRHS135 = crRHS130*crRHS91;
const double crRHS136 = N[0]*f_adj(0,1) + N[1]*f_adj(1,1) + N[2]*f_adj(2,1);
const double crRHS137 = N[0]*functional_v(0,1) + N[1]*functional_v(1,1) + N[2]*functional_v(2,1);
const double crRHS138 = 2.0*functional_weights[0];
const double crRHS139 = DN(0,1)*functional_t[0] + DN(1,1)*functional_t[1] + DN(2,1)*functional_t[2];
const double crRHS140 = crRHS12*crRHS13;
const double crRHS141 = crRHS13*crRHS14*functional_weights[6];
const double crRHS142 = 1.0*DN(0,1)*functional_v(0,1) + 1.0*DN(1,1)*functional_v(1,1) + 1.0*DN(2,1)*functional_v(2,1);
const double crRHS143 = 4.0*functional_weights[1]*mu;
const double crRHS144 = N[0]*(bdf0*v_adj(0,1) + bdf1*vn_adj(0,1) + bdf2*vnn_adj(0,1)) + N[1]*(bdf0*v_adj(1,1) + bdf1*vn_adj(1,1) + bdf2*vnn_adj(1,1)) + N[2]*(bdf0*v_adj(2,1) + bdf1*vn_adj(2,1) + bdf2*vnn_adj(2,1));
const double crRHS145 = crRHS20*crRHS25;
const double crRHS146 = crRHS113*crRHS4;
const double crRHS147 = crRHS146 + crRHS28*crRHS52;
const double crRHS148 = crRHS113*crRHS47*crRHS93;
const double crRHS149 = crRHS44*inverse_speed;
const double crRHS150 = DN(0,1)*pn_adj[0] + DN(1,1)*pn_adj[1] + DN(2,1)*pn_adj[2];
const double crRHS151 = 1.0*crRHS96;
const double crRHS152 = DN(0,1)*pnn_adj[0] + DN(1,1)*pnn_adj[1] + DN(2,1)*pnn_adj[2];
const double crRHS153 = N[0]*vn_adj(0,1) + N[1]*vn_adj(1,1) + N[2]*vn_adj(2,1);
const double crRHS154 = N[0]*vnn_adj(0,1) + N[1]*vnn_adj(1,1) + N[2]*vnn_adj(2,1);
const double crRHS155 = crRHS113*crRHS117;
const double crRHS156 = crRHS2*crRHS52 + crRHS97;
const double crRHS157 = crRHS31*crRHS47;
const double crRHS158 = crRHS156*crRHS47;
const double crRHS159 = crRHS28*crRHS3;
const double crRHS160 = crRHS59*(DN(0,0)*vn_adj(0,1) + DN(1,0)*vn_adj(1,1) + DN(2,0)*vn_adj(2,1)) + crRHS63*(DN(0,1)*vn_adj(0,1) + DN(1,1)*vn_adj(1,1) + DN(2,1)*vn_adj(2,1));
const double crRHS161 = crRHS70*(DN(0,0)*vnn_adj(0,1) + DN(1,0)*vnn_adj(1,1) + DN(2,0)*vnn_adj(2,1)) + crRHS74*(DN(0,1)*vnn_adj(0,1) + DN(1,1)*vnn_adj(1,1) + DN(2,1)*vnn_adj(2,1));
const double crRHS162 = crRHS111*crRHS28;
const double crRHS163 = DN(0,1)*crRHS47;
const double crRHS164 = crRHS163*rho;
const double crRHS165 = crRHS2*crRHS47;
const double crRHS166 = crRHS91*rho;
const double crRHS167 = crRHS122*crRHS93;
const double crRHS168 = crRHS128*crRHS149;
const double crRHS169 = crRHS31*crRHS64;
const double crRHS170 = crRHS115*crRHS168;
const double crRHS171 = crRHS120*crRHS149;
const double crRHS172 = crRHS130*crRHS76;
const double crRHS173 = crRHS168*crRHS172;
const double crRHS174 = crRHS130*crRHS134;
const double crRHS175 = DN(0,0)*crRHS47;
const double crRHS176 = N[1]*rho;
const double crRHS177 = rho*(DN(1,0)*crRHS40 + DN(1,1)*crRHS44);
const double crRHS178 = N[1]*crRHS3;
const double crRHS179 = crRHS178*crRHS48;
const double crRHS180 = N[1]*crRHS20;
const double crRHS181 = crRHS180*crRHS53;
const double crRHS182 = N[1]*crRHS78;
const double crRHS183 = crRHS182*crRHS76;
const double crRHS184 = crRHS178*crRHS33;
const double crRHS185 = crRHS184*crRHS83;
const double crRHS186 = crRHS184*crRHS88;
const double crRHS187 = N[1]*crRHS33;
const double crRHS188 = DN(1,0)*crRHS94 + DN(1,1)*crRHS95 + bdf0*crRHS187 + crRHS178;
const double crRHS189 = crRHS176*crRHS26 + crRHS188;
const double crRHS190 = crRHS189*crRHS47;
const double crRHS191 = N[1]*crRHS102;
const double crRHS192 = crRHS191*crRHS83;
const double crRHS193 = crRHS101*crRHS192;
const double crRHS194 = crRHS191*crRHS88;
const double crRHS195 = crRHS106*crRHS194;
const double crRHS196 = crRHS122*crRHS178*crRHS4;
const double crRHS197 = crRHS178*crRHS28;
const double crRHS198 = crRHS125*crRHS197;
const double crRHS199 = N[1]*crRHS120;
const double crRHS200 = crRHS199*crRHS50;
const double crRHS201 = crRHS172*crRHS200;
const double crRHS202 = crRHS176*crRHS52 + crRHS188;
const double crRHS203 = crRHS202*crRHS47;
const double crRHS204 = DN(1,1)*crRHS47;
const double crRHS205 = crRHS204*rho;
const double crRHS206 = crRHS176*crRHS47;
const double crRHS207 = crRHS149*crRHS199;
const double crRHS208 = crRHS115*crRHS207;
const double crRHS209 = crRHS172*crRHS207;
const double crRHS210 = DN(1,0)*crRHS47;
const double crRHS211 = N[2]*rho;
const double crRHS212 = rho*(DN(2,0)*crRHS40 + DN(2,1)*crRHS44);
const double crRHS213 = N[2]*crRHS3;
const double crRHS214 = crRHS213*crRHS48;
const double crRHS215 = N[2]*crRHS20;
const double crRHS216 = crRHS215*crRHS53;
const double crRHS217 = N[2]*crRHS78;
const double crRHS218 = crRHS217*crRHS76;
const double crRHS219 = crRHS213*crRHS33;
const double crRHS220 = crRHS219*crRHS83;
const double crRHS221 = crRHS219*crRHS88;
const double crRHS222 = N[2]*crRHS33;
const double crRHS223 = DN(2,0)*crRHS94 + DN(2,1)*crRHS95 + bdf0*crRHS222 + crRHS213;
const double crRHS224 = crRHS211*crRHS26 + crRHS223;
const double crRHS225 = crRHS224*crRHS47;
const double crRHS226 = N[2]*crRHS102;
const double crRHS227 = crRHS226*crRHS83;
const double crRHS228 = crRHS101*crRHS227;
const double crRHS229 = crRHS226*crRHS88;
const double crRHS230 = crRHS106*crRHS229;
const double crRHS231 = crRHS122*crRHS213*crRHS4;
const double crRHS232 = crRHS213*crRHS28;
const double crRHS233 = crRHS125*crRHS232;
const double crRHS234 = N[2]*crRHS120;
const double crRHS235 = crRHS234*crRHS50;
const double crRHS236 = crRHS172*crRHS235;
const double crRHS237 = crRHS211*crRHS52 + crRHS223;
const double crRHS238 = crRHS237*crRHS47;
const double crRHS239 = DN(2,1)*crRHS47;
const double crRHS240 = crRHS239*rho;
const double crRHS241 = crRHS211*crRHS47;
const double crRHS242 = crRHS149*crRHS234;
const double crRHS243 = crRHS115*crRHS242;
const double crRHS244 = crRHS172*crRHS242;
const double crRHS245 = DN(2,0)*crRHS47;
rRHS[0]+=-gauss_weight*(DN(0,0)*crRHS0 + 1.0*DN(0,0)*crRHS114*crRHS36*crRHS4*rho + 1.0*DN(0,0)*crRHS115*crRHS28*crRHS36*rho + DN(0,0)*crRHS20*crRHS25 + DN(0,0)*stress_adj[0] - DN(0,1)*crRHS10 + DN(0,1)*stress_adj[2] + 1.0*N[0]*bdf1*crRHS55*crRHS65*rho*time_coeff + 1.0*N[0]*bdf2*crRHS66*crRHS75*rho*time_coeff + N[0]*crRHS11*crRHS12*crRHS13 + N[0]*crRHS11*crRHS13*crRHS14*functional_weights[6] + 1.0*N[0]*crRHS114*crRHS119*crRHS32*crRHS40*crRHS93*inverse_speed*rho*stab_c2 + 1.0*N[0]*crRHS114*crRHS18*crRHS36*rho + 1.0*N[0]*crRHS115*crRHS119*crRHS31*crRHS32*crRHS40*inverse_speed*rho*stab_c2 + 1.0*N[0]*crRHS115*crRHS36*crRHS90*rho + N[0]*crRHS17*rho*time_coeff + 1.0*N[0]*crRHS27*crRHS31*crRHS36*rho + N[0]*crRHS3*crRHS4 + 2.0*N[0]*crRHS3*crRHS5*functional_weights[0] + N[0]*crRHS30*rho - crRHS1*crRHS2 - crRHS100*crRHS99 - crRHS104*crRHS109 - crRHS105*crRHS81 - crRHS107*crRHS110 - crRHS108*crRHS86 - crRHS112*crRHS99 - crRHS115*crRHS129*crRHS135 - crRHS118*crRHS99 - crRHS121*crRHS123 - crRHS121*crRHS126 - crRHS127*crRHS132 - crRHS131*crRHS134 - crRHS132*crRHS133 - crRHS29*crRHS49 - crRHS29*crRHS80 + 1.0*crRHS36*crRHS93*crRHS98 - crRHS4*crRHS45 - crRHS50*crRHS54 - crRHS79*crRHS92 - crRHS81*crRHS85 - crRHS86*crRHS89 + 4.0*functional_weights[1]*mu*(DN(0,0)*crRHS15 + DN(0,1)*crRHS16));
rRHS[1]+=-gauss_weight*(DN(0,0)*crRHS10 + DN(0,0)*stress_adj[2] + DN(0,1)*crRHS0 + DN(0,1)*crRHS145 + DN(0,1)*stress_adj[1] + N[0]*crRHS139*crRHS140 + N[0]*crRHS139*crRHS141 - crRHS104*crRHS160 - crRHS105*crRHS153 - crRHS107*crRHS161 - crRHS108*crRHS154 + crRHS114*crRHS116*crRHS165 + crRHS115*crRHS165*crRHS19 - crRHS123*crRHS171 + crRHS124 - crRHS126*crRHS171 + crRHS127*crRHS164 - crRHS127*crRHS173 + crRHS133*crRHS164 - crRHS133*crRHS173 - crRHS135*crRHS170 - crRHS136*crRHS2 + crRHS137*crRHS138*crRHS46 + crRHS143*(DN(0,0)*crRHS16 + DN(0,1)*crRHS142) + crRHS144*crRHS96 - crRHS146*crRHS49 - crRHS146*crRHS80 + crRHS147*crRHS2 + crRHS148*crRHS2 - crRHS149*crRHS54 + crRHS150*crRHS151*crRHS82 + crRHS151*crRHS152*crRHS87 - crRHS153*crRHS85 - crRHS154*crRHS89 - crRHS155*crRHS79 + crRHS156*crRHS157 - crRHS158*crRHS159 - crRHS158*crRHS162 - crRHS158*crRHS166 + crRHS167*crRHS168 - crRHS168*crRHS174 + crRHS169*crRHS170 - crRHS28*crRHS45);
rRHS[2]+=gauss_weight*(1.0*DN(0,0)*crRHS36*crRHS93 + 1.0*DN(0,1)*crRHS31*crRHS36 - crRHS100*crRHS175 - crRHS118*crRHS175 - crRHS159*crRHS163 - crRHS162*crRHS163 - crRHS163*crRHS166 - crRHS175*crRHS4*crRHS76*rho - crRHS51);
rRHS[3]+=-gauss_weight*(DN(1,0)*crRHS0 + 1.0*DN(1,0)*crRHS114*crRHS36*crRHS4*rho + 1.0*DN(1,0)*crRHS115*crRHS28*crRHS36*rho + DN(1,0)*crRHS20*crRHS25 + DN(1,0)*stress_adj[0] - DN(1,1)*crRHS10 + DN(1,1)*stress_adj[2] + 1.0*N[1]*bdf1*crRHS55*crRHS65*rho*time_coeff + 1.0*N[1]*bdf2*crRHS66*crRHS75*rho*time_coeff + N[1]*crRHS11*crRHS12*crRHS13 + N[1]*crRHS11*crRHS13*crRHS14*functional_weights[6] + 1.0*N[1]*crRHS114*crRHS119*crRHS32*crRHS40*crRHS93*inverse_speed*rho*stab_c2 + 1.0*N[1]*crRHS114*crRHS18*crRHS36*rho + 1.0*N[1]*crRHS115*crRHS119*crRHS31*crRHS32*crRHS40*inverse_speed*rho*stab_c2 + 1.0*N[1]*crRHS115*crRHS36*crRHS90*rho + N[1]*crRHS17*rho*time_coeff + 1.0*N[1]*crRHS27*crRHS31*crRHS36*rho + N[1]*crRHS3*crRHS4 + 2.0*N[1]*crRHS3*crRHS5*functional_weights[0] + N[1]*crRHS30*rho - crRHS1*crRHS176 - crRHS100*crRHS190 - crRHS109*crRHS192 - crRHS110*crRHS194 - crRHS112*crRHS190 - crRHS115*crRHS135*crRHS200 - crRHS118*crRHS190 - crRHS121*crRHS196 - crRHS121*crRHS198 - crRHS127*crRHS201 - crRHS133*crRHS201 - crRHS174*crRHS200 - crRHS177*crRHS4 - crRHS179*crRHS29 - crRHS181*crRHS50 - crRHS182*crRHS92 - crRHS183*crRHS29 - crRHS185*crRHS81 - crRHS186*crRHS86 + 1.0*crRHS189*crRHS36*crRHS93 - crRHS193*crRHS81 - crRHS195*crRHS86 + 4.0*functional_weights[1]*mu*(DN(1,0)*crRHS15 + DN(1,1)*crRHS16));
rRHS[4]+=-gauss_weight*(DN(1,0)*crRHS10 + DN(1,0)*stress_adj[2] + DN(1,1)*crRHS0 + DN(1,1)*crRHS145 + DN(1,1)*stress_adj[1] + N[1]*crRHS139*crRHS140 + N[1]*crRHS139*crRHS141 + crRHS114*crRHS116*crRHS206 + crRHS115*crRHS19*crRHS206 + crRHS127*crRHS205 - crRHS127*crRHS209 + crRHS133*crRHS205 - crRHS133*crRHS209 - crRHS135*crRHS208 - crRHS136*crRHS176 + crRHS137*crRHS138*crRHS178 + crRHS143*(DN(1,0)*crRHS16 + DN(1,1)*crRHS142) + crRHS144*crRHS187 - crRHS146*crRHS179 - crRHS146*crRHS183 + crRHS147*crRHS176 + crRHS148*crRHS176 - crRHS149*crRHS181 + crRHS150*crRHS187*crRHS83 + crRHS152*crRHS187*crRHS88 - crRHS153*crRHS185 - crRHS153*crRHS193 - crRHS154*crRHS186 - crRHS154*crRHS195 - crRHS155*crRHS182 + crRHS157*crRHS202 - crRHS159*crRHS203 - crRHS160*crRHS192 - crRHS161*crRHS194 - crRHS162*crRHS203 - crRHS166*crRHS203 + crRHS167*crRHS207 + crRHS169*crRHS208 - crRHS171*crRHS196 - crRHS171*crRHS198 - crRHS174*crRHS207 - crRHS177*crRHS28 + crRHS197);
rRHS[5]+=gauss_weight*(1.0*DN(1,0)*crRHS36*crRHS93 + 1.0*DN(1,1)*crRHS31*crRHS36 - crRHS100*crRHS210 - crRHS112*crRHS210 - crRHS118*crRHS210 - crRHS159*crRHS204 - crRHS162*crRHS204 - crRHS166*crRHS204 - crRHS180);
rRHS[6]+=-gauss_weight*(DN(2,0)*crRHS0 + 1.0*DN(2,0)*crRHS114*crRHS36*crRHS4*rho + 1.0*DN(2,0)*crRHS115*crRHS28*crRHS36*rho + DN(2,0)*crRHS20*crRHS25 + DN(2,0)*stress_adj[0] - DN(2,1)*crRHS10 + DN(2,1)*stress_adj[2] + 1.0*N[2]*bdf1*crRHS55*crRHS65*rho*time_coeff + 1.0*N[2]*bdf2*crRHS66*crRHS75*rho*time_coeff + N[2]*crRHS11*crRHS12*crRHS13 + N[2]*crRHS11*crRHS13*crRHS14*functional_weights[6] + 1.0*N[2]*crRHS114*crRHS119*crRHS32*crRHS40*crRHS93*inverse_speed*rho*stab_c2 + 1.0*N[2]*crRHS114*crRHS18*crRHS36*rho + 1.0*N[2]*crRHS115*crRHS119*crRHS31*crRHS32*crRHS40*inverse_speed*rho*stab_c2 + 1.0*N[2]*crRHS115*crRHS36*crRHS90*rho + N[2]*crRHS17*rho*time_coeff + 1.0*N[2]*crRHS27*crRHS31*crRHS36*rho + N[2]*crRHS3*crRHS4 + 2.0*N[2]*crRHS3*crRHS5*functional_weights[0] + N[2]*crRHS30*rho - crRHS1*crRHS211 - crRHS100*crRHS225 - crRHS109*crRHS227 - crRHS110*crRHS229 - crRHS112*crRHS225 - crRHS115*crRHS135*crRHS235 - crRHS118*crRHS225 - crRHS121*crRHS231 - crRHS121*crRHS233 - crRHS127*crRHS236 - crRHS133*crRHS236 - crRHS174*crRHS235 - crRHS212*crRHS4 - crRHS214*crRHS29 - crRHS216*crRHS50 - crRHS217*crRHS92 - crRHS218*crRHS29 - crRHS220*crRHS81 - crRHS221*crRHS86 + 1.0*crRHS224*crRHS36*crRHS93 - crRHS228*crRHS81 - crRHS230*crRHS86 + 4.0*functional_weights[1]*mu*(DN(2,0)*crRHS15 + DN(2,1)*crRHS16));
rRHS[7]+=-gauss_weight*(DN(2,0)*crRHS10 + DN(2,0)*stress_adj[2] + DN(2,1)*crRHS0 + DN(2,1)*crRHS145 + DN(2,1)*stress_adj[1] + N[2]*crRHS139*crRHS140 + N[2]*crRHS139*crRHS141 + crRHS114*crRHS116*crRHS241 + crRHS115*crRHS19*crRHS241 + crRHS127*crRHS240 - crRHS127*crRHS244 + crRHS133*crRHS240 - crRHS133*crRHS244 - crRHS135*crRHS243 - crRHS136*crRHS211 + crRHS137*crRHS138*crRHS213 + crRHS143*(DN(2,0)*crRHS16 + DN(2,1)*crRHS142) + crRHS144*crRHS222 - crRHS146*crRHS214 - crRHS146*crRHS218 + crRHS147*crRHS211 + crRHS148*crRHS211 - crRHS149*crRHS216 + crRHS150*crRHS222*crRHS83 + crRHS152*crRHS222*crRHS88 - crRHS153*crRHS220 - crRHS153*crRHS228 - crRHS154*crRHS221 - crRHS154*crRHS230 - crRHS155*crRHS217 + crRHS157*crRHS237 - crRHS159*crRHS238 - crRHS160*crRHS227 - crRHS161*crRHS229 - crRHS162*crRHS238 - crRHS166*crRHS238 + crRHS167*crRHS242 + crRHS169*crRHS243 - crRHS171*crRHS231 - crRHS171*crRHS233 - crRHS174*crRHS242 - crRHS212*crRHS28 + crRHS232);
rRHS[8]+=gauss_weight*(1.0*DN(2,0)*crRHS36*crRHS93 + 1.0*DN(2,1)*crRHS31*crRHS36 - crRHS100*crRHS245 - crRHS112*crRHS245 - crRHS118*crRHS245 - crRHS159*crRHS239 - crRHS162*crRHS239 - crRHS166*crRHS239 - crRHS215);

}

template <>
void FluidTopologyOptimizationElement<FluidTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointRHSContributionAdjoint(
    FluidTopologyOptimizationElementData<3,4,true>& rData,
    VectorType& rRHS)
{
    const double rho = rData.Density;
    const double mu = rData.EffectiveViscosity;
    // const array_1d<double,4>& c = rData.SoundVelocity;

    const array_1d<double,4> alpha = rData.Resistance;

    const double h = rData.ElementSize;
    

    const double bdf0 = rData.bdf0;
    const double bdf1 = rData.bdf1;
    const double bdf2 = rData.bdf2;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dt = rData.DeltaTime;
    const double dyn_tau = rData.DynamicTau;
    const auto& acceleration = rData.PrimalAcceleration;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;


    // Stabilization parameters
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    Vector functional_weights = rData.Functional_Weights; //  functional terms weights

    const BoundedMatrix<double,3,4>& v_adj = rData.Velocity_adj;
    const BoundedMatrix<double,3,4>& vn_adj = rData.Velocity_adj_OldStep1;
    const BoundedMatrix<double,3,4>& vnn_adj = rData.Velocity_adj_OldStep2;
    const BoundedMatrix<double,3,4>& vmesh_adj = rData.MeshVelocity_adj;
    const BoundedMatrix<double,3,4> v_conv_ns = rData.Convection_velocity_adj; // CONVECTIVE VELOCITY FOR THE ADJOINT IS THE PRIMAL NS SOLUTION
    const auto& mesh_velocity = rData.MeshVelocity;
    const auto& p = rData.Pressure;
    const auto& f = rData.BodyForce;
    const double speed = RelativeSpeed(rData);
    const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;
    const BoundedMatrix<double,3,4>& f_adj = rData.BodyForce_adj;
    const array_1d<double,4>& p_adj = rData.Pressure_adj;
    const auto& vn = rData.Velocity_OldStep1;
    const auto& vnn = rData.Velocity_OldStep2;
    const auto& pn_adj = rData.Pressure_adj_OldStep1;
    const auto& pnn_adj = rData.Pressure_adj_OldStep2;
    const BoundedMatrix<double,3,4> functional_v = rData.Functional_derivative_velocity;
    const array_1d<double,4>& functional_t = rData.Functional_derivative_transport_scalar;
    const array_1d<double,4>& functional_t_adj = rData.Functional_derivative_transport_scalar_adj;
    const array_1d<double,4> t_ConvCoeff = rData.TransportCouplingConvectionCoefficient;
    const array_1d<double,6>& stress_adj = rData.ShearStress;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT NAVIER-STOKES ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*p_adj[0] + N[1]*p_adj[1] + N[2]*p_adj[2] + N[3]*p_adj[3];
const double crRHS1 = N[0]*f_adj(0,0) + N[1]*f_adj(1,0) + N[2]*f_adj(2,0) + N[3]*f_adj(3,0);
const double crRHS2 = N[0]*rho;
const double crRHS3 = N[0]*alpha[0] + N[1]*alpha[1] + N[2]*alpha[2] + N[3]*alpha[3];
const double crRHS4 = N[0]*v_adj(0,0) + N[1]*v_adj(1,0) + N[2]*v_adj(2,0) + N[3]*v_adj(3,0);
const double crRHS5 = N[0]*functional_v(0,0) + N[1]*functional_v(1,0) + N[2]*functional_v(2,0) + N[3]*functional_v(3,0);
const double crRHS6 = DN(0,0)*functional_t[0] + DN(1,0)*functional_t[1] + DN(2,0)*functional_t[2] + DN(3,0)*functional_t[3];
const double crRHS7 = N[0]*functional_t_adj[0] + N[1]*functional_t_adj[1] + N[2]*functional_t_adj[2] + N[3]*functional_t_adj[3];
const double crRHS8 = N[0]*t_ConvCoeff[0] + N[1]*t_ConvCoeff[1] + N[2]*t_ConvCoeff[2] + N[3]*t_ConvCoeff[3];
const double crRHS9 = N[0]*functional_t[0] + N[1]*functional_t[1] + N[2]*functional_t[2] + N[3]*functional_t[3];
const double crRHS10 = N[0]*(bdf0*v_adj(0,0) + bdf1*vn_adj(0,0) + bdf2*vnn_adj(0,0)) + N[1]*(bdf0*v_adj(1,0) + bdf1*vn_adj(1,0) + bdf2*vnn_adj(1,0)) + N[2]*(bdf0*v_adj(2,0) + bdf1*vn_adj(2,0) + bdf2*vnn_adj(2,0)) + N[3]*(bdf0*v_adj(3,0) + bdf1*vn_adj(3,0) + bdf2*vnn_adj(3,0));
const double crRHS11 = DN(0,1)*functional_v(0,0);
const double crRHS12 = DN(1,1)*functional_v(1,0);
const double crRHS13 = DN(2,1)*functional_v(2,0);
const double crRHS14 = DN(3,1)*functional_v(3,0);
const double crRHS15 = DN(0,0)*functional_v(0,1) + DN(1,0)*functional_v(1,1) + DN(2,0)*functional_v(2,1) + DN(3,0)*functional_v(3,1);
const double crRHS16 = -crRHS11 - crRHS12 - crRHS13 - crRHS14 + crRHS15;
const double crRHS17 = DN(0,2)*functional_v(0,0);
const double crRHS18 = DN(1,2)*functional_v(1,0);
const double crRHS19 = DN(2,2)*functional_v(2,0);
const double crRHS20 = DN(3,2)*functional_v(3,0);
const double crRHS21 = DN(0,0)*functional_v(0,2) + DN(1,0)*functional_v(1,2) + DN(2,0)*functional_v(2,2) + DN(3,0)*functional_v(3,2);
const double crRHS22 = -crRHS17 - crRHS18 - crRHS19 - crRHS20 + crRHS21;
const double crRHS23 = 2.0*functional_weights[2]*mu;
const double crRHS24 = DN(0,0)*v_conv_ns(0,1) + DN(1,0)*v_conv_ns(1,1) + DN(2,0)*v_conv_ns(2,1) + DN(3,0)*v_conv_ns(3,1);
const double crRHS25 = DN(0,1)*p_adj[0] + DN(1,1)*p_adj[1] + DN(2,1)*p_adj[2] + DN(3,1)*p_adj[3];
const double crRHS26 = 1.0/h;
const double crRHS27 = rho*stab_c2;
const double crRHS28 = crRHS27*speed;
const double crRHS29 = crRHS3*stab_c3;
const double crRHS30 = rho*time_coeff;
const double crRHS31 = crRHS29 + crRHS30*dyn_tau/dt + mu*stab_c1/pow(h, 2);
const double crRHS32 = crRHS26*crRHS28 + crRHS31;
const double crRHS33 = 1.0/crRHS32;
const double crRHS34 = DN(0,0)*v_conv_ns(0,2) + DN(1,0)*v_conv_ns(1,2) + DN(2,0)*v_conv_ns(2,2) + DN(3,0)*v_conv_ns(3,2);
const double crRHS35 = DN(0,2)*p_adj[0] + DN(1,2)*p_adj[1] + DN(2,2)*p_adj[2] + DN(3,2)*p_adj[3];
const double crRHS36 = h/stab_c1;
const double crRHS37 = crRHS36*(crRHS28 + crRHS29*h) + mu;
const double crRHS38 = DN(0,0)*v_adj(0,0) + DN(1,0)*v_adj(1,0) + DN(2,0)*v_adj(2,0) + DN(3,0)*v_adj(3,0);
const double crRHS39 = DN(0,1)*v_adj(0,1) + DN(1,1)*v_adj(1,1) + DN(2,1)*v_adj(2,1) + DN(3,1)*v_adj(3,1);
const double crRHS40 = DN(0,2)*v_adj(0,2) + DN(1,2)*v_adj(1,2) + DN(2,2)*v_adj(2,2) + DN(3,2)*v_adj(3,2);
const double crRHS41 = crRHS38 + crRHS39 + crRHS40;
const double crRHS42 = 1.0*DN(0,0)*functional_v(0,0) + 1.0*DN(1,0)*functional_v(1,0) + 1.0*DN(2,0)*functional_v(2,0) + 1.0*DN(3,0)*functional_v(3,0);
const double crRHS43 = 0.5*crRHS11 + 0.5*crRHS12 + 0.5*crRHS13 + 0.5*crRHS14 + 0.5*crRHS15;
const double crRHS44 = crRHS17 + crRHS18 + crRHS19 + crRHS20 + crRHS21;
const double crRHS45 = 0.5*DN(0,2);
const double crRHS46 = N[0]*v_adj(0,1) + N[1]*v_adj(1,1) + N[2]*v_adj(2,1) + N[3]*v_adj(3,1);
const double crRHS47 = crRHS24*crRHS46;
const double crRHS48 = N[0]*crRHS3;
const double crRHS49 = 1.0*crRHS33;
const double crRHS50 = crRHS49*rho;
const double crRHS51 = crRHS48*crRHS50;
const double crRHS52 = N[0]*v_adj(0,2) + N[1]*v_adj(1,2) + N[2]*v_adj(2,2) + N[3]*v_adj(3,2);
const double crRHS53 = crRHS34*crRHS52;
const double crRHS54 = DN(0,0)*v_conv_ns(0,0) + DN(1,0)*v_conv_ns(1,0) + DN(2,0)*v_conv_ns(2,0) + DN(3,0)*v_conv_ns(3,0);
const double crRHS55 = crRHS4*crRHS54 + crRHS47 + crRHS53;
const double crRHS56 = mesh_velocity(0,0) - v_conv_ns(0,0);
const double crRHS57 = mesh_velocity(1,0) - v_conv_ns(1,0);
const double crRHS58 = mesh_velocity(2,0) - v_conv_ns(2,0);
const double crRHS59 = mesh_velocity(3,0) - v_conv_ns(3,0);
const double crRHS60 = N[0]*crRHS56 + N[1]*crRHS57 + N[2]*crRHS58 + N[3]*crRHS59;
const double crRHS61 = mesh_velocity(0,1) - v_conv_ns(0,1);
const double crRHS62 = mesh_velocity(1,1) - v_conv_ns(1,1);
const double crRHS63 = mesh_velocity(2,1) - v_conv_ns(2,1);
const double crRHS64 = mesh_velocity(3,1) - v_conv_ns(3,1);
const double crRHS65 = N[0]*crRHS61 + N[1]*crRHS62 + N[2]*crRHS63 + N[3]*crRHS64;
const double crRHS66 = mesh_velocity(0,2) - v_conv_ns(0,2);
const double crRHS67 = mesh_velocity(1,2) - v_conv_ns(1,2);
const double crRHS68 = mesh_velocity(2,2) - v_conv_ns(2,2);
const double crRHS69 = mesh_velocity(3,2) - v_conv_ns(3,2);
const double crRHS70 = N[0]*crRHS66 + N[1]*crRHS67 + N[2]*crRHS68 + N[3]*crRHS69;
const double crRHS71 = rho*(DN(0,0)*crRHS60 + DN(0,1)*crRHS65 + DN(0,2)*crRHS70);
const double crRHS72 = crRHS60*inverse_speed;
const double crRHS73 = N[0]*crRHS41;
const double crRHS74 = DN(0,1)*v_conv_ns(0,1) + DN(1,1)*v_conv_ns(1,1) + DN(2,1)*v_conv_ns(2,1) + DN(3,1)*v_conv_ns(3,1);
const double crRHS75 = DN(0,2)*v_conv_ns(0,2) + DN(1,2)*v_conv_ns(1,2) + DN(2,2)*v_conv_ns(2,2) + DN(3,2)*v_conv_ns(3,2);
const double crRHS76 = crRHS27*crRHS36*(crRHS54 + crRHS74 + crRHS75);
const double crRHS77 = crRHS73*crRHS76;
const double crRHS78 = DN(0,0)*pn_adj[0] + DN(1,0)*pn_adj[1] + DN(2,0)*pn_adj[2] + DN(3,0)*pn_adj[3];
const double crRHS79 = mesh_velocity(0,0) - vn(0,0);
const double crRHS80 = mesh_velocity(1,0) - vn(1,0);
const double crRHS81 = mesh_velocity(2,0) - vn(2,0);
const double crRHS82 = mesh_velocity(3,0) - vn(3,0);
const double crRHS83 = N[0]*crRHS79 + N[1]*crRHS80 + N[2]*crRHS81 + N[3]*crRHS82;
const double crRHS84 = mesh_velocity(0,1) - vn(0,1);
const double crRHS85 = mesh_velocity(1,1) - vn(1,1);
const double crRHS86 = mesh_velocity(2,1) - vn(2,1);
const double crRHS87 = mesh_velocity(3,1) - vn(3,1);
const double crRHS88 = N[0]*crRHS84 + N[1]*crRHS85 + N[2]*crRHS86 + N[3]*crRHS87;
const double crRHS89 = mesh_velocity(0,2) - vn(0,2);
const double crRHS90 = mesh_velocity(1,2) - vn(1,2);
const double crRHS91 = mesh_velocity(2,2) - vn(2,2);
const double crRHS92 = mesh_velocity(3,2) - vn(3,2);
const double crRHS93 = N[0]*crRHS89 + N[1]*crRHS90 + N[2]*crRHS91 + N[3]*crRHS92;
const double crRHS94 = crRHS26*crRHS27;
const double crRHS95 = 1.0/(crRHS31 + crRHS94*sqrt(pow(crRHS83, 2) + pow(crRHS88, 2) + pow(crRHS93, 2)));
const double crRHS96 = DN(0,0)*pnn_adj[0] + DN(1,0)*pnn_adj[1] + DN(2,0)*pnn_adj[2] + DN(3,0)*pnn_adj[3];
const double crRHS97 = mesh_velocity(0,0) - vnn(0,0);
const double crRHS98 = mesh_velocity(1,0) - vnn(1,0);
const double crRHS99 = mesh_velocity(2,0) - vnn(2,0);
const double crRHS100 = mesh_velocity(3,0) - vnn(3,0);
const double crRHS101 = N[0]*crRHS97 + N[1]*crRHS98 + N[2]*crRHS99 + N[3]*crRHS100;
const double crRHS102 = mesh_velocity(0,1) - vnn(0,1);
const double crRHS103 = mesh_velocity(1,1) - vnn(1,1);
const double crRHS104 = mesh_velocity(2,1) - vnn(2,1);
const double crRHS105 = mesh_velocity(3,1) - vnn(3,1);
const double crRHS106 = N[0]*crRHS102 + N[1]*crRHS103 + N[2]*crRHS104 + N[3]*crRHS105;
const double crRHS107 = mesh_velocity(0,2) - vnn(0,2);
const double crRHS108 = mesh_velocity(1,2) - vnn(1,2);
const double crRHS109 = mesh_velocity(2,2) - vnn(2,2);
const double crRHS110 = mesh_velocity(3,2) - vnn(3,2);
const double crRHS111 = N[0]*crRHS107 + N[1]*crRHS108 + N[2]*crRHS109 + N[3]*crRHS110;
const double crRHS112 = 1.0/(crRHS31 + crRHS94*sqrt(pow(crRHS101, 2) + pow(crRHS106, 2) + pow(crRHS111, 2)));
const double crRHS113 = DN(0,0)*crRHS56 + DN(0,1)*crRHS61 + DN(0,2)*crRHS66 + DN(1,0)*crRHS57 + DN(1,1)*crRHS62 + DN(1,2)*crRHS67 + DN(2,0)*crRHS58 + DN(2,1)*crRHS63 + DN(2,2)*crRHS68 + DN(3,0)*crRHS59 + DN(3,1)*crRHS64 + DN(3,2)*crRHS69;
const double crRHS114 = pow(rho, 2);
const double crRHS115 = crRHS114*crRHS49;
const double crRHS116 = N[0]*crRHS115;
const double crRHS117 = crRHS113*crRHS116;
const double crRHS118 = N[0]*vn_adj(0,0) + N[1]*vn_adj(1,0) + N[2]*vn_adj(2,0) + N[3]*vn_adj(3,0);
const double crRHS119 = bdf1*crRHS95;
const double crRHS120 = 1.0*crRHS119;
const double crRHS121 = crRHS30*crRHS48;
const double crRHS122 = crRHS120*crRHS121;
const double crRHS123 = N[0]*vnn_adj(0,0) + N[1]*vnn_adj(1,0) + N[2]*vnn_adj(2,0) + N[3]*vnn_adj(3,0);
const double crRHS124 = bdf2*crRHS112;
const double crRHS125 = 1.0*crRHS124;
const double crRHS126 = crRHS121*crRHS125;
const double crRHS127 = DN(0,0)*p_adj[0] + DN(1,0)*p_adj[1] + DN(2,0)*p_adj[2] + DN(3,0)*p_adj[3];
const double crRHS128 = rho*(-N[0]*crRHS56 - N[1]*crRHS57 - N[2]*crRHS58 - N[3]*crRHS59);
const double crRHS129 = rho*(-N[0]*crRHS61 - N[1]*crRHS62 - N[2]*crRHS63 - N[3]*crRHS64);
const double crRHS130 = rho*(-N[0]*crRHS66 - N[1]*crRHS67 - N[2]*crRHS68 - N[3]*crRHS69);
const double crRHS131 = crRHS2*time_coeff;
const double crRHS132 = DN(0,0)*crRHS128 + DN(0,1)*crRHS129 + DN(0,2)*crRHS130 + bdf0*crRHS131 + crRHS48;
const double crRHS133 = crRHS132 + crRHS2*crRHS54;
const double crRHS134 = DN(0,0)*v_adj(0,1) + DN(1,0)*v_adj(1,1) + DN(2,0)*v_adj(2,1) + DN(3,0)*v_adj(3,1);
const double crRHS135 = DN(0,2)*v_adj(0,1) + DN(1,2)*v_adj(1,1) + DN(2,2)*v_adj(2,1) + DN(3,2)*v_adj(3,1);
const double crRHS136 = crRHS134*crRHS60 + crRHS135*crRHS70 + crRHS39*crRHS65;
const double crRHS137 = crRHS116*crRHS136;
const double crRHS138 = DN(0,0)*v_adj(0,2) + DN(1,0)*v_adj(1,2) + DN(2,0)*v_adj(2,2) + DN(3,0)*v_adj(3,2);
const double crRHS139 = DN(0,1)*v_adj(0,2) + DN(1,1)*v_adj(1,2) + DN(2,1)*v_adj(2,2) + DN(3,1)*v_adj(3,2);
const double crRHS140 = crRHS138*crRHS60 + crRHS139*crRHS65 + crRHS40*crRHS70;
const double crRHS141 = crRHS116*crRHS140;
const double crRHS142 = crRHS133*crRHS49;
const double crRHS143 = crRHS3*crRHS4;
const double crRHS144 = DN(0,0)*crRHS79 + DN(0,1)*crRHS84 + DN(0,2)*crRHS89 + DN(1,0)*crRHS80 + DN(1,1)*crRHS85 + DN(1,2)*crRHS90 + DN(2,0)*crRHS81 + DN(2,1)*crRHS86 + DN(2,2)*crRHS91 + DN(3,0)*crRHS82 + DN(3,1)*crRHS87 + DN(3,2)*crRHS92;
const double crRHS145 = crRHS114*time_coeff;
const double crRHS146 = N[0]*crRHS145;
const double crRHS147 = crRHS120*crRHS146;
const double crRHS148 = crRHS144*crRHS147;
const double crRHS149 = DN(0,0)*crRHS97 + DN(0,1)*crRHS102 + DN(0,2)*crRHS107 + DN(1,0)*crRHS98 + DN(1,1)*crRHS103 + DN(1,2)*crRHS108 + DN(2,0)*crRHS99 + DN(2,1)*crRHS104 + DN(2,2)*crRHS109 + DN(3,0)*crRHS100 + DN(3,1)*crRHS105 + DN(3,2)*crRHS110;
const double crRHS150 = crRHS125*crRHS146;
const double crRHS151 = crRHS149*crRHS150;
const double crRHS152 = DN(0,1)*v_conv_ns(0,0) + DN(1,1)*v_conv_ns(1,0) + DN(2,1)*v_conv_ns(2,0) + DN(3,1)*v_conv_ns(3,0);
const double crRHS153 = DN(0,2)*v_conv_ns(0,0) + DN(1,2)*v_conv_ns(1,0) + DN(2,2)*v_conv_ns(2,0) + DN(3,2)*v_conv_ns(3,0);
const double crRHS154 = DN(0,0)*p[0] + DN(1,0)*p[1] + DN(2,0)*p[2] + DN(3,0)*p[3] + crRHS128*crRHS54 + crRHS129*crRHS152 + crRHS130*crRHS153 + crRHS3*(N[0]*v_conv_ns(0,0) + N[1]*v_conv_ns(1,0) + N[2]*v_conv_ns(2,0) + N[3]*v_conv_ns(3,0)) + crRHS30*(N[0]*acceleration(0,0) + N[1]*acceleration(1,0) + N[2]*acceleration(2,0) + N[3]*acceleration(3,0)) - rho*(N[0]*f(0,0) + N[1]*f(1,0) + N[2]*f(2,0) + N[3]*f(3,0));
const double crRHS155 = DN(0,2)*v_conv_ns(0,1) + DN(1,2)*v_conv_ns(1,1) + DN(2,2)*v_conv_ns(2,1) + DN(3,2)*v_conv_ns(3,1);
const double crRHS156 = DN(0,1)*p[0] + DN(1,1)*p[1] + DN(2,1)*p[2] + DN(3,1)*p[3] + crRHS128*crRHS24 + crRHS129*crRHS74 + crRHS130*crRHS155 + crRHS3*(N[0]*v_conv_ns(0,1) + N[1]*v_conv_ns(1,1) + N[2]*v_conv_ns(2,1) + N[3]*v_conv_ns(3,1)) + crRHS30*(N[0]*acceleration(0,1) + N[1]*acceleration(1,1) + N[2]*acceleration(2,1) + N[3]*acceleration(3,1)) - rho*(N[0]*f(0,1) + N[1]*f(1,1) + N[2]*f(2,1) + N[3]*f(3,1));
const double crRHS157 = DN(0,1)*v_conv_ns(0,2) + DN(1,1)*v_conv_ns(1,2) + DN(2,1)*v_conv_ns(2,2) + DN(3,1)*v_conv_ns(3,2);
const double crRHS158 = DN(0,2)*p[0] + DN(1,2)*p[1] + DN(2,2)*p[2] + DN(3,2)*p[3] + crRHS128*crRHS34 + crRHS129*crRHS157 + crRHS130*crRHS75 + crRHS3*(N[0]*v_conv_ns(0,2) + N[1]*v_conv_ns(1,2) + N[2]*v_conv_ns(2,2) + N[3]*v_conv_ns(3,2)) + crRHS30*(N[0]*acceleration(0,2) + N[1]*acceleration(1,2) + N[2]*acceleration(2,2) + N[3]*acceleration(3,2)) - rho*(N[0]*f(0,2) + N[1]*f(1,2) + N[2]*f(2,2) + N[3]*f(3,2));
const double crRHS159 = crRHS83*(DN(0,0)*vn_adj(0,0) + DN(1,0)*vn_adj(1,0) + DN(2,0)*vn_adj(2,0) + DN(3,0)*vn_adj(3,0)) + crRHS88*(DN(0,1)*vn_adj(0,0) + DN(1,1)*vn_adj(1,0) + DN(2,1)*vn_adj(2,0) + DN(3,1)*vn_adj(3,0)) + crRHS93*(DN(0,2)*vn_adj(0,0) + DN(1,2)*vn_adj(1,0) + DN(2,2)*vn_adj(2,0) + DN(3,2)*vn_adj(3,0));
const double crRHS160 = crRHS101*(DN(0,0)*vnn_adj(0,0) + DN(1,0)*vnn_adj(1,0) + DN(2,0)*vnn_adj(2,0) + DN(3,0)*vnn_adj(3,0)) + crRHS106*(DN(0,1)*vnn_adj(0,0) + DN(1,1)*vnn_adj(1,0) + DN(2,1)*vnn_adj(2,0) + DN(3,1)*vnn_adj(3,0)) + crRHS111*(DN(0,2)*vnn_adj(0,0) + DN(1,2)*vnn_adj(1,0) + DN(2,2)*vnn_adj(2,0) + DN(3,2)*vnn_adj(3,0));
const double crRHS161 = crRHS113*rho;
const double crRHS162 = crRHS161*crRHS4;
const double crRHS163 = pow(crRHS32, -2);
const double crRHS164 = DN(0,1)*v_adj(0,0) + DN(1,1)*v_adj(1,0) + DN(2,1)*v_adj(2,0) + DN(3,1)*v_adj(3,0);
const double crRHS165 = DN(0,2)*v_adj(0,0) + DN(1,2)*v_adj(1,0) + DN(2,2)*v_adj(2,0) + DN(3,2)*v_adj(3,0);
const double crRHS166 = crRHS164*crRHS65 + crRHS165*crRHS70 + crRHS38*crRHS60;
const double crRHS167 = crRHS166*rho;
const double crRHS168 = 1.0*crRHS163;
const double crRHS169 = crRHS168*crRHS72;
const double crRHS170 = crRHS154*crRHS94;
const double crRHS171 = crRHS170*crRHS4*crRHS48;
const double crRHS172 = crRHS169*crRHS94;
const double crRHS173 = crRHS46*crRHS48;
const double crRHS174 = crRHS156*crRHS173;
const double crRHS175 = crRHS48*crRHS52;
const double crRHS176 = crRHS158*crRHS175;
const double crRHS177 = crRHS154*crRHS4;
const double crRHS178 = N[0]*crRHS168;
const double crRHS179 = crRHS114*crRHS26*stab_c2;
const double crRHS180 = crRHS178*crRHS179*crRHS72;
const double crRHS181 = crRHS113*crRHS180;
const double crRHS182 = crRHS156*crRHS46;
const double crRHS183 = crRHS158*crRHS52;
const double crRHS184 = crRHS154*crRHS166;
const double crRHS185 = crRHS136*crRHS156;
const double crRHS186 = crRHS140*crRHS158;
const double crRHS187 = N[0]*f_adj(0,1) + N[1]*f_adj(1,1) + N[2]*f_adj(2,1) + N[3]*f_adj(3,1);
const double crRHS188 = N[0]*functional_v(0,1) + N[1]*functional_v(1,1) + N[2]*functional_v(2,1) + N[3]*functional_v(3,1);
const double crRHS189 = 2.0*functional_weights[0];
const double crRHS190 = crRHS189*crRHS48;
const double crRHS191 = DN(0,1)*functional_t[0] + DN(1,1)*functional_t[1] + DN(2,1)*functional_t[2] + DN(3,1)*functional_t[3];
const double crRHS192 = crRHS7*crRHS8;
const double crRHS193 = N[0]*crRHS192;
const double crRHS194 = crRHS8*crRHS9*functional_weights[6];
const double crRHS195 = N[0]*crRHS194;
const double crRHS196 = N[0]*(bdf0*v_adj(0,1) + bdf1*vn_adj(0,1) + bdf2*vnn_adj(0,1)) + N[1]*(bdf0*v_adj(1,1) + bdf1*vn_adj(1,1) + bdf2*vnn_adj(1,1)) + N[2]*(bdf0*v_adj(2,1) + bdf1*vn_adj(2,1) + bdf2*vnn_adj(2,1)) + N[3]*(bdf0*v_adj(3,1) + bdf1*vn_adj(3,1) + bdf2*vnn_adj(3,1));
const double crRHS197 = crRHS37*crRHS41;
const double crRHS198 = DN(0,2)*functional_v(0,1);
const double crRHS199 = DN(1,2)*functional_v(1,1);
const double crRHS200 = DN(2,2)*functional_v(2,1);
const double crRHS201 = DN(3,2)*functional_v(3,1);
const double crRHS202 = DN(0,1)*functional_v(0,2) + DN(1,1)*functional_v(1,2) + DN(2,1)*functional_v(2,2) + DN(3,1)*functional_v(3,2);
const double crRHS203 = -crRHS198 - crRHS199 - crRHS200 - crRHS201 + crRHS202;
const double crRHS204 = crRHS127*crRHS49;
const double crRHS205 = crRHS2*crRHS204;
const double crRHS206 = crRHS35*crRHS49;
const double crRHS207 = 1.0*DN(0,1)*functional_v(0,1) + 1.0*DN(1,1)*functional_v(1,1) + 1.0*DN(2,1)*functional_v(2,1) + 1.0*DN(3,1)*functional_v(3,1);
const double crRHS208 = crRHS198 + crRHS199 + crRHS200 + crRHS201 + crRHS202;
const double crRHS209 = 4.0*functional_weights[1]*mu;
const double crRHS210 = crRHS152*crRHS4;
const double crRHS211 = crRHS157*crRHS52;
const double crRHS212 = crRHS210 + crRHS211 + crRHS46*crRHS74;
const double crRHS213 = crRHS77*inverse_speed;
const double crRHS214 = DN(0,1)*pn_adj[0] + DN(1,1)*pn_adj[1] + DN(2,1)*pn_adj[2] + DN(3,1)*pn_adj[3];
const double crRHS215 = 1.0*crRHS131;
const double crRHS216 = crRHS119*crRHS215;
const double crRHS217 = DN(0,1)*pnn_adj[0] + DN(1,1)*pnn_adj[1] + DN(2,1)*pnn_adj[2] + DN(3,1)*pnn_adj[3];
const double crRHS218 = crRHS124*crRHS215;
const double crRHS219 = N[0]*vn_adj(0,1) + N[1]*vn_adj(1,1) + N[2]*vn_adj(2,1) + N[3]*vn_adj(3,1);
const double crRHS220 = N[0]*vnn_adj(0,1) + N[1]*vnn_adj(1,1) + N[2]*vnn_adj(2,1) + N[3]*vnn_adj(3,1);
const double crRHS221 = crRHS132 + crRHS2*crRHS74;
const double crRHS222 = crRHS25*crRHS49;
const double crRHS223 = crRHS116*crRHS166;
const double crRHS224 = crRHS221*crRHS49;
const double crRHS225 = crRHS3*crRHS46;
const double crRHS226 = DN(0,1)*crRHS49;
const double crRHS227 = crRHS226*rho;
const double crRHS228 = crRHS2*crRHS49;
const double crRHS229 = crRHS154*crRHS228;
const double crRHS230 = crRHS156*crRHS228;
const double crRHS231 = crRHS158*crRHS228;
const double crRHS232 = crRHS83*(DN(0,0)*vn_adj(0,1) + DN(1,0)*vn_adj(1,1) + DN(2,0)*vn_adj(2,1) + DN(3,0)*vn_adj(3,1)) + crRHS88*(DN(0,1)*vn_adj(0,1) + DN(1,1)*vn_adj(1,1) + DN(2,1)*vn_adj(2,1) + DN(3,1)*vn_adj(3,1)) + crRHS93*(DN(0,2)*vn_adj(0,1) + DN(1,2)*vn_adj(1,1) + DN(2,2)*vn_adj(2,1) + DN(3,2)*vn_adj(3,1));
const double crRHS233 = crRHS101*(DN(0,0)*vnn_adj(0,1) + DN(1,0)*vnn_adj(1,1) + DN(2,0)*vnn_adj(2,1) + DN(3,0)*vnn_adj(3,1)) + crRHS106*(DN(0,1)*vnn_adj(0,1) + DN(1,1)*vnn_adj(1,1) + DN(2,1)*vnn_adj(2,1) + DN(3,1)*vnn_adj(3,1)) + crRHS111*(DN(0,2)*vnn_adj(0,1) + DN(1,2)*vnn_adj(1,1) + DN(2,2)*vnn_adj(2,1) + DN(3,2)*vnn_adj(3,1));
const double crRHS234 = crRHS161*crRHS46;
const double crRHS235 = crRHS127*crRHS170;
const double crRHS236 = crRHS178*inverse_speed;
const double crRHS237 = crRHS236*crRHS65;
const double crRHS238 = crRHS156*crRHS25;
const double crRHS239 = crRHS237*crRHS94;
const double crRHS240 = crRHS158*crRHS35;
const double crRHS241 = crRHS136*rho;
const double crRHS242 = crRHS168*inverse_speed;
const double crRHS243 = crRHS242*crRHS65;
const double crRHS244 = crRHS243*crRHS94;
const double crRHS245 = crRHS179*crRHS237;
const double crRHS246 = crRHS113*crRHS245;
const double crRHS247 = N[0]*f_adj(0,2) + N[1]*f_adj(1,2) + N[2]*f_adj(2,2) + N[3]*f_adj(3,2);
const double crRHS248 = N[0]*functional_v(0,2) + N[1]*functional_v(1,2) + N[2]*functional_v(2,2) + N[3]*functional_v(3,2);
const double crRHS249 = DN(0,2)*functional_t[0] + DN(1,2)*functional_t[1] + DN(2,2)*functional_t[2] + DN(3,2)*functional_t[3];
const double crRHS250 = N[0]*(bdf0*v_adj(0,2) + bdf1*vn_adj(0,2) + bdf2*vnn_adj(0,2)) + N[1]*(bdf0*v_adj(1,2) + bdf1*vn_adj(1,2) + bdf2*vnn_adj(1,2)) + N[2]*(bdf0*v_adj(2,2) + bdf1*vn_adj(2,2) + bdf2*vnn_adj(2,2)) + N[3]*(bdf0*v_adj(3,2) + bdf1*vn_adj(3,2) + bdf2*vnn_adj(3,2));
const double crRHS251 = 1.0*DN(0,2)*functional_v(0,2) + 1.0*DN(1,2)*functional_v(1,2) + 1.0*DN(2,2)*functional_v(2,2) + 1.0*DN(3,2)*functional_v(3,2);
const double crRHS252 = 0.5*crRHS44;
const double crRHS253 = 0.5*crRHS208;
const double crRHS254 = crRHS153*crRHS4;
const double crRHS255 = crRHS155*crRHS46;
const double crRHS256 = crRHS254 + crRHS255 + crRHS52*crRHS75;
const double crRHS257 = DN(0,2)*pn_adj[0] + DN(1,2)*pn_adj[1] + DN(2,2)*pn_adj[2] + DN(3,2)*pn_adj[3];
const double crRHS258 = DN(0,2)*pnn_adj[0] + DN(1,2)*pnn_adj[1] + DN(2,2)*pnn_adj[2] + DN(3,2)*pnn_adj[3];
const double crRHS259 = N[0]*vn_adj(0,2) + N[1]*vn_adj(1,2) + N[2]*vn_adj(2,2) + N[3]*vn_adj(3,2);
const double crRHS260 = N[0]*vnn_adj(0,2) + N[1]*vnn_adj(1,2) + N[2]*vnn_adj(2,2) + N[3]*vnn_adj(3,2);
const double crRHS261 = crRHS132 + crRHS2*crRHS75;
const double crRHS262 = crRHS261*crRHS49;
const double crRHS263 = crRHS3*crRHS52;
const double crRHS264 = DN(0,2)*crRHS49;
const double crRHS265 = crRHS264*rho;
const double crRHS266 = crRHS83*(DN(0,0)*vn_adj(0,2) + DN(1,0)*vn_adj(1,2) + DN(2,0)*vn_adj(2,2) + DN(3,0)*vn_adj(3,2)) + crRHS88*(DN(0,1)*vn_adj(0,2) + DN(1,1)*vn_adj(1,2) + DN(2,1)*vn_adj(2,2) + DN(3,1)*vn_adj(3,2)) + crRHS93*(DN(0,2)*vn_adj(0,2) + DN(1,2)*vn_adj(1,2) + DN(2,2)*vn_adj(2,2) + DN(3,2)*vn_adj(3,2));
const double crRHS267 = crRHS101*(DN(0,0)*vnn_adj(0,2) + DN(1,0)*vnn_adj(1,2) + DN(2,0)*vnn_adj(2,2) + DN(3,0)*vnn_adj(3,2)) + crRHS106*(DN(0,1)*vnn_adj(0,2) + DN(1,1)*vnn_adj(1,2) + DN(2,1)*vnn_adj(2,2) + DN(3,1)*vnn_adj(3,2)) + crRHS111*(DN(0,2)*vnn_adj(0,2) + DN(1,2)*vnn_adj(1,2) + DN(2,2)*vnn_adj(2,2) + DN(3,2)*vnn_adj(3,2));
const double crRHS268 = crRHS161*crRHS52;
const double crRHS269 = crRHS236*crRHS70;
const double crRHS270 = crRHS269*crRHS94;
const double crRHS271 = crRHS140*rho;
const double crRHS272 = crRHS242*crRHS70;
const double crRHS273 = crRHS272*crRHS94;
const double crRHS274 = crRHS179*crRHS269;
const double crRHS275 = crRHS113*crRHS274;
const double crRHS276 = DN(0,0)*crRHS49;
const double crRHS277 = N[1]*rho;
const double crRHS278 = N[1]*crRHS3;
const double crRHS279 = crRHS278*crRHS50;
const double crRHS280 = rho*(DN(1,0)*crRHS60 + DN(1,1)*crRHS65 + DN(1,2)*crRHS70);
const double crRHS281 = N[1]*crRHS41;
const double crRHS282 = crRHS281*crRHS76;
const double crRHS283 = N[1]*crRHS115;
const double crRHS284 = crRHS113*crRHS283;
const double crRHS285 = crRHS278*crRHS30;
const double crRHS286 = crRHS120*crRHS285;
const double crRHS287 = crRHS125*crRHS285;
const double crRHS288 = N[1]*crRHS30;
const double crRHS289 = DN(1,0)*crRHS128 + DN(1,1)*crRHS129 + DN(1,2)*crRHS130 + bdf0*crRHS288 + crRHS278;
const double crRHS290 = crRHS277*crRHS54 + crRHS289;
const double crRHS291 = crRHS136*crRHS283;
const double crRHS292 = crRHS140*crRHS283;
const double crRHS293 = crRHS290*crRHS49;
const double crRHS294 = N[1]*crRHS145;
const double crRHS295 = crRHS120*crRHS294;
const double crRHS296 = crRHS144*crRHS295;
const double crRHS297 = crRHS125*crRHS294;
const double crRHS298 = crRHS149*crRHS297;
const double crRHS299 = crRHS170*crRHS278*crRHS4;
const double crRHS300 = crRHS278*crRHS46;
const double crRHS301 = crRHS156*crRHS300;
const double crRHS302 = crRHS278*crRHS52;
const double crRHS303 = crRHS158*crRHS302;
const double crRHS304 = N[1]*crRHS168;
const double crRHS305 = crRHS179*crRHS304*crRHS72;
const double crRHS306 = crRHS113*crRHS305;
const double crRHS307 = crRHS189*crRHS278;
const double crRHS308 = N[1]*crRHS192;
const double crRHS309 = N[1]*crRHS194;
const double crRHS310 = crRHS204*crRHS277;
const double crRHS311 = crRHS282*inverse_speed;
const double crRHS312 = crRHS120*crRHS288;
const double crRHS313 = crRHS125*crRHS288;
const double crRHS314 = crRHS277*crRHS74 + crRHS289;
const double crRHS315 = crRHS166*crRHS283;
const double crRHS316 = crRHS314*crRHS49;
const double crRHS317 = DN(1,1)*crRHS49;
const double crRHS318 = crRHS317*rho;
const double crRHS319 = crRHS277*crRHS49;
const double crRHS320 = crRHS154*crRHS319;
const double crRHS321 = crRHS156*crRHS319;
const double crRHS322 = crRHS158*crRHS319;
const double crRHS323 = crRHS304*inverse_speed;
const double crRHS324 = crRHS323*crRHS65;
const double crRHS325 = crRHS324*crRHS94;
const double crRHS326 = crRHS179*crRHS324;
const double crRHS327 = crRHS113*crRHS326;
const double crRHS328 = crRHS277*crRHS75 + crRHS289;
const double crRHS329 = crRHS328*crRHS49;
const double crRHS330 = DN(1,2)*crRHS49;
const double crRHS331 = crRHS330*rho;
const double crRHS332 = crRHS323*crRHS70;
const double crRHS333 = crRHS332*crRHS94;
const double crRHS334 = crRHS179*crRHS332;
const double crRHS335 = crRHS113*crRHS334;
const double crRHS336 = DN(1,0)*crRHS49;
const double crRHS337 = N[2]*rho;
const double crRHS338 = N[2]*crRHS3;
const double crRHS339 = crRHS338*crRHS50;
const double crRHS340 = rho*(DN(2,0)*crRHS60 + DN(2,1)*crRHS65 + DN(2,2)*crRHS70);
const double crRHS341 = N[2]*crRHS41;
const double crRHS342 = crRHS341*crRHS76;
const double crRHS343 = N[2]*crRHS115;
const double crRHS344 = crRHS113*crRHS343;
const double crRHS345 = crRHS30*crRHS338;
const double crRHS346 = crRHS120*crRHS345;
const double crRHS347 = crRHS125*crRHS345;
const double crRHS348 = N[2]*crRHS30;
const double crRHS349 = DN(2,0)*crRHS128 + DN(2,1)*crRHS129 + DN(2,2)*crRHS130 + bdf0*crRHS348 + crRHS338;
const double crRHS350 = crRHS337*crRHS54 + crRHS349;
const double crRHS351 = crRHS136*crRHS343;
const double crRHS352 = crRHS140*crRHS343;
const double crRHS353 = crRHS350*crRHS49;
const double crRHS354 = N[2]*crRHS145;
const double crRHS355 = crRHS120*crRHS354;
const double crRHS356 = crRHS144*crRHS355;
const double crRHS357 = crRHS125*crRHS354;
const double crRHS358 = crRHS149*crRHS357;
const double crRHS359 = crRHS170*crRHS338*crRHS4;
const double crRHS360 = crRHS338*crRHS46;
const double crRHS361 = crRHS156*crRHS360;
const double crRHS362 = crRHS338*crRHS52;
const double crRHS363 = crRHS158*crRHS362;
const double crRHS364 = N[2]*crRHS168;
const double crRHS365 = crRHS179*crRHS364*crRHS72;
const double crRHS366 = crRHS113*crRHS365;
const double crRHS367 = crRHS189*crRHS338;
const double crRHS368 = N[2]*crRHS192;
const double crRHS369 = N[2]*crRHS194;
const double crRHS370 = crRHS204*crRHS337;
const double crRHS371 = crRHS342*inverse_speed;
const double crRHS372 = crRHS120*crRHS348;
const double crRHS373 = crRHS125*crRHS348;
const double crRHS374 = crRHS337*crRHS74 + crRHS349;
const double crRHS375 = crRHS166*crRHS343;
const double crRHS376 = crRHS374*crRHS49;
const double crRHS377 = DN(2,1)*crRHS49;
const double crRHS378 = crRHS377*rho;
const double crRHS379 = crRHS337*crRHS49;
const double crRHS380 = crRHS154*crRHS379;
const double crRHS381 = crRHS156*crRHS379;
const double crRHS382 = crRHS158*crRHS379;
const double crRHS383 = crRHS364*inverse_speed;
const double crRHS384 = crRHS383*crRHS65;
const double crRHS385 = crRHS384*crRHS94;
const double crRHS386 = crRHS179*crRHS384;
const double crRHS387 = crRHS113*crRHS386;
const double crRHS388 = crRHS337*crRHS75 + crRHS349;
const double crRHS389 = crRHS388*crRHS49;
const double crRHS390 = DN(2,2)*crRHS49;
const double crRHS391 = crRHS390*rho;
const double crRHS392 = crRHS383*crRHS70;
const double crRHS393 = crRHS392*crRHS94;
const double crRHS394 = crRHS179*crRHS392;
const double crRHS395 = crRHS113*crRHS394;
const double crRHS396 = DN(2,0)*crRHS49;
const double crRHS397 = N[3]*rho;
const double crRHS398 = N[3]*crRHS3;
const double crRHS399 = crRHS398*crRHS50;
const double crRHS400 = rho*(DN(3,0)*crRHS60 + DN(3,1)*crRHS65 + DN(3,2)*crRHS70);
const double crRHS401 = N[3]*crRHS41;
const double crRHS402 = crRHS401*crRHS76;
const double crRHS403 = N[3]*crRHS115;
const double crRHS404 = crRHS113*crRHS403;
const double crRHS405 = crRHS30*crRHS398;
const double crRHS406 = crRHS120*crRHS405;
const double crRHS407 = crRHS125*crRHS405;
const double crRHS408 = N[3]*crRHS30;
const double crRHS409 = DN(3,0)*crRHS128 + DN(3,1)*crRHS129 + DN(3,2)*crRHS130 + bdf0*crRHS408 + crRHS398;
const double crRHS410 = crRHS397*crRHS54 + crRHS409;
const double crRHS411 = crRHS136*crRHS403;
const double crRHS412 = crRHS140*crRHS403;
const double crRHS413 = crRHS410*crRHS49;
const double crRHS414 = N[3]*crRHS145;
const double crRHS415 = crRHS120*crRHS414;
const double crRHS416 = crRHS144*crRHS415;
const double crRHS417 = crRHS125*crRHS414;
const double crRHS418 = crRHS149*crRHS417;
const double crRHS419 = crRHS170*crRHS398*crRHS4;
const double crRHS420 = crRHS398*crRHS46;
const double crRHS421 = crRHS156*crRHS420;
const double crRHS422 = crRHS398*crRHS52;
const double crRHS423 = crRHS158*crRHS422;
const double crRHS424 = N[3]*crRHS168;
const double crRHS425 = crRHS179*crRHS424*crRHS72;
const double crRHS426 = crRHS113*crRHS425;
const double crRHS427 = crRHS189*crRHS398;
const double crRHS428 = N[3]*crRHS192;
const double crRHS429 = N[3]*crRHS194;
const double crRHS430 = crRHS204*crRHS397;
const double crRHS431 = crRHS402*inverse_speed;
const double crRHS432 = crRHS120*crRHS408;
const double crRHS433 = crRHS125*crRHS408;
const double crRHS434 = crRHS397*crRHS74 + crRHS409;
const double crRHS435 = crRHS166*crRHS403;
const double crRHS436 = crRHS434*crRHS49;
const double crRHS437 = DN(3,1)*crRHS49;
const double crRHS438 = crRHS437*rho;
const double crRHS439 = crRHS397*crRHS49;
const double crRHS440 = crRHS154*crRHS439;
const double crRHS441 = crRHS156*crRHS439;
const double crRHS442 = crRHS158*crRHS439;
const double crRHS443 = crRHS424*inverse_speed;
const double crRHS444 = crRHS443*crRHS65;
const double crRHS445 = crRHS444*crRHS94;
const double crRHS446 = crRHS179*crRHS444;
const double crRHS447 = crRHS113*crRHS446;
const double crRHS448 = crRHS397*crRHS75 + crRHS409;
const double crRHS449 = crRHS448*crRHS49;
const double crRHS450 = DN(3,2)*crRHS49;
const double crRHS451 = crRHS450*rho;
const double crRHS452 = crRHS443*crRHS70;
const double crRHS453 = crRHS452*crRHS94;
const double crRHS454 = crRHS179*crRHS452;
const double crRHS455 = crRHS113*crRHS454;
const double crRHS456 = DN(3,0)*crRHS49;
rRHS[0]+=-gauss_weight*(DN(0,0)*crRHS0 + 1.0*DN(0,0)*crRHS154*crRHS33*crRHS4*rho + 1.0*DN(0,0)*crRHS156*crRHS33*crRHS46*rho + 1.0*DN(0,0)*crRHS158*crRHS33*crRHS52*rho + DN(0,0)*crRHS37*crRHS41 + DN(0,0)*stress_adj[0] + DN(0,1)*stress_adj[3] + DN(0,2)*stress_adj[5] + 1.0*N[0]*bdf1*crRHS78*crRHS95*rho*time_coeff + 1.0*N[0]*bdf2*crRHS112*crRHS96*rho*time_coeff + N[0]*crRHS10*rho*time_coeff + 1.0*N[0]*crRHS127*crRHS154*crRHS163*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[0]*crRHS134*crRHS156*crRHS33*rho + 1.0*N[0]*crRHS138*crRHS158*crRHS33*rho + 1.0*N[0]*crRHS154*crRHS33*crRHS38*rho + 1.0*N[0]*crRHS156*crRHS163*crRHS25*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[0]*crRHS158*crRHS163*crRHS26*crRHS35*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[0]*crRHS24*crRHS25*crRHS33*rho + N[0]*crRHS3*crRHS4 + 2.0*N[0]*crRHS3*crRHS5*functional_weights[0] + 1.0*N[0]*crRHS33*crRHS34*crRHS35*rho + N[0]*crRHS55*rho + N[0]*crRHS6*crRHS7*crRHS8 + N[0]*crRHS6*crRHS8*crRHS9*functional_weights[6] - crRHS1*crRHS2 - crRHS117*crRHS47 - crRHS117*crRHS53 - crRHS118*crRHS122 - crRHS118*crRHS148 - crRHS123*crRHS126 - crRHS123*crRHS151 + 1.0*crRHS127*crRHS133*crRHS33 - crRHS137*crRHS24 - crRHS141*crRHS34 - crRHS142*crRHS143 - crRHS142*crRHS162 - crRHS142*crRHS167 - crRHS147*crRHS159 - crRHS150*crRHS160 - crRHS169*crRHS171 - crRHS172*crRHS174 - crRHS172*crRHS176 - crRHS177*crRHS181 - crRHS180*crRHS184 - crRHS180*crRHS185 - crRHS180*crRHS186 - crRHS181*crRHS182 - crRHS181*crRHS183 - crRHS23*(DN(0,1)*crRHS16 + DN(0,2)*crRHS22) - crRHS4*crRHS71 - crRHS47*crRHS51 - crRHS51*crRHS53 - crRHS72*crRHS77 + 4.0*functional_weights[1]*mu*(DN(0,0)*crRHS42 + DN(0,1)*crRHS43 + crRHS44*crRHS45));
rRHS[1]+=-gauss_weight*(DN(0,0)*stress_adj[3] + DN(0,1)*crRHS0 + DN(0,1)*crRHS197 + DN(0,1)*stress_adj[1] + DN(0,2)*stress_adj[4] - crRHS117*crRHS210 - crRHS117*crRHS211 - crRHS122*crRHS219 - crRHS126*crRHS220 + crRHS131*crRHS196 + crRHS139*crRHS231 - crRHS141*crRHS157 - crRHS147*crRHS232 - crRHS148*crRHS219 - crRHS150*crRHS233 - crRHS151*crRHS220 + crRHS152*crRHS205 - crRHS152*crRHS223 + crRHS157*crRHS2*crRHS206 + crRHS164*crRHS229 - crRHS171*crRHS243 + crRHS173 - crRHS174*crRHS244 - crRHS176*crRHS244 + crRHS177*crRHS227 - crRHS177*crRHS246 + crRHS182*crRHS227 - crRHS182*crRHS246 + crRHS183*crRHS227 - crRHS183*crRHS246 - crRHS184*crRHS245 - crRHS185*crRHS245 - crRHS186*crRHS245 - crRHS187*crRHS2 + crRHS188*crRHS190 + crRHS191*crRHS193 + crRHS191*crRHS195 + crRHS2*crRHS212 + crRHS209*(DN(0,0)*crRHS43 + DN(0,1)*crRHS207 + crRHS208*crRHS45) - crRHS210*crRHS51 - crRHS211*crRHS51 - crRHS213*crRHS65 + crRHS214*crRHS216 + crRHS217*crRHS218 + crRHS221*crRHS222 - crRHS224*crRHS225 - crRHS224*crRHS234 - crRHS224*crRHS241 + crRHS23*(DN(0,0)*crRHS16 - DN(0,2)*crRHS203) + crRHS230*crRHS39 + crRHS235*crRHS237 + crRHS238*crRHS239 + crRHS239*crRHS240 - crRHS46*crRHS71);
rRHS[2]+=-gauss_weight*(DN(0,0)*stress_adj[5] + DN(0,1)*stress_adj[4] + DN(0,2)*crRHS0 + DN(0,2)*crRHS197 + DN(0,2)*stress_adj[2] - crRHS117*crRHS254 - crRHS117*crRHS255 - crRHS122*crRHS259 - crRHS126*crRHS260 + crRHS131*crRHS250 + crRHS135*crRHS230 - crRHS137*crRHS155 - crRHS147*crRHS266 - crRHS148*crRHS259 - crRHS150*crRHS267 - crRHS151*crRHS260 + crRHS153*crRHS205 - crRHS153*crRHS223 + crRHS155*crRHS2*crRHS222 + crRHS165*crRHS229 - crRHS171*crRHS272 - crRHS174*crRHS273 + crRHS175 - crRHS176*crRHS273 + crRHS177*crRHS265 - crRHS177*crRHS275 + crRHS182*crRHS265 - crRHS182*crRHS275 + crRHS183*crRHS265 - crRHS183*crRHS275 - crRHS184*crRHS274 - crRHS185*crRHS274 - crRHS186*crRHS274 + crRHS190*crRHS248 + crRHS193*crRHS249 + crRHS195*crRHS249 - crRHS2*crRHS247 + crRHS2*crRHS256 + crRHS206*crRHS261 + crRHS209*(DN(0,0)*crRHS252 + DN(0,1)*crRHS253 + DN(0,2)*crRHS251) - crRHS213*crRHS70 + crRHS216*crRHS257 + crRHS218*crRHS258 + crRHS23*(DN(0,0)*crRHS22 + DN(0,1)*crRHS203) + crRHS231*crRHS40 + crRHS235*crRHS269 + crRHS238*crRHS270 + crRHS240*crRHS270 - crRHS254*crRHS51 - crRHS255*crRHS51 - crRHS262*crRHS263 - crRHS262*crRHS268 - crRHS262*crRHS271 - crRHS52*crRHS71);
rRHS[3]+=gauss_weight*(1.0*DN(0,0)*crRHS127*crRHS33 + 1.0*DN(0,1)*crRHS25*crRHS33 + 1.0*DN(0,2)*crRHS33*crRHS35 - crRHS113*crRHS276*crRHS4*rho - crRHS143*crRHS276 - crRHS167*crRHS276 - crRHS225*crRHS226 - crRHS226*crRHS234 - crRHS226*crRHS241 - crRHS263*crRHS264 - crRHS264*crRHS268 - crRHS264*crRHS271 - crRHS73);
rRHS[4]+=-gauss_weight*(DN(1,0)*crRHS0 + 1.0*DN(1,0)*crRHS154*crRHS33*crRHS4*rho + 1.0*DN(1,0)*crRHS156*crRHS33*crRHS46*rho + 1.0*DN(1,0)*crRHS158*crRHS33*crRHS52*rho + DN(1,0)*crRHS37*crRHS41 + DN(1,0)*stress_adj[0] + DN(1,1)*stress_adj[3] + DN(1,2)*stress_adj[5] + 1.0*N[1]*bdf1*crRHS78*crRHS95*rho*time_coeff + 1.0*N[1]*bdf2*crRHS112*crRHS96*rho*time_coeff + N[1]*crRHS10*rho*time_coeff + 1.0*N[1]*crRHS127*crRHS154*crRHS163*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[1]*crRHS134*crRHS156*crRHS33*rho + 1.0*N[1]*crRHS138*crRHS158*crRHS33*rho + 1.0*N[1]*crRHS154*crRHS33*crRHS38*rho + 1.0*N[1]*crRHS156*crRHS163*crRHS25*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[1]*crRHS158*crRHS163*crRHS26*crRHS35*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[1]*crRHS24*crRHS25*crRHS33*rho + N[1]*crRHS3*crRHS4 + 2.0*N[1]*crRHS3*crRHS5*functional_weights[0] + 1.0*N[1]*crRHS33*crRHS34*crRHS35*rho + N[1]*crRHS55*rho + N[1]*crRHS6*crRHS7*crRHS8 + N[1]*crRHS6*crRHS8*crRHS9*functional_weights[6] - crRHS1*crRHS277 - crRHS118*crRHS286 - crRHS118*crRHS296 - crRHS123*crRHS287 - crRHS123*crRHS298 + 1.0*crRHS127*crRHS290*crRHS33 - crRHS143*crRHS293 - crRHS159*crRHS295 - crRHS160*crRHS297 - crRHS162*crRHS293 - crRHS167*crRHS293 - crRHS169*crRHS299 - crRHS172*crRHS301 - crRHS172*crRHS303 - crRHS177*crRHS306 - crRHS182*crRHS306 - crRHS183*crRHS306 - crRHS184*crRHS305 - crRHS185*crRHS305 - crRHS186*crRHS305 - crRHS23*(DN(1,1)*crRHS16 + DN(1,2)*crRHS22) - crRHS24*crRHS291 - crRHS279*crRHS47 - crRHS279*crRHS53 - crRHS280*crRHS4 - crRHS282*crRHS72 - crRHS284*crRHS47 - crRHS284*crRHS53 - crRHS292*crRHS34 + 4.0*functional_weights[1]*mu*(DN(1,0)*crRHS42 + DN(1,1)*crRHS43 + DN(1,2)*crRHS252));
rRHS[5]+=-gauss_weight*(DN(1,0)*stress_adj[3] + DN(1,1)*crRHS0 + DN(1,1)*crRHS197 + DN(1,1)*stress_adj[1] + DN(1,2)*stress_adj[4] + crRHS139*crRHS322 + crRHS152*crRHS310 - crRHS152*crRHS315 + crRHS157*crRHS206*crRHS277 - crRHS157*crRHS292 + crRHS164*crRHS320 + crRHS177*crRHS318 - crRHS177*crRHS327 + crRHS182*crRHS318 - crRHS182*crRHS327 + crRHS183*crRHS318 - crRHS183*crRHS327 - crRHS184*crRHS326 - crRHS185*crRHS326 - crRHS186*crRHS326 - crRHS187*crRHS277 + crRHS188*crRHS307 + crRHS191*crRHS308 + crRHS191*crRHS309 + crRHS196*crRHS288 + crRHS209*(DN(1,0)*crRHS43 + DN(1,1)*crRHS207 + DN(1,2)*crRHS253) - crRHS210*crRHS279 - crRHS210*crRHS284 - crRHS211*crRHS279 - crRHS211*crRHS284 + crRHS212*crRHS277 + crRHS214*crRHS312 + crRHS217*crRHS313 - crRHS219*crRHS286 - crRHS219*crRHS296 - crRHS220*crRHS287 - crRHS220*crRHS298 + crRHS222*crRHS314 - crRHS225*crRHS316 + crRHS23*(DN(1,0)*crRHS16 - DN(1,2)*crRHS203) - crRHS232*crRHS295 - crRHS233*crRHS297 - crRHS234*crRHS316 + crRHS235*crRHS324 + crRHS238*crRHS325 + crRHS240*crRHS325 - crRHS241*crRHS316 - crRHS243*crRHS299 - crRHS244*crRHS301 - crRHS244*crRHS303 - crRHS280*crRHS46 + crRHS300 - crRHS311*crRHS65 + crRHS321*crRHS39);
rRHS[6]+=-gauss_weight*(DN(1,0)*stress_adj[5] + DN(1,1)*stress_adj[4] + DN(1,2)*crRHS0 + DN(1,2)*crRHS197 + DN(1,2)*stress_adj[2] + crRHS135*crRHS321 + crRHS153*crRHS310 - crRHS153*crRHS315 + crRHS155*crRHS222*crRHS277 - crRHS155*crRHS291 + crRHS165*crRHS320 + crRHS177*crRHS331 - crRHS177*crRHS335 + crRHS182*crRHS331 - crRHS182*crRHS335 + crRHS183*crRHS331 - crRHS183*crRHS335 - crRHS184*crRHS334 - crRHS185*crRHS334 - crRHS186*crRHS334 + crRHS206*crRHS328 + crRHS209*(DN(1,0)*crRHS252 + DN(1,1)*crRHS253 + DN(1,2)*crRHS251) + crRHS23*(DN(1,0)*crRHS22 + DN(1,1)*crRHS203) + crRHS235*crRHS332 + crRHS238*crRHS333 + crRHS240*crRHS333 - crRHS247*crRHS277 + crRHS248*crRHS307 + crRHS249*crRHS308 + crRHS249*crRHS309 + crRHS250*crRHS288 - crRHS254*crRHS279 - crRHS254*crRHS284 - crRHS255*crRHS279 - crRHS255*crRHS284 + crRHS256*crRHS277 + crRHS257*crRHS312 + crRHS258*crRHS313 - crRHS259*crRHS286 - crRHS259*crRHS296 - crRHS260*crRHS287 - crRHS260*crRHS298 - crRHS263*crRHS329 - crRHS266*crRHS295 - crRHS267*crRHS297 - crRHS268*crRHS329 - crRHS271*crRHS329 - crRHS272*crRHS299 - crRHS273*crRHS301 - crRHS273*crRHS303 - crRHS280*crRHS52 + crRHS302 - crRHS311*crRHS70 + crRHS322*crRHS40);
rRHS[7]+=gauss_weight*(1.0*DN(1,0)*crRHS127*crRHS33 + 1.0*DN(1,1)*crRHS25*crRHS33 + 1.0*DN(1,2)*crRHS33*crRHS35 - crRHS143*crRHS336 - crRHS162*crRHS336 - crRHS167*crRHS336 - crRHS225*crRHS317 - crRHS234*crRHS317 - crRHS241*crRHS317 - crRHS263*crRHS330 - crRHS268*crRHS330 - crRHS271*crRHS330 - crRHS281);
rRHS[8]+=-gauss_weight*(DN(2,0)*crRHS0 + 1.0*DN(2,0)*crRHS154*crRHS33*crRHS4*rho + 1.0*DN(2,0)*crRHS156*crRHS33*crRHS46*rho + 1.0*DN(2,0)*crRHS158*crRHS33*crRHS52*rho + DN(2,0)*crRHS37*crRHS41 + DN(2,0)*stress_adj[0] + DN(2,1)*stress_adj[3] + DN(2,2)*stress_adj[5] + 1.0*N[2]*bdf1*crRHS78*crRHS95*rho*time_coeff + 1.0*N[2]*bdf2*crRHS112*crRHS96*rho*time_coeff + N[2]*crRHS10*rho*time_coeff + 1.0*N[2]*crRHS127*crRHS154*crRHS163*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[2]*crRHS134*crRHS156*crRHS33*rho + 1.0*N[2]*crRHS138*crRHS158*crRHS33*rho + 1.0*N[2]*crRHS154*crRHS33*crRHS38*rho + 1.0*N[2]*crRHS156*crRHS163*crRHS25*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[2]*crRHS158*crRHS163*crRHS26*crRHS35*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[2]*crRHS24*crRHS25*crRHS33*rho + N[2]*crRHS3*crRHS4 + 2.0*N[2]*crRHS3*crRHS5*functional_weights[0] + 1.0*N[2]*crRHS33*crRHS34*crRHS35*rho + N[2]*crRHS55*rho + N[2]*crRHS6*crRHS7*crRHS8 + N[2]*crRHS6*crRHS8*crRHS9*functional_weights[6] - crRHS1*crRHS337 - crRHS118*crRHS346 - crRHS118*crRHS356 - crRHS123*crRHS347 - crRHS123*crRHS358 + 1.0*crRHS127*crRHS33*crRHS350 - crRHS143*crRHS353 - crRHS159*crRHS355 - crRHS160*crRHS357 - crRHS162*crRHS353 - crRHS167*crRHS353 - crRHS169*crRHS359 - crRHS172*crRHS361 - crRHS172*crRHS363 - crRHS177*crRHS366 - crRHS182*crRHS366 - crRHS183*crRHS366 - crRHS184*crRHS365 - crRHS185*crRHS365 - crRHS186*crRHS365 - crRHS23*(DN(2,1)*crRHS16 + DN(2,2)*crRHS22) - crRHS24*crRHS351 - crRHS339*crRHS47 - crRHS339*crRHS53 - crRHS34*crRHS352 - crRHS340*crRHS4 - crRHS342*crRHS72 - crRHS344*crRHS47 - crRHS344*crRHS53 + 4.0*functional_weights[1]*mu*(DN(2,0)*crRHS42 + DN(2,1)*crRHS43 + DN(2,2)*crRHS252));
rRHS[9]+=-gauss_weight*(DN(2,0)*stress_adj[3] + DN(2,1)*crRHS0 + DN(2,1)*crRHS197 + DN(2,1)*stress_adj[1] + DN(2,2)*stress_adj[4] + crRHS139*crRHS382 + crRHS152*crRHS370 - crRHS152*crRHS375 + crRHS157*crRHS206*crRHS337 - crRHS157*crRHS352 + crRHS164*crRHS380 + crRHS177*crRHS378 - crRHS177*crRHS387 + crRHS182*crRHS378 - crRHS182*crRHS387 + crRHS183*crRHS378 - crRHS183*crRHS387 - crRHS184*crRHS386 - crRHS185*crRHS386 - crRHS186*crRHS386 - crRHS187*crRHS337 + crRHS188*crRHS367 + crRHS191*crRHS368 + crRHS191*crRHS369 + crRHS196*crRHS348 + crRHS209*(DN(2,0)*crRHS43 + DN(2,1)*crRHS207 + DN(2,2)*crRHS253) - crRHS210*crRHS339 - crRHS210*crRHS344 - crRHS211*crRHS339 - crRHS211*crRHS344 + crRHS212*crRHS337 + crRHS214*crRHS372 + crRHS217*crRHS373 - crRHS219*crRHS346 - crRHS219*crRHS356 - crRHS220*crRHS347 - crRHS220*crRHS358 + crRHS222*crRHS374 - crRHS225*crRHS376 + crRHS23*(DN(2,0)*crRHS16 - DN(2,2)*crRHS203) - crRHS232*crRHS355 - crRHS233*crRHS357 - crRHS234*crRHS376 + crRHS235*crRHS384 + crRHS238*crRHS385 + crRHS240*crRHS385 - crRHS241*crRHS376 - crRHS243*crRHS359 - crRHS244*crRHS361 - crRHS244*crRHS363 - crRHS340*crRHS46 + crRHS360 - crRHS371*crRHS65 + crRHS381*crRHS39);
rRHS[10]+=-gauss_weight*(DN(2,0)*stress_adj[5] + DN(2,1)*stress_adj[4] + DN(2,2)*crRHS0 + DN(2,2)*crRHS197 + DN(2,2)*stress_adj[2] + crRHS135*crRHS381 + crRHS153*crRHS370 - crRHS153*crRHS375 + crRHS155*crRHS222*crRHS337 - crRHS155*crRHS351 + crRHS165*crRHS380 + crRHS177*crRHS391 - crRHS177*crRHS395 + crRHS182*crRHS391 - crRHS182*crRHS395 + crRHS183*crRHS391 - crRHS183*crRHS395 - crRHS184*crRHS394 - crRHS185*crRHS394 - crRHS186*crRHS394 + crRHS206*crRHS388 + crRHS209*(DN(2,0)*crRHS252 + DN(2,1)*crRHS253 + DN(2,2)*crRHS251) + crRHS23*(DN(2,0)*crRHS22 + DN(2,1)*crRHS203) + crRHS235*crRHS392 + crRHS238*crRHS393 + crRHS240*crRHS393 - crRHS247*crRHS337 + crRHS248*crRHS367 + crRHS249*crRHS368 + crRHS249*crRHS369 + crRHS250*crRHS348 - crRHS254*crRHS339 - crRHS254*crRHS344 - crRHS255*crRHS339 - crRHS255*crRHS344 + crRHS256*crRHS337 + crRHS257*crRHS372 + crRHS258*crRHS373 - crRHS259*crRHS346 - crRHS259*crRHS356 - crRHS260*crRHS347 - crRHS260*crRHS358 - crRHS263*crRHS389 - crRHS266*crRHS355 - crRHS267*crRHS357 - crRHS268*crRHS389 - crRHS271*crRHS389 - crRHS272*crRHS359 - crRHS273*crRHS361 - crRHS273*crRHS363 - crRHS340*crRHS52 + crRHS362 - crRHS371*crRHS70 + crRHS382*crRHS40);
rRHS[11]+=gauss_weight*(1.0*DN(2,0)*crRHS127*crRHS33 + 1.0*DN(2,1)*crRHS25*crRHS33 + 1.0*DN(2,2)*crRHS33*crRHS35 - crRHS143*crRHS396 - crRHS162*crRHS396 - crRHS167*crRHS396 - crRHS225*crRHS377 - crRHS234*crRHS377 - crRHS241*crRHS377 - crRHS263*crRHS390 - crRHS268*crRHS390 - crRHS271*crRHS390 - crRHS341);
rRHS[12]+=-gauss_weight*(DN(3,0)*crRHS0 + 1.0*DN(3,0)*crRHS154*crRHS33*crRHS4*rho + 1.0*DN(3,0)*crRHS156*crRHS33*crRHS46*rho + 1.0*DN(3,0)*crRHS158*crRHS33*crRHS52*rho + DN(3,0)*crRHS37*crRHS41 + DN(3,0)*stress_adj[0] + DN(3,1)*stress_adj[3] + DN(3,2)*stress_adj[5] + 1.0*N[3]*bdf1*crRHS78*crRHS95*rho*time_coeff + 1.0*N[3]*bdf2*crRHS112*crRHS96*rho*time_coeff + N[3]*crRHS10*rho*time_coeff + 1.0*N[3]*crRHS127*crRHS154*crRHS163*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[3]*crRHS134*crRHS156*crRHS33*rho + 1.0*N[3]*crRHS138*crRHS158*crRHS33*rho + 1.0*N[3]*crRHS154*crRHS33*crRHS38*rho + 1.0*N[3]*crRHS156*crRHS163*crRHS25*crRHS26*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[3]*crRHS158*crRHS163*crRHS26*crRHS35*crRHS60*inverse_speed*rho*stab_c2 + 1.0*N[3]*crRHS24*crRHS25*crRHS33*rho + N[3]*crRHS3*crRHS4 + 2.0*N[3]*crRHS3*crRHS5*functional_weights[0] + 1.0*N[3]*crRHS33*crRHS34*crRHS35*rho + N[3]*crRHS55*rho + N[3]*crRHS6*crRHS7*crRHS8 + N[3]*crRHS6*crRHS8*crRHS9*functional_weights[6] - crRHS1*crRHS397 - crRHS118*crRHS406 - crRHS118*crRHS416 - crRHS123*crRHS407 - crRHS123*crRHS418 + 1.0*crRHS127*crRHS33*crRHS410 - crRHS143*crRHS413 - crRHS159*crRHS415 - crRHS160*crRHS417 - crRHS162*crRHS413 - crRHS167*crRHS413 - crRHS169*crRHS419 - crRHS172*crRHS421 - crRHS172*crRHS423 - crRHS177*crRHS426 - crRHS182*crRHS426 - crRHS183*crRHS426 - crRHS184*crRHS425 - crRHS185*crRHS425 - crRHS186*crRHS425 - crRHS23*(DN(3,1)*crRHS16 + DN(3,2)*crRHS22) - crRHS24*crRHS411 - crRHS34*crRHS412 - crRHS399*crRHS47 - crRHS399*crRHS53 - crRHS4*crRHS400 - crRHS402*crRHS72 - crRHS404*crRHS47 - crRHS404*crRHS53 + 4.0*functional_weights[1]*mu*(DN(3,0)*crRHS42 + DN(3,1)*crRHS43 + DN(3,2)*crRHS252));
rRHS[13]+=-gauss_weight*(DN(3,0)*stress_adj[3] + DN(3,1)*crRHS0 + DN(3,1)*crRHS197 + DN(3,1)*stress_adj[1] + DN(3,2)*stress_adj[4] + crRHS139*crRHS442 + crRHS152*crRHS430 - crRHS152*crRHS435 + crRHS157*crRHS206*crRHS397 - crRHS157*crRHS412 + crRHS164*crRHS440 + crRHS177*crRHS438 - crRHS177*crRHS447 + crRHS182*crRHS438 - crRHS182*crRHS447 + crRHS183*crRHS438 - crRHS183*crRHS447 - crRHS184*crRHS446 - crRHS185*crRHS446 - crRHS186*crRHS446 - crRHS187*crRHS397 + crRHS188*crRHS427 + crRHS191*crRHS428 + crRHS191*crRHS429 + crRHS196*crRHS408 + crRHS209*(DN(3,0)*crRHS43 + DN(3,1)*crRHS207 + DN(3,2)*crRHS253) - crRHS210*crRHS399 - crRHS210*crRHS404 - crRHS211*crRHS399 - crRHS211*crRHS404 + crRHS212*crRHS397 + crRHS214*crRHS432 + crRHS217*crRHS433 - crRHS219*crRHS406 - crRHS219*crRHS416 - crRHS220*crRHS407 - crRHS220*crRHS418 + crRHS222*crRHS434 - crRHS225*crRHS436 + crRHS23*(DN(3,0)*crRHS16 - DN(3,2)*crRHS203) - crRHS232*crRHS415 - crRHS233*crRHS417 - crRHS234*crRHS436 + crRHS235*crRHS444 + crRHS238*crRHS445 + crRHS240*crRHS445 - crRHS241*crRHS436 - crRHS243*crRHS419 - crRHS244*crRHS421 - crRHS244*crRHS423 + crRHS39*crRHS441 - crRHS400*crRHS46 + crRHS420 - crRHS431*crRHS65);
rRHS[14]+=-gauss_weight*(DN(3,0)*stress_adj[5] + DN(3,1)*stress_adj[4] + DN(3,2)*crRHS0 + DN(3,2)*crRHS197 + DN(3,2)*stress_adj[2] + crRHS135*crRHS441 + crRHS153*crRHS430 - crRHS153*crRHS435 + crRHS155*crRHS222*crRHS397 - crRHS155*crRHS411 + crRHS165*crRHS440 + crRHS177*crRHS451 - crRHS177*crRHS455 + crRHS182*crRHS451 - crRHS182*crRHS455 + crRHS183*crRHS451 - crRHS183*crRHS455 - crRHS184*crRHS454 - crRHS185*crRHS454 - crRHS186*crRHS454 + crRHS206*crRHS448 + crRHS209*(DN(3,0)*crRHS252 + DN(3,1)*crRHS253 + DN(3,2)*crRHS251) + crRHS23*(DN(3,0)*crRHS22 + DN(3,1)*crRHS203) + crRHS235*crRHS452 + crRHS238*crRHS453 + crRHS240*crRHS453 - crRHS247*crRHS397 + crRHS248*crRHS427 + crRHS249*crRHS428 + crRHS249*crRHS429 + crRHS250*crRHS408 - crRHS254*crRHS399 - crRHS254*crRHS404 - crRHS255*crRHS399 - crRHS255*crRHS404 + crRHS256*crRHS397 + crRHS257*crRHS432 + crRHS258*crRHS433 - crRHS259*crRHS406 - crRHS259*crRHS416 - crRHS260*crRHS407 - crRHS260*crRHS418 - crRHS263*crRHS449 - crRHS266*crRHS415 - crRHS267*crRHS417 - crRHS268*crRHS449 - crRHS271*crRHS449 - crRHS272*crRHS419 - crRHS273*crRHS421 - crRHS273*crRHS423 + crRHS40*crRHS442 - crRHS400*crRHS52 + crRHS422 - crRHS431*crRHS70);
rRHS[15]+=gauss_weight*(1.0*DN(3,0)*crRHS127*crRHS33 + 1.0*DN(3,1)*crRHS25*crRHS33 + 1.0*DN(3,2)*crRHS33*crRHS35 - crRHS143*crRHS456 - crRHS162*crRHS456 - crRHS167*crRHS456 - crRHS225*crRHS437 - crRHS234*crRHS437 - crRHS241*crRHS437 - crRHS263*crRHS450 - crRHS268*crRHS450 - crRHS271*crRHS450 - crRHS401);

}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddVelocitySystem(
    TElementData& rData,
    MatrixType& rLocalLHS,
    VectorType& rLocalRHS) 
    {
    KRATOS_TRY;

    KRATOS_ERROR << "Calling base FluidTopologyOptimizationElement::AddVelocitySystem "
                    "implementation. This method is not supported by your "
                    "element."
                 << std::endl;

    KRATOS_CATCH("");
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::AddMassLHS(
    TElementData& rData, MatrixType& rMassMatrix) {
    KRATOS_TRY;

    KRATOS_ERROR << "Calling base FluidTopologyOptimizationElement::AddMassLHS "
                    "implementation. This method is not supported by your "
                    "element."
                 << std::endl;

    KRATOS_CATCH("");
}

template <class TElementData>
void FluidTopologyOptimizationElement<TElementData>::GetCurrentValuesVector(
    const TElementData& rData,
    array_1d<double,LocalSize>& rValues) const {

    int local_index = 0;

    const auto& r_velocities = rData.Velocity;
    const auto& r_pressures = rData.Pressure;

    for (unsigned int i = 0; i < NumNodes; ++i) {
        for (unsigned int d = 0; d < Dim; ++d)  // Velocity Dofs
            rValues[local_index++] = r_velocities(i, d);
        rValues[local_index++] = r_pressures[i];  // Pressure Dof
    }
}

template< class TElementData >
ConstitutiveLaw::Pointer FluidTopologyOptimizationElement<TElementData>::GetConstitutiveLaw() {
    return this->mpConstitutiveLaw;
}

template< class TElementData >
const ConstitutiveLaw::Pointer FluidTopologyOptimizationElement<TElementData>::GetConstitutiveLaw() const {
    return this->mpConstitutiveLaw;
}


///////////////////////////////////////////////////////////////////////////////////////////////////
// Private functions
///////////////////////////////////////////////////////////////////////////////////////////////////

// serializer

template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element );
    rSerializer.save("mpConstitutiveLaw",this->mpConstitutiveLaw);
}


template< class TElementData >
void FluidTopologyOptimizationElement<TElementData>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    rSerializer.load("mpConstitutiveLaw",this->mpConstitutiveLaw);
}

///////////////////////////////////////////////////////////////////////////////////////////////////

namespace Internals {

template< class TElementData >
void StrainRateSpecialization<TElementData,2>::Calculate(
    Vector& rStrainRate,
    const typename TElementData::NodalVectorData& rVelocities,
    const typename TElementData::ShapeDerivativesType& rDNDX) {

    noalias(rStrainRate) = ZeroVector(3);
    for (unsigned int i = 0; i < TElementData::NumNodes; i++) {
        rStrainRate[0] += rDNDX(i,0)*rVelocities(i,0);
        rStrainRate[1] += rDNDX(i,1)*rVelocities(i,1);
        rStrainRate[2] += rDNDX(i,0)*rVelocities(i,1) + rDNDX(i,1)*rVelocities(i,0);
    }
}

template< class TElementData >
void StrainRateSpecialization<TElementData,3>::Calculate(
    Vector& rStrainRate,
    const typename TElementData::NodalVectorData& rVelocities,
    const typename TElementData::ShapeDerivativesType& rDNDX) {

    noalias(rStrainRate) = ZeroVector(6);
    for (unsigned int i = 0; i < TElementData::NumNodes; i++) {
        rStrainRate[0] += rDNDX(i,0)*rVelocities(i,0);
        rStrainRate[1] += rDNDX(i,1)*rVelocities(i,1);
        rStrainRate[2] += rDNDX(i,2)*rVelocities(i,2);
        rStrainRate[3] += rDNDX(i,0)*rVelocities(i,1) + rDNDX(i,1)*rVelocities(i,0);
        rStrainRate[4] += rDNDX(i,1)*rVelocities(i,2) + rDNDX(i,2)*rVelocities(i,1);
        rStrainRate[5] += rDNDX(i,0)*rVelocities(i,2) + rDNDX(i,2)*rVelocities(i,0);
    }
}

} // namespace Internals

///////////////////////////////////////////////////////////////////////////////////////////////////
// Template class instantiation

template class FluidTopologyOptimizationElement< FluidTopologyOptimizationElementData<2,3,true> >;
template class FluidTopologyOptimizationElement< FluidTopologyOptimizationElementData<3,4,true> >;

///////////////////////////////////////////////////////////////////////////////////////////////////
}