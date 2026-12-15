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

#include "transport_topology_optimization_element.h"
#include "includes/cfd_variables.h"
#include "includes/checks.h"

#include "utilities/element_size_calculator.h"

// include Fluid Topology Optimization Data
#include "custom_utilities/transport_topology_optimization_element_data.h"

namespace Kratos
{

///////////////////////////////////////////////////////////////////////////////////////////////////
// Life cycle

template< class TElementData >
TransportTopologyOptimizationElement<TElementData>::TransportTopologyOptimizationElement(IndexType NewId):
    Element(NewId)
{}

template< class TElementData >
TransportTopologyOptimizationElement<TElementData>::TransportTopologyOptimizationElement(IndexType NewId, const NodesArrayType& ThisNodes):
    Element(NewId,ThisNodes)
{}


template< class TElementData >
TransportTopologyOptimizationElement<TElementData>::TransportTopologyOptimizationElement(IndexType NewId, GeometryType::Pointer pGeometry):
    Element(NewId,pGeometry)
{}


template< class TElementData >
TransportTopologyOptimizationElement<TElementData>::TransportTopologyOptimizationElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties):
    Element(NewId,pGeometry,pProperties)
{}


template< class TElementData >
TransportTopologyOptimizationElement<TElementData>::~TransportTopologyOptimizationElement()
{}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Public Operations

template <class TElementData>
Element::Pointer TransportTopologyOptimizationElement<TElementData>::Create(
    IndexType NewId,
    NodesArrayType const &ThisNodes,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<TransportTopologyOptimizationElement>(NewId, this->GetGeometry().Create(ThisNodes), pProperties);
}

template <class TElementData>
Element::Pointer TransportTopologyOptimizationElement<TElementData>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<TransportTopologyOptimizationElement>(NewId, pGeom, pProperties);
}

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::Initialize(const ProcessInfo& rCurrentProcessInfo) {
    KRATOS_TRY;

    // DO NOTHING

    KRATOS_CATCH("");
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix,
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
            // PRIMAL TRANSPORT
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
            // ADJOINT TRANSPORT
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) {

                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedSystemAdjoint(
                    data, rLeftHandSideMatrix, rRightHandSideVector);
            }
        }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
            }
        }
    }
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix,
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
            // PRIMAL TRANSPORT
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
            // ADJOINT TRANSPORT
            // Iterate over integration points to evaluate local contribution
            // PRIMAL TRANSPORT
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
                KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
        
            }
        }
    }
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateRightHandSide(VectorType& rRightHandSideVector,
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
            // PRIMAL TRANSPORT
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
            // ADJOINT TRANSPORT
            // Iterate over integration points to evaluate local contribution
            for (unsigned int g = 0; g < number_of_gauss_points; g++) 
            {
                this->UpdateIntegrationPointData(
                    data, g, gauss_weights[g],
                    row(shape_functions, g),shape_derivatives[g]);

                this->AddTimeIntegratedRHSAdjoint(data, rRightHandSideVector);
            }
        }
        else
        {
            if (problem_physics != 0)
            {
                KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
        
            }
        }
    }
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateLocalVelocityContribution(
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
void TransportTopologyOptimizationElement<TElementData>::CalculateMassMatrix(MatrixType& rMassMatrix,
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
void TransportTopologyOptimizationElement< TElementData >::EquationIdVector(EquationIdVectorType &rResult, const ProcessInfo &rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    unsigned int LocalIndex = 0;

    if (rResult.size() != LocalSize)
        rResult.resize(LocalSize, false);

    // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
    unsigned int problem_physics = rCurrentProcessInfo[TRANSPORT_TOP_OPT_PROBLEM_STAGE];
    // problem_physics = 1: NS equations
    // problem_physics = 2: ADJOINT NS equations
    if (problem_physics == 1)
    {
        // PRIMAL TRANSPORT
        const unsigned int cpos = this->GetGeometry()[0].GetDofPosition(TEMPERATURE);

        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rResult[LocalIndex++] = r_geometry[i].GetDof(TEMPERATURE, cpos).EquationId();
        }
    }
    else if (problem_physics == 2)
    {
        // ADJOINT TRANSPORT
        const unsigned int cpos = this->GetGeometry()[0].GetDofPosition(TEMPERATURE_ADJ);

        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rResult[LocalIndex++] = r_geometry[i].GetDof(TEMPERATURE_ADJ, cpos).EquationId();
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->T, 2->ADJ_T.\n";
        }
    }
}
template< class TElementData >
void TransportTopologyOptimizationElement< TElementData >::GetDofList(DofsVectorType &rElementalDofList, const ProcessInfo &rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    if (rElementalDofList.size() != LocalSize)
         rElementalDofList.resize(LocalSize);

    // Now the distinction of what to do for the primal or adjoint problem must be done calling the relative Kratos property
    unsigned int problem_physics = rCurrentProcessInfo[TRANSPORT_TOP_OPT_PROBLEM_STAGE];
    // problem_physics = 1: NS equations
    // problem_physics = 2: ADJOINT NS equations
    if (problem_physics == 1)
    {
        // PRIMAL TRANSPORT
        const unsigned int cpos = this->GetGeometry()[0].GetDofPosition(TEMPERATURE);

        unsigned int LocalIndex = 0;
        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(TEMPERATURE,cpos);
        }
    }
    else if (problem_physics == 2)
    {
        // ADJOINT TRANSPORT
        const unsigned int cpos = this->GetGeometry()[0].GetDofPosition(TEMPERATURE_ADJ);

        unsigned int LocalIndex = 0;
        for (unsigned int i = 0; i < NumNodes; ++i)
        {
            rElementalDofList[LocalIndex++] = r_geometry[i].pGetDof(TEMPERATURE_ADJ,cpos);
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
    
        }
    }
}

///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::GetFirstDerivativesVector(Vector &rValues, int Step) const
{
    const GeometryType& r_geometry = this->GetGeometry();

    if (rValues.size() != LocalSize)
        rValues.resize(LocalSize,false);

    unsigned int Index = 0;

    for (unsigned int i = 0; i < NumNodes; i++)
    {
        rValues[Index++] = r_geometry[i].FastGetSolutionStepValue(TEMPERATURE,Step);
    }
}


template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::GetSecondDerivativesVector(Vector &rValues, int Step) const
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
GeometryData::IntegrationMethod TransportTopologyOptimizationElement<TElementData>::GetIntegrationMethod() const
{
    return GeometryData::IntegrationMethod::GI_GAUSS_2;
}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Inquiry

template< class TElementData >
int TransportTopologyOptimizationElement<TElementData>::Check(const ProcessInfo &rCurrentProcessInfo) const
{
    // THE CHECK FOR THIS ELEMENT DOES NOT CHECK THE EXISTENCE OF A CONSITUTITVE LAW SINCE IT HAS BEEN IMPLEMENTED WITHOUT IT
    // IN RERALITY THIS ELEMENT SOLVES A CONVECTION-DIFFUSION-REACTION EQUATION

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

    unsigned int problem_physics = rCurrentProcessInfo[TRANSPORT_TOP_OPT_PROBLEM_STAGE];
    if (problem_physics == 1)
    {
        for(unsigned int i=0; i<NumNodes; ++i)
        {
            const Node& rNode = r_geometry[i];
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(TEMPERATURE,rNode);
        }
    }
    else if (problem_physics == 2)
    {
        for(unsigned int i=0; i<NumNodes; ++i)
        {
            const Node& rNode = r_geometry[i];
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(TEMPERATURE_ADJ,rNode);
        }
    }
    else
    {
        if (problem_physics != 0)
        {
            KRATOS_ERROR << "\nInvalid value for the variable TRANSPORT_TOP_OPT_PROBLEM_STAGE for the Fluid Topology Optimization aplication. |\t TopOptProblemStage = " << problem_physics << " |\t Accepted values are 1->NS, 2->ADJ_NS.\n";
    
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
    // KRATOS_ERROR_IF(mpConstitutiveLaw == nullptr) << "Constitutive Law not initialized for Element " << this->Info() << std::endl;

    // constexpr auto dimension = Dim;  // I need to set this here otherwise it gives me a linking error when attempting to '<<' Dim.

    // KRATOS_ERROR_IF(mpConstitutiveLaw->WorkingSpaceDimension() != Dim)
    //     << "Wrong dimension: The " << mpConstitutiveLaw->WorkingSpaceDimension()
    //     << "D constitutive law " << mpConstitutiveLaw->Info()
    //     << " is not compatible with " << dimension << "D element " << this->Info()
    //     << "." << std::endl;

    // out = mpConstitutiveLaw->Check(this->GetProperties(),r_geometry,rCurrentProcessInfo);
    // KRATOS_ERROR_IF_NOT( out == 0) << "The Constitutive Law provided for Element " << this->Info() << " is not correct." << std::endl;

    return out;
}


///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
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
void TransportTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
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
void TransportTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<array_1d<double, 6>> const& rVariable,
    std::vector<array_1d<double, 6>>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<Vector> const& rVariable,
    std::vector<Vector>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateOnIntegrationPoints(
    Variable<Matrix> const& rVariable,
    std::vector<Matrix>& rValues,
    ProcessInfo const& rCurrentProcessInfo)
{}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Input and output
template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::PrintInfo(std::ostream& rOStream) const
{
    rOStream << this->Info() << std::endl;

    // if (this->GetConstitutiveLaw() != nullptr) {
    //     rOStream << "with constitutive law " << std::endl;
    //     this->GetConstitutiveLaw()->PrintInfo(rOStream);
    // }
}

template <class TElementData>
std::string TransportTopologyOptimizationElement<TElementData>::Info() const
{
    std::stringstream buffer;
    buffer << "TransportTopologyOptimizationElement" << Dim << "D" << NumNodes << "N #" << this->Id();
    return buffer.str();
}


///////////////////////////////////////////////////////////////////////////////////////////////////
// Protected functions
///////////////////////////////////////////////////////////////////////////////////////////////////

template <class TElementData>
double TransportTopologyOptimizationElement<TElementData>::GetAtCoordinate(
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
array_1d<double, 3> TransportTopologyOptimizationElement<TElementData>::GetAtCoordinate(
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
BoundedMatrix<double, TElementData::Dim, TElementData::Dim> TransportTopologyOptimizationElement<TElementData>::GetAtCoordinate(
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
double TransportTopologyOptimizationElement<TElementData>::GetAtCoordinate(
    const double Value,
    const typename TElementData::ShapeFunctionsType& rN) const
{
    return Value;
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::UpdateIntegrationPointData(
    TElementData& rData,
    unsigned int IntegrationPointIndex,
    double Weight,
    const typename TElementData::MatrixRowType& rN,
    const typename TElementData::ShapeDerivativesType& rDN_DX) const
{
    rData.UpdateGeometryValues(IntegrationPointIndex, Weight, rN, rDN_DX);
}

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::CalculateGeometryData(Vector &rGaussWeights,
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
void TransportTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<double> &rVariable,
    double &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<array_1d<double, 3>> &rVariable,
    array_1d<double, 3> &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<Vector >& rVariable,
    Vector& rOutput,
    const ProcessInfo& rCurrentProcessInfo )
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::Calculate(
    const Variable<Matrix> &rVariable,
    Matrix &rOutput,
    const ProcessInfo &rCurrentProcessInfo)
{
    Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
}

///////////////////////////////////////////////////////////////////////////////////////////////////

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::ConvectionOperator(Vector &rResult,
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
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedSystem(
    TElementData& rData, MatrixType& rLHS, VectorType& rRHS) 
{
    this->ComputeGaussPointLHSContribution(rData, rLHS);
    this->ComputeGaussPointRHSContribution(rData, rRHS);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedLHS(
    TElementData& rData, MatrixType& rLHS) 
{
    this->ComputeGaussPointLHSContribution(rData, rLHS);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedRHS(
    TElementData& rData, VectorType& rRHS) 
{
    this->ComputeGaussPointRHSContribution(rData, rRHS);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedSystemAdjoint(
    TElementData& rData, MatrixType& rLHS, VectorType& rRHS) 
{
    this->ComputeGaussPointLHSContributionAdjoint(rData, rLHS);
    this->ComputeGaussPointRHSContributionAdjoint(rData, rRHS);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedLHSAdjoint(
    TElementData& rData, MatrixType& rLHS) 
{
    this->ComputeGaussPointLHSContributionAdjoint(rData, rLHS);
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddTimeIntegratedRHSAdjoint(
    TElementData& rData, VectorType& rRHS) 
{
    this->ComputeGaussPointRHSContributionAdjoint(rData, rRHS);
}

// BUILD NS SYSTEM
template <>
void TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointLHSContribution(
    TransportTopologyOptimizationElementData<2,3,true> & rData,
    MatrixType& rLHS)
{
    const array_1d<double,3> D = rData.Conductivity;
    const array_1d<double,3> k = rData.Decay;
    const array_1d<double,3> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,3> vconv = rData.ConvectionVelocity - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = crLHS11 + crLHS9;
const double crLHS13 = crLHS3*theta;
const double crLHS14 = N[0]*crLHS13;
const double crLHS15 = N[0]*crLHS2;
const double crLHS16 = 1.0*N[0]*crLHS4;
const double crLHS17 = crLHS11*crLHS13 + crLHS13*crLHS9 + crLHS15 + crLHS16;
const double crLHS18 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS19 = 1.0*crLHS18*crLHS3;
const double crLHS20 = crLHS17*crLHS19;
const double crLHS21 = DN(1,0)*crLHS8;
const double crLHS22 = DN(1,1)*crLHS10;
const double crLHS23 = crLHS21 + crLHS22;
const double crLHS24 = N[1]*crLHS2;
const double crLHS25 = N[1]*crLHS5;
const double crLHS26 = crLHS13*crLHS21 + crLHS13*crLHS22 + crLHS24 + crLHS25;
const double crLHS27 = crLHS19*crLHS26;
const double crLHS28 = N[1]*crLHS15 + N[1]*crLHS16 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1));
const double crLHS29 = DN(2,0)*crLHS8;
const double crLHS30 = DN(2,1)*crLHS10;
const double crLHS31 = crLHS29 + crLHS30;
const double crLHS32 = N[2]*crLHS2 + N[2]*crLHS5 + crLHS13*crLHS29 + crLHS13*crLHS30;
const double crLHS33 = crLHS19*crLHS32;
const double crLHS34 = N[2]*crLHS15 + N[2]*crLHS16 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1));
const double crLHS35 = N[1]*crLHS13;
const double crLHS36 = pow(N[1], 2);
const double crLHS37 = N[2]*crLHS24 + N[2]*crLHS25 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1));
const double crLHS38 = N[2]*crLHS13;
const double crLHS39 = pow(N[2], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS18 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS20 - crLHS12*crLHS14 - crLHS20*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS18*crLHS26 - crLHS11*crLHS27 - crLHS14*crLHS23 - crLHS27*crLHS9 - crLHS28);
rLHS(0,2)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS18*crLHS32 - crLHS11*crLHS33 - crLHS14*crLHS31 - crLHS33*crLHS9 - crLHS34);
rLHS(1,0)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS18 - crLHS12*crLHS35 - crLHS20*crLHS21 - crLHS20*crLHS22 - crLHS28);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS18*crLHS26 - crLHS2*crLHS36 - crLHS21*crLHS27 - crLHS22*crLHS27 - crLHS23*crLHS35 - crLHS36*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS18*crLHS32 - crLHS21*crLHS33 - crLHS22*crLHS33 - crLHS31*crLHS35 - crLHS37);
rLHS(2,0)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS18 - crLHS12*crLHS38 - crLHS20*crLHS29 - crLHS20*crLHS30 - crLHS34);
rLHS(2,1)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS18*crLHS26 - crLHS23*crLHS38 - crLHS27*crLHS29 - crLHS27*crLHS30 - crLHS37);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS18*crLHS32 - crLHS2*crLHS39 - crLHS29*crLHS33 - crLHS30*crLHS33 - crLHS31*crLHS38 - crLHS39*crLHS5 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2)));
 
    
}

template <>
void TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,4,true>>::ComputeGaussPointLHSContribution(
    TransportTopologyOptimizationElementData<2,4,true> & rData,
    MatrixType& rLHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = crLHS11 + crLHS9;
const double crLHS13 = crLHS3*theta;
const double crLHS14 = N[0]*crLHS13;
const double crLHS15 = N[0]*crLHS2;
const double crLHS16 = 1.0*N[0]*crLHS4;
const double crLHS17 = crLHS11*crLHS13 + crLHS13*crLHS9 + crLHS15 + crLHS16;
const double crLHS18 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS19 = 1.0*crLHS18*crLHS3;
const double crLHS20 = crLHS17*crLHS19;
const double crLHS21 = DN(1,0)*crLHS8;
const double crLHS22 = DN(1,1)*crLHS10;
const double crLHS23 = crLHS21 + crLHS22;
const double crLHS24 = N[1]*crLHS2;
const double crLHS25 = N[1]*crLHS5;
const double crLHS26 = crLHS13*crLHS21 + crLHS13*crLHS22 + crLHS24 + crLHS25;
const double crLHS27 = crLHS19*crLHS26;
const double crLHS28 = N[1]*crLHS15 + N[1]*crLHS16 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1));
const double crLHS29 = DN(2,0)*crLHS8;
const double crLHS30 = DN(2,1)*crLHS10;
const double crLHS31 = crLHS29 + crLHS30;
const double crLHS32 = N[2]*crLHS2;
const double crLHS33 = N[2]*crLHS5;
const double crLHS34 = crLHS13*crLHS29 + crLHS13*crLHS30 + crLHS32 + crLHS33;
const double crLHS35 = crLHS19*crLHS34;
const double crLHS36 = N[2]*crLHS15 + N[2]*crLHS16 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1));
const double crLHS37 = DN(3,0)*crLHS8;
const double crLHS38 = DN(3,1)*crLHS10;
const double crLHS39 = crLHS37 + crLHS38;
const double crLHS40 = N[3]*crLHS2 + N[3]*crLHS5 + crLHS13*crLHS37 + crLHS13*crLHS38;
const double crLHS41 = crLHS19*crLHS40;
const double crLHS42 = N[3]*crLHS15 + N[3]*crLHS16 + crLHS7*(DN(0,0)*DN(3,0) + DN(0,1)*DN(3,1));
const double crLHS43 = N[1]*crLHS13;
const double crLHS44 = pow(N[1], 2);
const double crLHS45 = N[2]*crLHS24 + N[2]*crLHS25 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1));
const double crLHS46 = N[3]*crLHS24 + N[3]*crLHS25 + crLHS7*(DN(1,0)*DN(3,0) + DN(1,1)*DN(3,1));
const double crLHS47 = N[2]*crLHS13;
const double crLHS48 = pow(N[2], 2);
const double crLHS49 = N[3]*crLHS32 + N[3]*crLHS33 + crLHS7*(DN(2,0)*DN(3,0) + DN(2,1)*DN(3,1));
const double crLHS50 = N[3]*crLHS13;
const double crLHS51 = pow(N[3], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS18 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS20 - crLHS12*crLHS14 - crLHS20*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS18*crLHS26 - crLHS11*crLHS27 - crLHS14*crLHS23 - crLHS27*crLHS9 - crLHS28);
rLHS(0,2)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS18*crLHS34 - crLHS11*crLHS35 - crLHS14*crLHS31 - crLHS35*crLHS9 - crLHS36);
rLHS(0,3)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS18*crLHS40 - crLHS11*crLHS41 - crLHS14*crLHS39 - crLHS41*crLHS9 - crLHS42);
rLHS(1,0)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS18 - crLHS12*crLHS43 - crLHS20*crLHS21 - crLHS20*crLHS22 - crLHS28);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS18*crLHS26 - crLHS2*crLHS44 - crLHS21*crLHS27 - crLHS22*crLHS27 - crLHS23*crLHS43 - crLHS44*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS18*crLHS34 - crLHS21*crLHS35 - crLHS22*crLHS35 - crLHS31*crLHS43 - crLHS45);
rLHS(1,3)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS18*crLHS40 - crLHS21*crLHS41 - crLHS22*crLHS41 - crLHS39*crLHS43 - crLHS46);
rLHS(2,0)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS18 - crLHS12*crLHS47 - crLHS20*crLHS29 - crLHS20*crLHS30 - crLHS36);
rLHS(2,1)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS18*crLHS26 - crLHS23*crLHS47 - crLHS27*crLHS29 - crLHS27*crLHS30 - crLHS45);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS18*crLHS34 - crLHS2*crLHS48 - crLHS29*crLHS35 - crLHS30*crLHS35 - crLHS31*crLHS47 - crLHS48*crLHS5 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2)));
rLHS(2,3)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS18*crLHS40 - crLHS29*crLHS41 - crLHS30*crLHS41 - crLHS39*crLHS47 - crLHS49);
rLHS(3,0)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS18 - crLHS12*crLHS50 - crLHS20*crLHS37 - crLHS20*crLHS38 - crLHS42);
rLHS(3,1)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS18*crLHS26 - crLHS23*crLHS50 - crLHS27*crLHS37 - crLHS27*crLHS38 - crLHS46);
rLHS(3,2)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS18*crLHS34 - crLHS31*crLHS50 - crLHS35*crLHS37 - crLHS35*crLHS38 - crLHS49);
rLHS(3,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS18*crLHS40 - crLHS2*crLHS51 - crLHS37*crLHS41 - crLHS38*crLHS41 - crLHS39*crLHS50 - crLHS5*crLHS51 - crLHS7*(pow(DN(3,0), 2) + pow(DN(3,1), 2)));
 
    
}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointLHSContribution(
    TransportTopologyOptimizationElementData<3,4,true>& rData,
    MatrixType& rLHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,3,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crLHS13 = DN(0,2)*crLHS12;
const double crLHS14 = crLHS11 + crLHS13 + crLHS9;
const double crLHS15 = crLHS3*theta;
const double crLHS16 = N[0]*crLHS15;
const double crLHS17 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS12, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS18 = N[0]*crLHS2;
const double crLHS19 = 1.0*N[0]*crLHS4;
const double crLHS20 = crLHS11*crLHS15 + crLHS13*crLHS15 + crLHS15*crLHS9 + crLHS18 + crLHS19;
const double crLHS21 = 1.0*crLHS17*crLHS3;
const double crLHS22 = crLHS20*crLHS21;
const double crLHS23 = DN(1,0)*crLHS8;
const double crLHS24 = DN(1,1)*crLHS10;
const double crLHS25 = DN(1,2)*crLHS12;
const double crLHS26 = crLHS23 + crLHS24 + crLHS25;
const double crLHS27 = N[1]*crLHS2;
const double crLHS28 = N[1]*crLHS5;
const double crLHS29 = crLHS15*crLHS23 + crLHS15*crLHS24 + crLHS15*crLHS25 + crLHS27 + crLHS28;
const double crLHS30 = crLHS21*crLHS29;
const double crLHS31 = N[1]*crLHS18 + N[1]*crLHS19 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1) + DN(0,2)*DN(1,2));
const double crLHS32 = DN(2,0)*crLHS8;
const double crLHS33 = DN(2,1)*crLHS10;
const double crLHS34 = DN(2,2)*crLHS12;
const double crLHS35 = crLHS32 + crLHS33 + crLHS34;
const double crLHS36 = N[2]*crLHS2;
const double crLHS37 = N[2]*crLHS5;
const double crLHS38 = crLHS15*crLHS32 + crLHS15*crLHS33 + crLHS15*crLHS34 + crLHS36 + crLHS37;
const double crLHS39 = crLHS21*crLHS38;
const double crLHS40 = N[2]*crLHS18 + N[2]*crLHS19 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1) + DN(0,2)*DN(2,2));
const double crLHS41 = DN(3,0)*crLHS8;
const double crLHS42 = DN(3,1)*crLHS10;
const double crLHS43 = DN(3,2)*crLHS12;
const double crLHS44 = crLHS41 + crLHS42 + crLHS43;
const double crLHS45 = N[3]*crLHS2 + N[3]*crLHS5 + crLHS15*crLHS41 + crLHS15*crLHS42 + crLHS15*crLHS43;
const double crLHS46 = crLHS21*crLHS45;
const double crLHS47 = N[3]*crLHS18 + N[3]*crLHS19 + crLHS7*(DN(0,0)*DN(3,0) + DN(0,1)*DN(3,1) + DN(0,2)*DN(3,2));
const double crLHS48 = N[1]*crLHS15;
const double crLHS49 = pow(N[1], 2);
const double crLHS50 = N[2]*crLHS27 + N[2]*crLHS28 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1) + DN(1,2)*DN(2,2));
const double crLHS51 = N[3]*crLHS27 + N[3]*crLHS28 + crLHS7*(DN(1,0)*DN(3,0) + DN(1,1)*DN(3,1) + DN(1,2)*DN(3,2));
const double crLHS52 = N[2]*crLHS15;
const double crLHS53 = pow(N[2], 2);
const double crLHS54 = N[3]*crLHS36 + N[3]*crLHS37 + crLHS7*(DN(2,0)*DN(3,0) + DN(2,1)*DN(3,1) + DN(2,2)*DN(3,2));
const double crLHS55 = N[3]*crLHS15;
const double crLHS56 = pow(N[3], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS20 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS22 - crLHS13*crLHS22 - crLHS14*crLHS16 - crLHS22*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2) + pow(DN(0,2), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS29 - crLHS11*crLHS30 - crLHS13*crLHS30 - crLHS16*crLHS26 - crLHS30*crLHS9 - crLHS31);
rLHS(0,2)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS38 - crLHS11*crLHS39 - crLHS13*crLHS39 - crLHS16*crLHS35 - crLHS39*crLHS9 - crLHS40);
rLHS(0,3)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS45 - crLHS11*crLHS46 - crLHS13*crLHS46 - crLHS16*crLHS44 - crLHS46*crLHS9 - crLHS47);
rLHS(1,0)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS20 - crLHS14*crLHS48 - crLHS22*crLHS23 - crLHS22*crLHS24 - crLHS22*crLHS25 - crLHS31);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS29 - crLHS2*crLHS49 - crLHS23*crLHS30 - crLHS24*crLHS30 - crLHS25*crLHS30 - crLHS26*crLHS48 - crLHS49*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2) + pow(DN(1,2), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS38 - crLHS23*crLHS39 - crLHS24*crLHS39 - crLHS25*crLHS39 - crLHS35*crLHS48 - crLHS50);
rLHS(1,3)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS45 - crLHS23*crLHS46 - crLHS24*crLHS46 - crLHS25*crLHS46 - crLHS44*crLHS48 - crLHS51);
rLHS(2,0)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS20 - crLHS14*crLHS52 - crLHS22*crLHS32 - crLHS22*crLHS33 - crLHS22*crLHS34 - crLHS40);
rLHS(2,1)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS29 - crLHS26*crLHS52 - crLHS30*crLHS32 - crLHS30*crLHS33 - crLHS30*crLHS34 - crLHS50);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS38 - crLHS2*crLHS53 - crLHS32*crLHS39 - crLHS33*crLHS39 - crLHS34*crLHS39 - crLHS35*crLHS52 - crLHS5*crLHS53 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2) + pow(DN(2,2), 2)));
rLHS(2,3)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS45 - crLHS32*crLHS46 - crLHS33*crLHS46 - crLHS34*crLHS46 - crLHS44*crLHS52 - crLHS54);
rLHS(3,0)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS20 - crLHS14*crLHS55 - crLHS22*crLHS41 - crLHS22*crLHS42 - crLHS22*crLHS43 - crLHS47);
rLHS(3,1)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS29 - crLHS26*crLHS55 - crLHS30*crLHS41 - crLHS30*crLHS42 - crLHS30*crLHS43 - crLHS51);
rLHS(3,2)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS38 - crLHS35*crLHS55 - crLHS39*crLHS41 - crLHS39*crLHS42 - crLHS39*crLHS43 - crLHS54);
rLHS(3,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS45 - crLHS2*crLHS56 - crLHS41*crLHS46 - crLHS42*crLHS46 - crLHS43*crLHS46 - crLHS44*crLHS55 - crLHS5*crLHS56 - crLHS7*(pow(DN(3,0), 2) + pow(DN(3,1), 2) + pow(DN(3,2), 2)));

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointRHSContribution(
    TransportTopologyOptimizationElementData<2,3,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,3> D = rData.Conductivity;
    const array_1d<double,3> k = rData.Decay;
    const array_1d<double,3> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const array_1d<double,3>& t = rData.Temperature;
    const array_1d<double,3>& tn = rData.Temperature_OldStep1;
    const BoundedMatrix<double,2,3>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,2,3> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const array_1d<double,3>& source = rData.SourceTerm;
    const array_1d<double,3>& sourcen = rData.SourceTerm_OldStep1;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = theta - 1.0;
const double crRHS1 = -crRHS0*sourcen[0] + source[0]*theta;
const double crRHS2 = -crRHS0*sourcen[1] + source[1]*theta;
const double crRHS3 = -crRHS0*sourcen[2] + source[2]*theta;
const double crRHS4 = N[0]*crRHS1 + N[1]*crRHS2 + N[2]*crRHS3;
const double crRHS5 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crRHS6 = crRHS5*time_coeff/dt;
const double crRHS7 = 1.0*crRHS6*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2]));
const double crRHS8 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crRHS9 = -crRHS0*tn[0] + t[0]*theta;
const double crRHS10 = -crRHS0*tn[1] + t[1]*theta;
const double crRHS11 = -crRHS0*tn[2] + t[2]*theta;
const double crRHS12 = crRHS8*(N[0]*crRHS9 + N[1]*crRHS10 + N[2]*crRHS11);
const double crRHS13 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2];
const double crRHS14 = DN(0,0)*crRHS9 + DN(1,0)*crRHS10 + DN(2,0)*crRHS11;
const double crRHS15 = DN(0,1)*crRHS9 + DN(1,1)*crRHS10 + DN(2,1)*crRHS11;
const double crRHS16 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crRHS17 = crRHS14*crRHS16;
const double crRHS18 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crRHS19 = crRHS15*crRHS18;
const double crRHS20 = crRHS5*(crRHS17 + crRHS19);
const double crRHS21 = 1.0*(N[0]*crRHS1 + N[1]*crRHS2 + N[2]*crRHS3 - crRHS12 - crRHS17*crRHS5 - crRHS19*crRHS5 - crRHS7)/(crRHS13*stab_c1/pow(h, 2) + crRHS6*dyn_tau + crRHS8*stab_c3 + stab_c2*sqrt(pow(crRHS16, 2) + pow(crRHS18, 2))*fabs(crRHS5)/h);
const double crRHS22 = crRHS21*crRHS8;
const double crRHS23 = crRHS21*crRHS5;
const double crRHS24 = crRHS16*crRHS23;
const double crRHS25 = crRHS18*crRHS23;
rRHS[0]+=-gauss_weight*(-DN(0,0)*crRHS24 - DN(0,1)*crRHS25 + N[0]*crRHS12 + N[0]*crRHS20 + N[0]*crRHS22 - N[0]*crRHS4 + N[0]*crRHS7 + crRHS13*(DN(0,0)*crRHS14 + DN(0,1)*crRHS15));
rRHS[1]+=-gauss_weight*(-DN(1,0)*crRHS24 - DN(1,1)*crRHS25 + N[1]*crRHS12 + N[1]*crRHS20 + N[1]*crRHS22 - N[1]*crRHS4 + N[1]*crRHS7 + crRHS13*(DN(1,0)*crRHS14 + DN(1,1)*crRHS15));
rRHS[2]+=-gauss_weight*(-DN(2,0)*crRHS24 - DN(2,1)*crRHS25 + N[2]*crRHS12 + N[2]*crRHS20 + N[2]*crRHS22 - N[2]*crRHS4 + N[2]*crRHS7 + crRHS13*(DN(2,0)*crRHS14 + DN(2,1)*crRHS15));

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,4,true>>::ComputeGaussPointRHSContribution(
    TransportTopologyOptimizationElementData<2,4,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const array_1d<double,4>& t = rData.Temperature;
    const array_1d<double,4>& tn = rData.Temperature_OldStep1;
    const BoundedMatrix<double,2,4>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,2,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const array_1d<double,4>& source = rData.SourceTerm;
    const array_1d<double,4>& sourcen = rData.SourceTerm_OldStep1;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crRHS1 = crRHS0*time_coeff/dt;
const double crRHS2 = 1.0*crRHS1*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2]) + N[3]*(t[3] - tn[3]));
const double crRHS3 = theta - 1.0;
const double crRHS4 = N[0]*(-crRHS3*sourcen[0] + source[0]*theta) + N[1]*(-crRHS3*sourcen[1] + source[1]*theta) + N[2]*(-crRHS3*sourcen[2] + source[2]*theta) + N[3]*(-crRHS3*sourcen[3] + source[3]*theta);
const double crRHS5 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crRHS6 = -crRHS3*tn[0] + t[0]*theta;
const double crRHS7 = -crRHS3*tn[1] + t[1]*theta;
const double crRHS8 = -crRHS3*tn[2] + t[2]*theta;
const double crRHS9 = -crRHS3*tn[3] + t[3]*theta;
const double crRHS10 = crRHS5*(N[0]*crRHS6 + N[1]*crRHS7 + N[2]*crRHS8 + N[3]*crRHS9);
const double crRHS11 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crRHS12 = DN(0,0)*crRHS6 + DN(1,0)*crRHS7 + DN(2,0)*crRHS8 + DN(3,0)*crRHS9;
const double crRHS13 = DN(0,1)*crRHS6 + DN(1,1)*crRHS7 + DN(2,1)*crRHS8 + DN(3,1)*crRHS9;
const double crRHS14 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crRHS15 = crRHS12*crRHS14;
const double crRHS16 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crRHS17 = crRHS13*crRHS16;
const double crRHS18 = crRHS0*(crRHS15 + crRHS17);
const double crRHS19 = 1.0*(-crRHS0*crRHS15 - crRHS0*crRHS17 - crRHS10 - crRHS2 + crRHS4)/(crRHS1*dyn_tau + crRHS11*stab_c1/pow(h, 2) + crRHS5*stab_c3 + stab_c2*sqrt(pow(crRHS14, 2) + pow(crRHS16, 2))*fabs(crRHS0)/h);
const double crRHS20 = crRHS19*crRHS5;
const double crRHS21 = crRHS0*crRHS19;
const double crRHS22 = crRHS14*crRHS21;
const double crRHS23 = crRHS16*crRHS21;
rRHS[0]+=-gauss_weight*(-DN(0,0)*crRHS22 - DN(0,1)*crRHS23 + N[0]*crRHS10 + N[0]*crRHS18 + N[0]*crRHS2 + N[0]*crRHS20 - N[0]*crRHS4 + crRHS11*(DN(0,0)*crRHS12 + DN(0,1)*crRHS13));
rRHS[1]+=-gauss_weight*(-DN(1,0)*crRHS22 - DN(1,1)*crRHS23 + N[1]*crRHS10 + N[1]*crRHS18 + N[1]*crRHS2 + N[1]*crRHS20 - N[1]*crRHS4 + crRHS11*(DN(1,0)*crRHS12 + DN(1,1)*crRHS13));
rRHS[2]+=-gauss_weight*(-DN(2,0)*crRHS22 - DN(2,1)*crRHS23 + N[2]*crRHS10 + N[2]*crRHS18 + N[2]*crRHS2 + N[2]*crRHS20 - N[2]*crRHS4 + crRHS11*(DN(2,0)*crRHS12 + DN(2,1)*crRHS13));
rRHS[3]+=-gauss_weight*(-DN(3,0)*crRHS22 - DN(3,1)*crRHS23 + N[3]*crRHS10 + N[3]*crRHS18 + N[3]*crRHS2 + N[3]*crRHS20 - N[3]*crRHS4 + crRHS11*(DN(3,0)*crRHS12 + DN(3,1)*crRHS13));

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointRHSContribution(
    TransportTopologyOptimizationElementData<3,4,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const array_1d<double,4>& t = rData.Temperature;
    const array_1d<double,4>& tn = rData.Temperature_OldStep1;
    const BoundedMatrix<double,3,4>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,3,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const array_1d<double,4>& source = rData.SourceTerm;
    const array_1d<double,4>& sourcen = rData.SourceTerm_OldStep1;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crRHS1 = crRHS0*time_coeff/dt;
const double crRHS2 = 1.0*crRHS1*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2]) + N[3]*(t[3] - tn[3]));
const double crRHS3 = theta - 1.0;
const double crRHS4 = -crRHS3*sourcen[0] + source[0]*theta;
const double crRHS5 = -crRHS3*sourcen[1] + source[1]*theta;
const double crRHS6 = -crRHS3*sourcen[2] + source[2]*theta;
const double crRHS7 = -crRHS3*sourcen[3] + source[3]*theta;
const double crRHS8 = N[0]*crRHS4 + N[1]*crRHS5 + N[2]*crRHS6 + N[3]*crRHS7;
const double crRHS9 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crRHS10 = -crRHS3*tn[0] + t[0]*theta;
const double crRHS11 = -crRHS3*tn[1] + t[1]*theta;
const double crRHS12 = -crRHS3*tn[2] + t[2]*theta;
const double crRHS13 = -crRHS3*tn[3] + t[3]*theta;
const double crRHS14 = crRHS9*(N[0]*crRHS10 + N[1]*crRHS11 + N[2]*crRHS12 + N[3]*crRHS13);
const double crRHS15 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crRHS16 = DN(0,0)*crRHS10 + DN(1,0)*crRHS11 + DN(2,0)*crRHS12 + DN(3,0)*crRHS13;
const double crRHS17 = DN(0,1)*crRHS10 + DN(1,1)*crRHS11 + DN(2,1)*crRHS12 + DN(3,1)*crRHS13;
const double crRHS18 = DN(0,2)*crRHS10 + DN(1,2)*crRHS11 + DN(2,2)*crRHS12 + DN(3,2)*crRHS13;
const double crRHS19 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crRHS20 = crRHS16*crRHS19;
const double crRHS21 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crRHS22 = crRHS17*crRHS21;
const double crRHS23 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crRHS24 = crRHS18*crRHS23;
const double crRHS25 = crRHS0*(crRHS20 + crRHS22 + crRHS24);
const double crRHS26 = 1.0*(N[0]*crRHS4 + N[1]*crRHS5 + N[2]*crRHS6 + N[3]*crRHS7 - crRHS0*crRHS20 - crRHS0*crRHS22 - crRHS0*crRHS24 - crRHS14 - crRHS2)/(crRHS1*dyn_tau + crRHS15*stab_c1/pow(h, 2) + crRHS9*stab_c3 + stab_c2*sqrt(pow(crRHS19, 2) + pow(crRHS21, 2) + pow(crRHS23, 2))*fabs(crRHS0)/h);
const double crRHS27 = crRHS26*crRHS9;
const double crRHS28 = crRHS0*crRHS26;
const double crRHS29 = crRHS19*crRHS28;
const double crRHS30 = crRHS21*crRHS28;
const double crRHS31 = crRHS23*crRHS28;
rRHS[0]+=-gauss_weight*(-DN(0,0)*crRHS29 - DN(0,1)*crRHS30 - DN(0,2)*crRHS31 + N[0]*crRHS14 + N[0]*crRHS2 + N[0]*crRHS25 + N[0]*crRHS27 - N[0]*crRHS8 + crRHS15*(DN(0,0)*crRHS16 + DN(0,1)*crRHS17 + DN(0,2)*crRHS18));
rRHS[1]+=-gauss_weight*(-DN(1,0)*crRHS29 - DN(1,1)*crRHS30 - DN(1,2)*crRHS31 + N[1]*crRHS14 + N[1]*crRHS2 + N[1]*crRHS25 + N[1]*crRHS27 - N[1]*crRHS8 + crRHS15*(DN(1,0)*crRHS16 + DN(1,1)*crRHS17 + DN(1,2)*crRHS18));
rRHS[2]+=-gauss_weight*(-DN(2,0)*crRHS29 - DN(2,1)*crRHS30 - DN(2,2)*crRHS31 + N[2]*crRHS14 + N[2]*crRHS2 + N[2]*crRHS25 + N[2]*crRHS27 - N[2]*crRHS8 + crRHS15*(DN(2,0)*crRHS16 + DN(2,1)*crRHS17 + DN(2,2)*crRHS18));
rRHS[3]+=-gauss_weight*(-DN(3,0)*crRHS29 - DN(3,1)*crRHS30 - DN(3,2)*crRHS31 + N[3]*crRHS14 + N[3]*crRHS2 + N[3]*crRHS25 + N[3]*crRHS27 - N[3]*crRHS8 + crRHS15*(DN(3,0)*crRHS16 + DN(3,1)*crRHS17 + DN(3,2)*crRHS18));

}

// BUILD ADJOINT NS SYSTEM

template<class TElementData>
void TransportTopologyOptimizationElement<TElementData>::CalculateTransportDerivatives(
    Matrix& rOutput, const ProcessInfo& rInfo, bool VelocityDerivative) const
{
    TElementData data;
    data.Initialize(*this, rInfo);
    if (data.TopOptTimeCoefficient != 0.0) {
        for (unsigned int i = 0; i < NumNodes; ++i) {
            const auto& r_node = this->GetGeometry()[i];
            data.Temperature_OldStep1[i] = r_node.GetValue(TRANSPORT_PREVIOUS_TEMPERATURE);
            data.SourceTerm_OldStep1[i] = r_node.GetValue(TRANSPORT_PREVIOUS_SOURCE);
        }
    }
    if (VelocityDerivative) {
        data.Temperature = data.Functional_derivative_transport_scalar;
        data.ConvectionVelocity = data.ConvectionVelocity_adj;
    }
    Vector weights;
    Matrix shape_functions;
    ShapeFunctionDerivativesArrayType gradients;
    CalculateGeometryData(weights, shape_functions, gradients);
    rOutput.resize(NumNodes, VelocityDerivative ? TElementData::Dim : 4, false);
    rOutput.clear();
    for (unsigned int g = 0; g < weights.size(); ++g) {
        UpdateIntegrationPointData(data, g, weights[g], row(shape_functions, g), gradients[g]);
        AddTransportDerivatives(data, rOutput, VelocityDerivative);
    }
}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,3,true>>::AddTransportDerivatives(
    const TransportTopologyOptimizationElementData<2,3,true>& rData, Matrix& rOutput,
    bool VelocityDerivative) const
{
    const auto& D = rData.Conductivity;
    const auto& k = rData.Decay;
    const auto& c = rData.ConvectionCoefficient;
    const auto& N = rData.N;
    const auto& DN = rData.DN_DX;
    const auto& t = rData.Temperature;
    const auto& tn = rData.Temperature_OldStep1;
    const auto& t_adj = rData.Temperature_adj;
    const auto& source = rData.SourceTerm;
    const auto& sourcen = rData.SourceTerm_OldStep1;
    const BoundedMatrix<double,2,3> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const double h = rData.ElementSize;
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;
    const double dyn_tau = rData.DynamicTau;
    constexpr double stab_c1 = 4.0, stab_c2 = 2.0, stab_c3 = 2.0;
    const double gauss_weight = rData.Weight;
    const double coefficient = inner_prod(c, N);
    const double abs_c = std::abs(coefficient);
    const double speed = norm_2(prod(trans(vconv), N));
    if (VelocityDerivative) {
        const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;
        auto& rVelocity = rOutput;
        const double crVelocity0 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2];
const double crVelocity1 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crVelocity2 = crVelocity0*crVelocity1;
const double crVelocity3 = t[0]*theta;
const double crVelocity4 = theta - 1.0;
const double crVelocity5 = crVelocity3 - crVelocity4*tn[0];
const double crVelocity6 = t[1]*theta;
const double crVelocity7 = -crVelocity4*tn[1] + crVelocity6;
const double crVelocity8 = t[2]*theta;
const double crVelocity9 = -crVelocity4*tn[2] + crVelocity8;
const double crVelocity10 = DN(0,0)*crVelocity5 + DN(1,0)*crVelocity7 + DN(2,0)*crVelocity9;
const double crVelocity11 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crVelocity12 = crVelocity0*crVelocity11;
const double crVelocity13 = abs_c*stab_c2/h;
const double crVelocity14 = crVelocity1*time_coeff/dt;
const double crVelocity15 = crVelocity11*stab_c3 + crVelocity13*speed + crVelocity14*dyn_tau + stab_c1*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2])/pow(h, 2);
const double crVelocity16 = 1.0/crVelocity15;
const double crVelocity17 = crVelocity1*crVelocity12*crVelocity16;
const double crVelocity18 = pow(crVelocity1, 2);
const double crVelocity19 = crVelocity10*crVelocity18;
const double crVelocity20 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crVelocity21 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2];
const double crVelocity22 = crVelocity16*crVelocity21;
const double crVelocity23 = crVelocity20*crVelocity22;
const double crVelocity24 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crVelocity25 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2];
const double crVelocity26 = crVelocity16*crVelocity25;
const double crVelocity27 = crVelocity24*crVelocity26;
const double crVelocity28 = source[0]*theta;
const double crVelocity29 = source[1]*theta;
const double crVelocity30 = source[2]*theta;
const double crVelocity31 = crVelocity1*crVelocity20;
const double crVelocity32 = DN(0,1)*crVelocity5 + DN(1,1)*crVelocity7 + DN(2,1)*crVelocity9;
const double crVelocity33 = crVelocity1*crVelocity24;
const double crVelocity34 = crVelocity10*crVelocity31 + 1.0*crVelocity14*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2])) + crVelocity32*crVelocity33;
const double crVelocity35 = crVelocity1*(N[0]*(crVelocity28 - crVelocity4*sourcen[0]) + N[1]*(crVelocity29 - crVelocity4*sourcen[1]) + N[2]*(crVelocity30 - crVelocity4*sourcen[2]) - crVelocity11*(N[0]*crVelocity5 + N[1]*crVelocity7 + N[2]*crVelocity9) - crVelocity34);
const double crVelocity36 = -crVelocity4;
const double crVelocity37 = 1.0*crVelocity13*inverse_speed*(-crVelocity12 + crVelocity21*crVelocity31 + crVelocity25*crVelocity33)*(N[0]*(crVelocity28 + crVelocity36*sourcen[0]) + N[1]*(crVelocity29 + crVelocity36*sourcen[1]) + N[2]*(crVelocity30 + crVelocity36*sourcen[2]) - crVelocity11*(N[0]*(crVelocity3 + crVelocity36*tn[0]) + N[1]*(crVelocity36*tn[1] + crVelocity6) + N[2]*(crVelocity36*tn[2] + crVelocity8)) - crVelocity34)/pow(crVelocity15, 2);
const double crVelocity38 = -crVelocity10*crVelocity17 + crVelocity10*crVelocity2 + crVelocity19*crVelocity23 + crVelocity19*crVelocity27 - crVelocity2*(DN(0,0)*t[0] + DN(1,0)*t[1] + DN(2,0)*t[2]) + crVelocity20*crVelocity37 - crVelocity22*crVelocity35;
const double crVelocity39 = N[0]*gauss_weight;
const double crVelocity40 = crVelocity18*crVelocity32;
const double crVelocity41 = -crVelocity17*crVelocity32 + crVelocity2*crVelocity32 - crVelocity2*(DN(0,1)*t[0] + DN(1,1)*t[1] + DN(2,1)*t[2]) + crVelocity23*crVelocity40 + crVelocity24*crVelocity37 - crVelocity26*crVelocity35 + crVelocity27*crVelocity40;
const double crVelocity42 = N[1]*gauss_weight;
const double crVelocity43 = N[2]*gauss_weight;
rVelocity(0,0)+=-crVelocity38*crVelocity39;
rVelocity(0,1)+=-crVelocity39*crVelocity41;
rVelocity(1,0)+=-crVelocity38*crVelocity42;
rVelocity(1,1)+=-crVelocity41*crVelocity42;
rVelocity(2,0)+=-crVelocity38*crVelocity43;
rVelocity(2,1)+=-crVelocity41*crVelocity43;

    } else {
        const double sign_c = (coefficient > 0.0) - (coefficient < 0.0);
        auto& rPartials = rOutput;
        const double crPartials0 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2];
const double crPartials1 = t[0]*theta;
const double crPartials2 = theta - 1.0;
const double crPartials3 = crPartials1 - crPartials2*tn[0];
const double crPartials4 = t[1]*theta;
const double crPartials5 = -crPartials2*tn[1] + crPartials4;
const double crPartials6 = t[2]*theta;
const double crPartials7 = -crPartials2*tn[2] + crPartials6;
const double crPartials8 = DN(0,0)*crPartials3 + DN(1,0)*crPartials5 + DN(2,0)*crPartials7;
const double crPartials9 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2];
const double crPartials10 = DN(0,1)*crPartials3 + DN(1,1)*crPartials5 + DN(2,1)*crPartials7;
const double crPartials11 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crPartials12 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2];
const double crPartials13 = crPartials11*crPartials12;
const double crPartials14 = stab_c1/pow(h, 2);
const double crPartials15 = N[0]*crPartials3 + N[1]*crPartials5 + N[2]*crPartials7;
const double crPartials16 = crPartials11*crPartials15;
const double crPartials17 = source[0]*theta;
const double crPartials18 = source[1]*theta;
const double crPartials19 = source[2]*theta;
const double crPartials20 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crPartials21 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0);
const double crPartials22 = crPartials21*crPartials8;
const double crPartials23 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1);
const double crPartials24 = crPartials10*crPartials23;
const double crPartials25 = 1.0/dt;
const double crPartials26 = crPartials25*time_coeff;
const double crPartials27 = crPartials20*crPartials26;
const double crPartials28 = 1.0*N[0]*(t[0] - tn[0]) + 1.0*N[1]*(t[1] - tn[1]) + 1.0*N[2]*(t[2] - tn[2]);
const double crPartials29 = crPartials20*crPartials22 + crPartials20*crPartials24 + crPartials27*crPartials28;
const double crPartials30 = -N[0]*(crPartials17 - crPartials2*sourcen[0]) - N[1]*(crPartials18 - crPartials2*sourcen[1]) - N[2]*(crPartials19 - crPartials2*sourcen[2]) + crPartials16 + crPartials29;
const double crPartials31 = speed*stab_c2/h;
const double crPartials32 = abs_c*crPartials31 + crPartials11*stab_c3 + crPartials14*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2]) + crPartials27*dyn_tau;
const double crPartials33 = pow(crPartials32, -2);
const double crPartials34 = 1.0*crPartials33;
const double crPartials35 = crPartials30*crPartials34;
const double crPartials36 = crPartials14*crPartials35;
const double crPartials37 = crPartials0*crPartials20*crPartials21;
const double crPartials38 = crPartials20*crPartials23*crPartials9;
const double crPartials39 = crPartials0*crPartials8 + crPartials10*crPartials9 + crPartials13*crPartials36 - crPartials36*crPartials37 - crPartials36*crPartials38;
const double crPartials40 = N[0]*gauss_weight;
const double crPartials41 = 1.0/crPartials32;
const double crPartials42 = 1.0*crPartials41;
const double crPartials43 = crPartials12*crPartials42;
const double crPartials44 = crPartials35*stab_c3;
const double crPartials45 = 1.0*crPartials0*crPartials15*crPartials20*crPartials21*crPartials41 + 1.0*crPartials11*crPartials12*crPartials30*crPartials33*stab_c3 + crPartials12*crPartials15 + 1.0*crPartials15*crPartials20*crPartials23*crPartials41*crPartials9 - crPartials16*crPartials43 - crPartials30*crPartials43 - crPartials37*crPartials44 - crPartials38*crPartials44;
const double crPartials46 = crPartials26*crPartials28;
const double crPartials47 = crPartials22 + crPartials24;
const double crPartials48 = crPartials46 + crPartials47;
const double crPartials49 = crPartials42*crPartials48;
const double crPartials50 = -crPartials30;
const double crPartials51 = crPartials26*crPartials34*crPartials50*dyn_tau;
const double crPartials52 = -crPartials2;
const double crPartials53 = 1.0*crPartials0*crPartials21*crPartials41*crPartials50 + 1.0*crPartials11*crPartials12*crPartials25*crPartials33*crPartials50*dyn_tau*time_coeff + 1.0*crPartials11*crPartials12*crPartials41*crPartials48 - crPartials12*crPartials46 - crPartials12*crPartials47 + 1.0*crPartials23*crPartials41*crPartials50*crPartials9 - crPartials31*crPartials34*sign_c*(-crPartials13 + crPartials37 + crPartials38)*(N[0]*(crPartials17 + crPartials52*sourcen[0]) + N[1]*(crPartials18 + crPartials52*sourcen[1]) + N[2]*(crPartials19 + crPartials52*sourcen[2]) - crPartials11*(N[0]*(crPartials1 + crPartials52*tn[0]) + N[1]*(crPartials4 + crPartials52*tn[1]) + N[2]*(crPartials52*tn[2] + crPartials6)) - crPartials29) - crPartials37*crPartials49 - crPartials37*crPartials51 - crPartials38*crPartials49 - crPartials38*crPartials51;
const double crPartials54 = crPartials13*crPartials42;
const double crPartials55 = crPartials42*theta;
const double crPartials56 = crPartials2*crPartials42;
const double crPartials57 = -crPartials12*crPartials2 + crPartials12*theta + crPartials2*crPartials54 + crPartials37*crPartials55 - crPartials37*crPartials56 + crPartials38*crPartials55 - crPartials38*crPartials56 - crPartials54*theta;
const double crPartials58 = N[1]*gauss_weight;
const double crPartials59 = N[2]*gauss_weight;
rPartials(0,0)+=crPartials39*crPartials40;
rPartials(0,1)+=crPartials40*crPartials45;
rPartials(0,2)+=-crPartials40*crPartials53;
rPartials(0,3)+=-crPartials40*crPartials57;
rPartials(1,0)+=crPartials39*crPartials58;
rPartials(1,1)+=crPartials45*crPartials58;
rPartials(1,2)+=-crPartials53*crPartials58;
rPartials(1,3)+=-crPartials57*crPartials58;
rPartials(2,0)+=crPartials39*crPartials59;
rPartials(2,1)+=crPartials45*crPartials59;
rPartials(2,2)+=-crPartials53*crPartials59;
rPartials(2,3)+=-crPartials57*crPartials59;

    }
}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,4,true>>::AddTransportDerivatives(
    const TransportTopologyOptimizationElementData<2,4,true>& rData, Matrix& rOutput,
    bool VelocityDerivative) const
{
    const auto& D = rData.Conductivity;
    const auto& k = rData.Decay;
    const auto& c = rData.ConvectionCoefficient;
    const auto& N = rData.N;
    const auto& DN = rData.DN_DX;
    const auto& t = rData.Temperature;
    const auto& tn = rData.Temperature_OldStep1;
    const auto& t_adj = rData.Temperature_adj;
    const auto& source = rData.SourceTerm;
    const auto& sourcen = rData.SourceTerm_OldStep1;
    const BoundedMatrix<double,2,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const double h = rData.ElementSize;
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;
    const double dyn_tau = rData.DynamicTau;
    constexpr double stab_c1 = 4.0, stab_c2 = 2.0, stab_c3 = 2.0;
    const double gauss_weight = rData.Weight;
    const double coefficient = inner_prod(c, N);
    const double abs_c = std::abs(coefficient);
    const double speed = norm_2(prod(trans(vconv), N));
    if (VelocityDerivative) {
        const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;
        auto& rVelocity = rOutput;
        const double crVelocity0 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crVelocity1 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crVelocity2 = crVelocity0*crVelocity1;
const double crVelocity3 = t[0]*theta;
const double crVelocity4 = theta - 1.0;
const double crVelocity5 = crVelocity3 - crVelocity4*tn[0];
const double crVelocity6 = t[1]*theta;
const double crVelocity7 = -crVelocity4*tn[1] + crVelocity6;
const double crVelocity8 = t[2]*theta;
const double crVelocity9 = -crVelocity4*tn[2] + crVelocity8;
const double crVelocity10 = t[3]*theta;
const double crVelocity11 = crVelocity10 - crVelocity4*tn[3];
const double crVelocity12 = DN(0,0)*crVelocity5 + DN(1,0)*crVelocity7 + DN(2,0)*crVelocity9 + DN(3,0)*crVelocity11;
const double crVelocity13 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crVelocity14 = crVelocity0*crVelocity13;
const double crVelocity15 = abs_c*stab_c2/h;
const double crVelocity16 = crVelocity1*time_coeff/dt;
const double crVelocity17 = crVelocity13*stab_c3 + crVelocity15*speed + crVelocity16*dyn_tau + stab_c1*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3])/pow(h, 2);
const double crVelocity18 = 1.0/crVelocity17;
const double crVelocity19 = crVelocity1*crVelocity14*crVelocity18;
const double crVelocity20 = pow(crVelocity1, 2);
const double crVelocity21 = crVelocity12*crVelocity20;
const double crVelocity22 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crVelocity23 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crVelocity24 = crVelocity18*crVelocity23;
const double crVelocity25 = crVelocity22*crVelocity24;
const double crVelocity26 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crVelocity27 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crVelocity28 = crVelocity18*crVelocity27;
const double crVelocity29 = crVelocity26*crVelocity28;
const double crVelocity30 = source[0]*theta;
const double crVelocity31 = source[1]*theta;
const double crVelocity32 = source[2]*theta;
const double crVelocity33 = source[3]*theta;
const double crVelocity34 = crVelocity1*crVelocity22;
const double crVelocity35 = DN(0,1)*crVelocity5 + DN(1,1)*crVelocity7 + DN(2,1)*crVelocity9 + DN(3,1)*crVelocity11;
const double crVelocity36 = crVelocity1*crVelocity26;
const double crVelocity37 = -crVelocity12*crVelocity34 - 1.0*crVelocity16*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2]) + N[3]*(t[3] - tn[3])) - crVelocity35*crVelocity36;
const double crVelocity38 = crVelocity1*(N[0]*(crVelocity30 - crVelocity4*sourcen[0]) + N[1]*(crVelocity31 - crVelocity4*sourcen[1]) + N[2]*(crVelocity32 - crVelocity4*sourcen[2]) + N[3]*(crVelocity33 - crVelocity4*sourcen[3]) - crVelocity13*(N[0]*crVelocity5 + N[1]*crVelocity7 + N[2]*crVelocity9 + N[3]*crVelocity11) + crVelocity37);
const double crVelocity39 = -crVelocity4;
const double crVelocity40 = 1.0*crVelocity15*inverse_speed*(-crVelocity14 + crVelocity23*crVelocity34 + crVelocity27*crVelocity36)*(N[0]*(crVelocity30 + crVelocity39*sourcen[0]) + N[1]*(crVelocity31 + crVelocity39*sourcen[1]) + N[2]*(crVelocity32 + crVelocity39*sourcen[2]) + N[3]*(crVelocity33 + crVelocity39*sourcen[3]) - crVelocity13*(N[0]*(crVelocity3 + crVelocity39*tn[0]) + N[1]*(crVelocity39*tn[1] + crVelocity6) + N[2]*(crVelocity39*tn[2] + crVelocity8) + N[3]*(crVelocity10 + crVelocity39*tn[3])) + crVelocity37)/pow(crVelocity17, 2);
const double crVelocity41 = -crVelocity12*crVelocity19 + crVelocity12*crVelocity2 - crVelocity2*(DN(0,0)*t[0] + DN(1,0)*t[1] + DN(2,0)*t[2] + DN(3,0)*t[3]) + crVelocity21*crVelocity25 + crVelocity21*crVelocity29 + crVelocity22*crVelocity40 - crVelocity24*crVelocity38;
const double crVelocity42 = N[0]*gauss_weight;
const double crVelocity43 = crVelocity20*crVelocity35;
const double crVelocity44 = -crVelocity19*crVelocity35 + crVelocity2*crVelocity35 - crVelocity2*(DN(0,1)*t[0] + DN(1,1)*t[1] + DN(2,1)*t[2] + DN(3,1)*t[3]) + crVelocity25*crVelocity43 + crVelocity26*crVelocity40 - crVelocity28*crVelocity38 + crVelocity29*crVelocity43;
const double crVelocity45 = N[1]*gauss_weight;
const double crVelocity46 = N[2]*gauss_weight;
const double crVelocity47 = N[3]*gauss_weight;
rVelocity(0,0)+=-crVelocity41*crVelocity42;
rVelocity(0,1)+=-crVelocity42*crVelocity44;
rVelocity(1,0)+=-crVelocity41*crVelocity45;
rVelocity(1,1)+=-crVelocity44*crVelocity45;
rVelocity(2,0)+=-crVelocity41*crVelocity46;
rVelocity(2,1)+=-crVelocity44*crVelocity46;
rVelocity(3,0)+=-crVelocity41*crVelocity47;
rVelocity(3,1)+=-crVelocity44*crVelocity47;

    } else {
        const double sign_c = (coefficient > 0.0) - (coefficient < 0.0);
        auto& rPartials = rOutput;
        const double crPartials0 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crPartials1 = t[0]*theta;
const double crPartials2 = theta - 1.0;
const double crPartials3 = crPartials1 - crPartials2*tn[0];
const double crPartials4 = t[1]*theta;
const double crPartials5 = -crPartials2*tn[1] + crPartials4;
const double crPartials6 = t[2]*theta;
const double crPartials7 = -crPartials2*tn[2] + crPartials6;
const double crPartials8 = t[3]*theta;
const double crPartials9 = -crPartials2*tn[3] + crPartials8;
const double crPartials10 = DN(0,0)*crPartials3 + DN(1,0)*crPartials5 + DN(2,0)*crPartials7 + DN(3,0)*crPartials9;
const double crPartials11 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crPartials12 = DN(0,1)*crPartials3 + DN(1,1)*crPartials5 + DN(2,1)*crPartials7 + DN(3,1)*crPartials9;
const double crPartials13 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crPartials14 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crPartials15 = crPartials13*crPartials14;
const double crPartials16 = stab_c1/pow(h, 2);
const double crPartials17 = source[0]*theta;
const double crPartials18 = source[1]*theta;
const double crPartials19 = source[2]*theta;
const double crPartials20 = source[3]*theta;
const double crPartials21 = N[0]*crPartials3 + N[1]*crPartials5 + N[2]*crPartials7 + N[3]*crPartials9;
const double crPartials22 = crPartials13*crPartials21;
const double crPartials23 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crPartials24 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crPartials25 = crPartials10*crPartials24;
const double crPartials26 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crPartials27 = crPartials12*crPartials26;
const double crPartials28 = 1.0/dt;
const double crPartials29 = crPartials28*time_coeff;
const double crPartials30 = crPartials23*crPartials29;
const double crPartials31 = 1.0*N[0]*(t[0] - tn[0]) + 1.0*N[1]*(t[1] - tn[1]) + 1.0*N[2]*(t[2] - tn[2]) + 1.0*N[3]*(t[3] - tn[3]);
const double crPartials32 = -crPartials23*crPartials25 - crPartials23*crPartials27 - crPartials30*crPartials31;
const double crPartials33 = N[0]*(crPartials17 - crPartials2*sourcen[0]) + N[1]*(crPartials18 - crPartials2*sourcen[1]) + N[2]*(crPartials19 - crPartials2*sourcen[2]) + N[3]*(-crPartials2*sourcen[3] + crPartials20) - crPartials22 + crPartials32;
const double crPartials34 = speed*stab_c2/h;
const double crPartials35 = crPartials13*stab_c3;
const double crPartials36 = abs_c*crPartials34 + crPartials16*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3]) + crPartials30*dyn_tau + crPartials35;
const double crPartials37 = pow(crPartials36, -2);
const double crPartials38 = 1.0*crPartials37;
const double crPartials39 = crPartials33*crPartials38;
const double crPartials40 = crPartials16*crPartials39;
const double crPartials41 = crPartials0*crPartials23*crPartials24;
const double crPartials42 = crPartials11*crPartials23*crPartials26;
const double crPartials43 = crPartials0*crPartials10 + crPartials11*crPartials12 - crPartials15*crPartials40 + crPartials40*crPartials41 + crPartials40*crPartials42;
const double crPartials44 = N[0]*gauss_weight;
const double crPartials45 = 1.0/crPartials36;
const double crPartials46 = 1.0*crPartials45;
const double crPartials47 = crPartials14*crPartials46;
const double crPartials48 = crPartials21*crPartials46;
const double crPartials49 = crPartials39*stab_c3;
const double crPartials50 = crPartials14*crPartials21 - crPartials14*crPartials35*crPartials39 - crPartials22*crPartials47 + crPartials33*crPartials47 + crPartials41*crPartials48 + crPartials41*crPartials49 + crPartials42*crPartials48 + crPartials42*crPartials49;
const double crPartials51 = crPartials29*crPartials31;
const double crPartials52 = crPartials25 + crPartials27;
const double crPartials53 = crPartials51 + crPartials52;
const double crPartials54 = crPartials46*crPartials53;
const double crPartials55 = crPartials29*crPartials39*dyn_tau;
const double crPartials56 = -crPartials2;
const double crPartials57 = 1.0*crPartials0*crPartials24*crPartials33*crPartials45 + 1.0*crPartials11*crPartials26*crPartials33*crPartials45 + 1.0*crPartials13*crPartials14*crPartials28*crPartials33*crPartials37*dyn_tau*time_coeff + 1.0*crPartials13*crPartials14*crPartials45*crPartials53 - crPartials14*crPartials51 - crPartials14*crPartials52 - crPartials34*crPartials38*sign_c*(-crPartials15 + crPartials41 + crPartials42)*(N[0]*(crPartials17 + crPartials56*sourcen[0]) + N[1]*(crPartials18 + crPartials56*sourcen[1]) + N[2]*(crPartials19 + crPartials56*sourcen[2]) + N[3]*(crPartials20 + crPartials56*sourcen[3]) - crPartials13*(N[0]*(crPartials1 + crPartials56*tn[0]) + N[1]*(crPartials4 + crPartials56*tn[1]) + N[2]*(crPartials56*tn[2] + crPartials6) + N[3]*(crPartials56*tn[3] + crPartials8)) + crPartials32) - crPartials41*crPartials54 - crPartials41*crPartials55 - crPartials42*crPartials54 - crPartials42*crPartials55;
const double crPartials58 = crPartials15*crPartials46;
const double crPartials59 = crPartials46*theta;
const double crPartials60 = crPartials2*crPartials46;
const double crPartials61 = -crPartials14*crPartials2 + crPartials14*theta + crPartials2*crPartials58 + crPartials41*crPartials59 - crPartials41*crPartials60 + crPartials42*crPartials59 - crPartials42*crPartials60 - crPartials58*theta;
const double crPartials62 = N[1]*gauss_weight;
const double crPartials63 = N[2]*gauss_weight;
const double crPartials64 = N[3]*gauss_weight;
rPartials(0,0)+=crPartials43*crPartials44;
rPartials(0,1)+=crPartials44*crPartials50;
rPartials(0,2)+=-crPartials44*crPartials57;
rPartials(0,3)+=-crPartials44*crPartials61;
rPartials(1,0)+=crPartials43*crPartials62;
rPartials(1,1)+=crPartials50*crPartials62;
rPartials(1,2)+=-crPartials57*crPartials62;
rPartials(1,3)+=-crPartials61*crPartials62;
rPartials(2,0)+=crPartials43*crPartials63;
rPartials(2,1)+=crPartials50*crPartials63;
rPartials(2,2)+=-crPartials57*crPartials63;
rPartials(2,3)+=-crPartials61*crPartials63;
rPartials(3,0)+=crPartials43*crPartials64;
rPartials(3,1)+=crPartials50*crPartials64;
rPartials(3,2)+=-crPartials57*crPartials64;
rPartials(3,3)+=-crPartials61*crPartials64;

    }
}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<3,4,true>>::AddTransportDerivatives(
    const TransportTopologyOptimizationElementData<3,4,true>& rData, Matrix& rOutput,
    bool VelocityDerivative) const
{
    const auto& D = rData.Conductivity;
    const auto& k = rData.Decay;
    const auto& c = rData.ConvectionCoefficient;
    const auto& N = rData.N;
    const auto& DN = rData.DN_DX;
    const auto& t = rData.Temperature;
    const auto& tn = rData.Temperature_OldStep1;
    const auto& t_adj = rData.Temperature_adj;
    const auto& source = rData.SourceTerm;
    const auto& sourcen = rData.SourceTerm_OldStep1;
    const BoundedMatrix<double,3,4> vconv = rData.ConvectionVelocity - rData.MeshVelocity;
    const double h = rData.ElementSize;
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;
    const double dyn_tau = rData.DynamicTau;
    constexpr double stab_c1 = 4.0, stab_c2 = 2.0, stab_c3 = 2.0;
    const double gauss_weight = rData.Weight;
    const double coefficient = inner_prod(c, N);
    const double abs_c = std::abs(coefficient);
    const double speed = norm_2(prod(trans(vconv), N));
    if (VelocityDerivative) {
        const double inverse_speed = speed > 0.0 ? 1.0 / speed : 0.0;
        auto& rVelocity = rOutput;
        const double crVelocity0 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crVelocity1 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crVelocity2 = crVelocity0*crVelocity1;
const double crVelocity3 = t[0]*theta;
const double crVelocity4 = theta - 1.0;
const double crVelocity5 = crVelocity3 - crVelocity4*tn[0];
const double crVelocity6 = t[1]*theta;
const double crVelocity7 = -crVelocity4*tn[1] + crVelocity6;
const double crVelocity8 = t[2]*theta;
const double crVelocity9 = -crVelocity4*tn[2] + crVelocity8;
const double crVelocity10 = t[3]*theta;
const double crVelocity11 = crVelocity10 - crVelocity4*tn[3];
const double crVelocity12 = DN(0,0)*crVelocity5 + DN(1,0)*crVelocity7 + DN(2,0)*crVelocity9 + DN(3,0)*crVelocity11;
const double crVelocity13 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crVelocity14 = crVelocity0*crVelocity13;
const double crVelocity15 = abs_c*stab_c2/h;
const double crVelocity16 = crVelocity1*time_coeff/dt;
const double crVelocity17 = crVelocity13*stab_c3 + crVelocity15*speed + crVelocity16*dyn_tau + stab_c1*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3])/pow(h, 2);
const double crVelocity18 = 1.0/crVelocity17;
const double crVelocity19 = crVelocity1*crVelocity14*crVelocity18;
const double crVelocity20 = pow(crVelocity1, 2);
const double crVelocity21 = crVelocity12*crVelocity20;
const double crVelocity22 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crVelocity23 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crVelocity24 = crVelocity18*crVelocity23;
const double crVelocity25 = crVelocity22*crVelocity24;
const double crVelocity26 = crVelocity18*crVelocity21;
const double crVelocity27 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crVelocity28 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crVelocity29 = crVelocity27*crVelocity28;
const double crVelocity30 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crVelocity31 = DN(0,2)*t_adj[0] + DN(1,2)*t_adj[1] + DN(2,2)*t_adj[2] + DN(3,2)*t_adj[3];
const double crVelocity32 = crVelocity30*crVelocity31;
const double crVelocity33 = source[0]*theta;
const double crVelocity34 = source[1]*theta;
const double crVelocity35 = source[2]*theta;
const double crVelocity36 = source[3]*theta;
const double crVelocity37 = crVelocity1*crVelocity22;
const double crVelocity38 = DN(0,1)*crVelocity5 + DN(1,1)*crVelocity7 + DN(2,1)*crVelocity9 + DN(3,1)*crVelocity11;
const double crVelocity39 = crVelocity1*crVelocity27;
const double crVelocity40 = DN(0,2)*crVelocity5 + DN(1,2)*crVelocity7 + DN(2,2)*crVelocity9 + DN(3,2)*crVelocity11;
const double crVelocity41 = crVelocity1*crVelocity30;
const double crVelocity42 = crVelocity12*crVelocity37 + 1.0*crVelocity16*(N[0]*(t[0] - tn[0]) + N[1]*(t[1] - tn[1]) + N[2]*(t[2] - tn[2]) + N[3]*(t[3] - tn[3])) + crVelocity38*crVelocity39 + crVelocity40*crVelocity41;
const double crVelocity43 = crVelocity1*(N[0]*(crVelocity33 - crVelocity4*sourcen[0]) + N[1]*(crVelocity34 - crVelocity4*sourcen[1]) + N[2]*(crVelocity35 - crVelocity4*sourcen[2]) + N[3]*(crVelocity36 - crVelocity4*sourcen[3]) - crVelocity13*(N[0]*crVelocity5 + N[1]*crVelocity7 + N[2]*crVelocity9 + N[3]*crVelocity11) - crVelocity42);
const double crVelocity44 = -crVelocity4;
const double crVelocity45 = 1.0*crVelocity15*inverse_speed*(-crVelocity14 + crVelocity23*crVelocity37 + crVelocity28*crVelocity39 + crVelocity31*crVelocity41)*(N[0]*(crVelocity33 + crVelocity44*sourcen[0]) + N[1]*(crVelocity34 + crVelocity44*sourcen[1]) + N[2]*(crVelocity35 + crVelocity44*sourcen[2]) + N[3]*(crVelocity36 + crVelocity44*sourcen[3]) - crVelocity13*(N[0]*(crVelocity3 + crVelocity44*tn[0]) + N[1]*(crVelocity44*tn[1] + crVelocity6) + N[2]*(crVelocity44*tn[2] + crVelocity8) + N[3]*(crVelocity10 + crVelocity44*tn[3])) - crVelocity42)/pow(crVelocity17, 2);
const double crVelocity46 = -crVelocity12*crVelocity19 + crVelocity12*crVelocity2 - crVelocity2*(DN(0,0)*t[0] + DN(1,0)*t[1] + DN(2,0)*t[2] + DN(3,0)*t[3]) + crVelocity21*crVelocity25 + crVelocity22*crVelocity45 - crVelocity24*crVelocity43 + crVelocity26*crVelocity29 + crVelocity26*crVelocity32;
const double crVelocity47 = N[0]*gauss_weight;
const double crVelocity48 = crVelocity20*crVelocity38;
const double crVelocity49 = crVelocity18*crVelocity48;
const double crVelocity50 = crVelocity18*crVelocity43;
const double crVelocity51 = -crVelocity19*crVelocity38 + crVelocity2*crVelocity38 - crVelocity2*(DN(0,1)*t[0] + DN(1,1)*t[1] + DN(2,1)*t[2] + DN(3,1)*t[3]) + crVelocity25*crVelocity48 + crVelocity27*crVelocity45 - crVelocity28*crVelocity50 + crVelocity29*crVelocity49 + crVelocity32*crVelocity49;
const double crVelocity52 = crVelocity20*crVelocity40;
const double crVelocity53 = crVelocity18*crVelocity52;
const double crVelocity54 = -crVelocity19*crVelocity40 + crVelocity2*crVelocity40 - crVelocity2*(DN(0,2)*t[0] + DN(1,2)*t[1] + DN(2,2)*t[2] + DN(3,2)*t[3]) + crVelocity25*crVelocity52 + crVelocity29*crVelocity53 + crVelocity30*crVelocity45 - crVelocity31*crVelocity50 + crVelocity32*crVelocity53;
const double crVelocity55 = N[1]*gauss_weight;
const double crVelocity56 = N[2]*gauss_weight;
const double crVelocity57 = N[3]*gauss_weight;
rVelocity(0,0)+=-crVelocity46*crVelocity47;
rVelocity(0,1)+=-crVelocity47*crVelocity51;
rVelocity(0,2)+=-crVelocity47*crVelocity54;
rVelocity(1,0)+=-crVelocity46*crVelocity55;
rVelocity(1,1)+=-crVelocity51*crVelocity55;
rVelocity(1,2)+=-crVelocity54*crVelocity55;
rVelocity(2,0)+=-crVelocity46*crVelocity56;
rVelocity(2,1)+=-crVelocity51*crVelocity56;
rVelocity(2,2)+=-crVelocity54*crVelocity56;
rVelocity(3,0)+=-crVelocity46*crVelocity57;
rVelocity(3,1)+=-crVelocity51*crVelocity57;
rVelocity(3,2)+=-crVelocity54*crVelocity57;

    } else {
        const double sign_c = (coefficient > 0.0) - (coefficient < 0.0);
        auto& rPartials = rOutput;
        const double crPartials0 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crPartials1 = t[0]*theta;
const double crPartials2 = theta - 1.0;
const double crPartials3 = crPartials1 - crPartials2*tn[0];
const double crPartials4 = t[1]*theta;
const double crPartials5 = -crPartials2*tn[1] + crPartials4;
const double crPartials6 = t[2]*theta;
const double crPartials7 = -crPartials2*tn[2] + crPartials6;
const double crPartials8 = t[3]*theta;
const double crPartials9 = -crPartials2*tn[3] + crPartials8;
const double crPartials10 = DN(0,0)*crPartials3 + DN(1,0)*crPartials5 + DN(2,0)*crPartials7 + DN(3,0)*crPartials9;
const double crPartials11 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crPartials12 = DN(0,1)*crPartials3 + DN(1,1)*crPartials5 + DN(2,1)*crPartials7 + DN(3,1)*crPartials9;
const double crPartials13 = DN(0,2)*t_adj[0] + DN(1,2)*t_adj[1] + DN(2,2)*t_adj[2] + DN(3,2)*t_adj[3];
const double crPartials14 = DN(0,2)*crPartials3 + DN(1,2)*crPartials5 + DN(2,2)*crPartials7 + DN(3,2)*crPartials9;
const double crPartials15 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crPartials16 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crPartials17 = crPartials15*crPartials16;
const double crPartials18 = stab_c1/pow(h, 2);
const double crPartials19 = N[0]*crPartials3 + N[1]*crPartials5 + N[2]*crPartials7 + N[3]*crPartials9;
const double crPartials20 = crPartials15*crPartials19;
const double crPartials21 = source[0]*theta;
const double crPartials22 = source[1]*theta;
const double crPartials23 = source[2]*theta;
const double crPartials24 = source[3]*theta;
const double crPartials25 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crPartials26 = N[0]*vconv(0,0) + N[1]*vconv(1,0) + N[2]*vconv(2,0) + N[3]*vconv(3,0);
const double crPartials27 = crPartials10*crPartials26;
const double crPartials28 = N[0]*vconv(0,1) + N[1]*vconv(1,1) + N[2]*vconv(2,1) + N[3]*vconv(3,1);
const double crPartials29 = crPartials12*crPartials28;
const double crPartials30 = N[0]*vconv(0,2) + N[1]*vconv(1,2) + N[2]*vconv(2,2) + N[3]*vconv(3,2);
const double crPartials31 = crPartials14*crPartials30;
const double crPartials32 = 1.0/dt;
const double crPartials33 = crPartials32*time_coeff;
const double crPartials34 = crPartials25*crPartials33;
const double crPartials35 = 1.0*N[0]*(t[0] - tn[0]) + 1.0*N[1]*(t[1] - tn[1]) + 1.0*N[2]*(t[2] - tn[2]) + 1.0*N[3]*(t[3] - tn[3]);
const double crPartials36 = crPartials25*crPartials27 + crPartials25*crPartials29 + crPartials25*crPartials31 + crPartials34*crPartials35;
const double crPartials37 = -N[0]*(-crPartials2*sourcen[0] + crPartials21) - N[1]*(-crPartials2*sourcen[1] + crPartials22) - N[2]*(-crPartials2*sourcen[2] + crPartials23) - N[3]*(-crPartials2*sourcen[3] + crPartials24) + crPartials20 + crPartials36;
const double crPartials38 = speed*stab_c2/h;
const double crPartials39 = abs_c*crPartials38 + crPartials15*stab_c3 + crPartials18*(D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3]) + crPartials34*dyn_tau;
const double crPartials40 = pow(crPartials39, -2);
const double crPartials41 = 1.0*crPartials40;
const double crPartials42 = crPartials37*crPartials41;
const double crPartials43 = crPartials18*crPartials42;
const double crPartials44 = crPartials0*crPartials25*crPartials26;
const double crPartials45 = crPartials11*crPartials25*crPartials28;
const double crPartials46 = crPartials13*crPartials25*crPartials30;
const double crPartials47 = crPartials0*crPartials10 + crPartials11*crPartials12 + crPartials13*crPartials14 + crPartials17*crPartials43 - crPartials43*crPartials44 - crPartials43*crPartials45 - crPartials43*crPartials46;
const double crPartials48 = N[0]*gauss_weight;
const double crPartials49 = 1.0/crPartials39;
const double crPartials50 = 1.0*crPartials49;
const double crPartials51 = crPartials16*crPartials50;
const double crPartials52 = crPartials42*stab_c3;
const double crPartials53 = 1.0*crPartials0*crPartials19*crPartials25*crPartials26*crPartials49 + 1.0*crPartials11*crPartials19*crPartials25*crPartials28*crPartials49 + 1.0*crPartials13*crPartials19*crPartials25*crPartials30*crPartials49 + 1.0*crPartials15*crPartials16*crPartials37*crPartials40*stab_c3 + crPartials16*crPartials19 - crPartials20*crPartials51 - crPartials37*crPartials51 - crPartials44*crPartials52 - crPartials45*crPartials52 - crPartials46*crPartials52;
const double crPartials54 = crPartials33*crPartials35;
const double crPartials55 = crPartials27 + crPartials29 + crPartials31;
const double crPartials56 = crPartials54 + crPartials55;
const double crPartials57 = crPartials50*crPartials56;
const double crPartials58 = -crPartials37;
const double crPartials59 = crPartials33*crPartials41*crPartials58*dyn_tau;
const double crPartials60 = -crPartials2;
const double crPartials61 = 1.0*crPartials0*crPartials26*crPartials49*crPartials58 + 1.0*crPartials11*crPartials28*crPartials49*crPartials58 + 1.0*crPartials13*crPartials30*crPartials49*crPartials58 + 1.0*crPartials15*crPartials16*crPartials32*crPartials40*crPartials58*dyn_tau*time_coeff + 1.0*crPartials15*crPartials16*crPartials49*crPartials56 - crPartials16*crPartials54 - crPartials16*crPartials55 - crPartials38*crPartials41*sign_c*(-crPartials17 + crPartials44 + crPartials45 + crPartials46)*(N[0]*(crPartials21 + crPartials60*sourcen[0]) + N[1]*(crPartials22 + crPartials60*sourcen[1]) + N[2]*(crPartials23 + crPartials60*sourcen[2]) + N[3]*(crPartials24 + crPartials60*sourcen[3]) - crPartials15*(N[0]*(crPartials1 + crPartials60*tn[0]) + N[1]*(crPartials4 + crPartials60*tn[1]) + N[2]*(crPartials6 + crPartials60*tn[2]) + N[3]*(crPartials60*tn[3] + crPartials8)) - crPartials36) - crPartials44*crPartials57 - crPartials44*crPartials59 - crPartials45*crPartials57 - crPartials45*crPartials59 - crPartials46*crPartials57 - crPartials46*crPartials59;
const double crPartials62 = crPartials17*crPartials50;
const double crPartials63 = crPartials50*theta;
const double crPartials64 = crPartials2*crPartials50;
const double crPartials65 = -crPartials16*crPartials2 + crPartials16*theta + crPartials2*crPartials62 + crPartials44*crPartials63 - crPartials44*crPartials64 + crPartials45*crPartials63 - crPartials45*crPartials64 + crPartials46*crPartials63 - crPartials46*crPartials64 - crPartials62*theta;
const double crPartials66 = N[1]*gauss_weight;
const double crPartials67 = N[2]*gauss_weight;
const double crPartials68 = N[3]*gauss_weight;
rPartials(0,0)+=crPartials47*crPartials48;
rPartials(0,1)+=crPartials48*crPartials53;
rPartials(0,2)+=-crPartials48*crPartials61;
rPartials(0,3)+=-crPartials48*crPartials65;
rPartials(1,0)+=crPartials47*crPartials66;
rPartials(1,1)+=crPartials53*crPartials66;
rPartials(1,2)+=-crPartials61*crPartials66;
rPartials(1,3)+=-crPartials65*crPartials66;
rPartials(2,0)+=crPartials47*crPartials67;
rPartials(2,1)+=crPartials53*crPartials67;
rPartials(2,2)+=-crPartials61*crPartials67;
rPartials(2,3)+=-crPartials65*crPartials67;
rPartials(3,0)+=crPartials47*crPartials68;
rPartials(3,1)+=crPartials53*crPartials68;
rPartials(3,2)+=-crPartials61*crPartials68;
rPartials(3,3)+=-crPartials65*crPartials68;

    }
}

template <>
void TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointLHSContributionAdjoint(
    TransportTopologyOptimizationElementData<2,3,true> & rData,
    MatrixType& rLHS)
{
    const array_1d<double,3> D = rData.Conductivity;
    const array_1d<double,3> k = rData.Decay;
    const array_1d<double,3> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,3> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = crLHS3*theta;
const double crLHS13 = crLHS12*(crLHS11 + crLHS9);
const double crLHS14 = N[0]*crLHS2;
const double crLHS15 = 1.0*N[0]*crLHS4;
const double crLHS16 = crLHS11*crLHS12 + crLHS12*crLHS9 + crLHS14 + crLHS15;
const double crLHS17 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS18 = 1.0*crLHS17*crLHS3;
const double crLHS19 = crLHS16*crLHS18;
const double crLHS20 = DN(1,0)*crLHS8;
const double crLHS21 = DN(1,1)*crLHS10;
const double crLHS22 = N[1]*crLHS14 + N[1]*crLHS15 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1));
const double crLHS23 = DN(2,0)*crLHS8;
const double crLHS24 = DN(2,1)*crLHS10;
const double crLHS25 = N[2]*crLHS14 + N[2]*crLHS15 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1));
const double crLHS26 = crLHS12*(crLHS20 + crLHS21);
const double crLHS27 = N[1]*crLHS2;
const double crLHS28 = N[1]*crLHS5;
const double crLHS29 = crLHS12*crLHS20 + crLHS12*crLHS21 + crLHS27 + crLHS28;
const double crLHS30 = crLHS18*crLHS29;
const double crLHS31 = pow(N[1], 2);
const double crLHS32 = N[2]*crLHS27 + N[2]*crLHS28 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1));
const double crLHS33 = crLHS12*(crLHS23 + crLHS24);
const double crLHS34 = N[2]*crLHS2 + N[2]*crLHS5 + crLHS12*crLHS23 + crLHS12*crLHS24;
const double crLHS35 = crLHS18*crLHS34;
const double crLHS36 = pow(N[2], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS17 - N[0]*crLHS13 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS19 - crLHS19*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS17 - N[1]*crLHS13 - crLHS19*crLHS20 - crLHS19*crLHS21 - crLHS22);
rLHS(0,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS17 - N[2]*crLHS13 - crLHS19*crLHS23 - crLHS19*crLHS24 - crLHS25);
rLHS(1,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS29 - N[0]*crLHS26 - crLHS11*crLHS30 - crLHS22 - crLHS30*crLHS9);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS29 - N[1]*crLHS26 - crLHS2*crLHS31 - crLHS20*crLHS30 - crLHS21*crLHS30 - crLHS31*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS29 - N[2]*crLHS26 - crLHS23*crLHS30 - crLHS24*crLHS30 - crLHS32);
rLHS(2,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS34 - N[0]*crLHS33 - crLHS11*crLHS35 - crLHS25 - crLHS35*crLHS9);
rLHS(2,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS34 - N[1]*crLHS33 - crLHS20*crLHS35 - crLHS21*crLHS35 - crLHS32);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS34 - N[2]*crLHS33 - crLHS2*crLHS36 - crLHS23*crLHS35 - crLHS24*crLHS35 - crLHS36*crLHS5 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2)));

}

template <>
void TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,4,true>>::ComputeGaussPointLHSContributionAdjoint(
    TransportTopologyOptimizationElementData<2,4,true> & rData,
    MatrixType& rLHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,2,4> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0) + N[3]*vconv_adj(3,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1) + N[3]*vconv_adj(3,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = crLHS3*theta;
const double crLHS13 = crLHS12*(crLHS11 + crLHS9);
const double crLHS14 = N[0]*crLHS2;
const double crLHS15 = 1.0*N[0]*crLHS4;
const double crLHS16 = crLHS11*crLHS12 + crLHS12*crLHS9 + crLHS14 + crLHS15;
const double crLHS17 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS18 = 1.0*crLHS17*crLHS3;
const double crLHS19 = crLHS16*crLHS18;
const double crLHS20 = DN(1,0)*crLHS8;
const double crLHS21 = DN(1,1)*crLHS10;
const double crLHS22 = N[1]*crLHS14 + N[1]*crLHS15 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1));
const double crLHS23 = DN(2,0)*crLHS8;
const double crLHS24 = DN(2,1)*crLHS10;
const double crLHS25 = N[2]*crLHS14 + N[2]*crLHS15 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1));
const double crLHS26 = DN(3,0)*crLHS8;
const double crLHS27 = DN(3,1)*crLHS10;
const double crLHS28 = N[3]*crLHS14 + N[3]*crLHS15 + crLHS7*(DN(0,0)*DN(3,0) + DN(0,1)*DN(3,1));
const double crLHS29 = crLHS12*(crLHS20 + crLHS21);
const double crLHS30 = N[1]*crLHS2;
const double crLHS31 = N[1]*crLHS5;
const double crLHS32 = crLHS12*crLHS20 + crLHS12*crLHS21 + crLHS30 + crLHS31;
const double crLHS33 = crLHS18*crLHS32;
const double crLHS34 = pow(N[1], 2);
const double crLHS35 = N[2]*crLHS30 + N[2]*crLHS31 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1));
const double crLHS36 = N[3]*crLHS30 + N[3]*crLHS31 + crLHS7*(DN(1,0)*DN(3,0) + DN(1,1)*DN(3,1));
const double crLHS37 = crLHS12*(crLHS23 + crLHS24);
const double crLHS38 = N[2]*crLHS2;
const double crLHS39 = N[2]*crLHS5;
const double crLHS40 = crLHS12*crLHS23 + crLHS12*crLHS24 + crLHS38 + crLHS39;
const double crLHS41 = crLHS18*crLHS40;
const double crLHS42 = pow(N[2], 2);
const double crLHS43 = N[3]*crLHS38 + N[3]*crLHS39 + crLHS7*(DN(2,0)*DN(3,0) + DN(2,1)*DN(3,1));
const double crLHS44 = crLHS12*(crLHS26 + crLHS27);
const double crLHS45 = N[3]*crLHS2 + N[3]*crLHS5 + crLHS12*crLHS26 + crLHS12*crLHS27;
const double crLHS46 = crLHS18*crLHS45;
const double crLHS47 = pow(N[3], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS17 - N[0]*crLHS13 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS19 - crLHS19*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS17 - N[1]*crLHS13 - crLHS19*crLHS20 - crLHS19*crLHS21 - crLHS22);
rLHS(0,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS17 - N[2]*crLHS13 - crLHS19*crLHS23 - crLHS19*crLHS24 - crLHS25);
rLHS(0,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS16*crLHS17 - N[3]*crLHS13 - crLHS19*crLHS26 - crLHS19*crLHS27 - crLHS28);
rLHS(1,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS32 - N[0]*crLHS29 - crLHS11*crLHS33 - crLHS22 - crLHS33*crLHS9);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS32 - N[1]*crLHS29 - crLHS2*crLHS34 - crLHS20*crLHS33 - crLHS21*crLHS33 - crLHS34*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS32 - N[2]*crLHS29 - crLHS23*crLHS33 - crLHS24*crLHS33 - crLHS35);
rLHS(1,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS32 - N[3]*crLHS29 - crLHS26*crLHS33 - crLHS27*crLHS33 - crLHS36);
rLHS(2,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS40 - N[0]*crLHS37 - crLHS11*crLHS41 - crLHS25 - crLHS41*crLHS9);
rLHS(2,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS40 - N[1]*crLHS37 - crLHS20*crLHS41 - crLHS21*crLHS41 - crLHS35);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS40 - N[2]*crLHS37 - crLHS2*crLHS42 - crLHS23*crLHS41 - crLHS24*crLHS41 - crLHS42*crLHS5 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2)));
rLHS(2,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS40 - N[3]*crLHS37 - crLHS26*crLHS41 - crLHS27*crLHS41 - crLHS43);
rLHS(3,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS17*crLHS45 - N[0]*crLHS44 - crLHS11*crLHS46 - crLHS28 - crLHS46*crLHS9);
rLHS(3,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS17*crLHS45 - N[1]*crLHS44 - crLHS20*crLHS46 - crLHS21*crLHS46 - crLHS36);
rLHS(3,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS17*crLHS45 - N[2]*crLHS44 - crLHS23*crLHS46 - crLHS24*crLHS46 - crLHS43);
rLHS(3,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS17*crLHS45 - N[3]*crLHS44 - crLHS2*crLHS47 - crLHS26*crLHS46 - crLHS27*crLHS46 - crLHS47*crLHS5 - crLHS7*(pow(DN(3,0), 2) + pow(DN(3,1), 2)));

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointLHSContributionAdjoint(
    TransportTopologyOptimizationElementData<3,4,true>& rData,
    MatrixType& rLHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    const BoundedMatrix<double,3,4> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;

    // Assemble LHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL LHS MATRIX
    const double crLHS0 = pow(N[0], 2);
const double crLHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crLHS2 = crLHS1*theta;
const double crLHS3 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crLHS4 = crLHS3*time_coeff/dt;
const double crLHS5 = 1.0*crLHS4;
const double crLHS6 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crLHS7 = crLHS6*theta;
const double crLHS8 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0) + N[3]*vconv_adj(3,0);
const double crLHS9 = DN(0,0)*crLHS8;
const double crLHS10 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1) + N[3]*vconv_adj(3,1);
const double crLHS11 = DN(0,1)*crLHS10;
const double crLHS12 = N[0]*vconv_adj(0,2) + N[1]*vconv_adj(1,2) + N[2]*vconv_adj(2,2) + N[3]*vconv_adj(3,2);
const double crLHS13 = DN(0,2)*crLHS12;
const double crLHS14 = crLHS3*theta;
const double crLHS15 = crLHS14*(crLHS11 + crLHS13 + crLHS9);
const double crLHS16 = 1.0/(crLHS1*stab_c3 + crLHS4*dyn_tau + crLHS6*stab_c1/pow(h, 2) + stab_c2*sqrt(pow(crLHS10, 2) + pow(crLHS12, 2) + pow(crLHS8, 2))*fabs(crLHS3)/h);
const double crLHS17 = N[0]*crLHS2;
const double crLHS18 = 1.0*N[0]*crLHS4;
const double crLHS19 = crLHS11*crLHS14 + crLHS13*crLHS14 + crLHS14*crLHS9 + crLHS17 + crLHS18;
const double crLHS20 = 1.0*crLHS16*crLHS3;
const double crLHS21 = crLHS19*crLHS20;
const double crLHS22 = DN(1,0)*crLHS8;
const double crLHS23 = DN(1,1)*crLHS10;
const double crLHS24 = DN(1,2)*crLHS12;
const double crLHS25 = N[1]*crLHS17 + N[1]*crLHS18 + crLHS7*(DN(0,0)*DN(1,0) + DN(0,1)*DN(1,1) + DN(0,2)*DN(1,2));
const double crLHS26 = DN(2,0)*crLHS8;
const double crLHS27 = DN(2,1)*crLHS10;
const double crLHS28 = DN(2,2)*crLHS12;
const double crLHS29 = N[2]*crLHS17 + N[2]*crLHS18 + crLHS7*(DN(0,0)*DN(2,0) + DN(0,1)*DN(2,1) + DN(0,2)*DN(2,2));
const double crLHS30 = DN(3,0)*crLHS8;
const double crLHS31 = DN(3,1)*crLHS10;
const double crLHS32 = DN(3,2)*crLHS12;
const double crLHS33 = N[3]*crLHS17 + N[3]*crLHS18 + crLHS7*(DN(0,0)*DN(3,0) + DN(0,1)*DN(3,1) + DN(0,2)*DN(3,2));
const double crLHS34 = crLHS14*(crLHS22 + crLHS23 + crLHS24);
const double crLHS35 = N[1]*crLHS2;
const double crLHS36 = N[1]*crLHS5;
const double crLHS37 = crLHS14*crLHS22 + crLHS14*crLHS23 + crLHS14*crLHS24 + crLHS35 + crLHS36;
const double crLHS38 = crLHS20*crLHS37;
const double crLHS39 = pow(N[1], 2);
const double crLHS40 = N[2]*crLHS35 + N[2]*crLHS36 + crLHS7*(DN(1,0)*DN(2,0) + DN(1,1)*DN(2,1) + DN(1,2)*DN(2,2));
const double crLHS41 = N[3]*crLHS35 + N[3]*crLHS36 + crLHS7*(DN(1,0)*DN(3,0) + DN(1,1)*DN(3,1) + DN(1,2)*DN(3,2));
const double crLHS42 = crLHS14*(crLHS26 + crLHS27 + crLHS28);
const double crLHS43 = N[2]*crLHS2;
const double crLHS44 = N[2]*crLHS5;
const double crLHS45 = crLHS14*crLHS26 + crLHS14*crLHS27 + crLHS14*crLHS28 + crLHS43 + crLHS44;
const double crLHS46 = crLHS20*crLHS45;
const double crLHS47 = pow(N[2], 2);
const double crLHS48 = N[3]*crLHS43 + N[3]*crLHS44 + crLHS7*(DN(2,0)*DN(3,0) + DN(2,1)*DN(3,1) + DN(2,2)*DN(3,2));
const double crLHS49 = crLHS14*(crLHS30 + crLHS31 + crLHS32);
const double crLHS50 = N[3]*crLHS2 + N[3]*crLHS5 + crLHS14*crLHS30 + crLHS14*crLHS31 + crLHS14*crLHS32;
const double crLHS51 = crLHS20*crLHS50;
const double crLHS52 = pow(N[3], 2);
rLHS(0,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS19 - N[0]*crLHS15 - crLHS0*crLHS2 - crLHS0*crLHS5 - crLHS11*crLHS21 - crLHS13*crLHS21 - crLHS21*crLHS9 - crLHS7*(pow(DN(0,0), 2) + pow(DN(0,1), 2) + pow(DN(0,2), 2)));
rLHS(0,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS19 - N[1]*crLHS15 - crLHS21*crLHS22 - crLHS21*crLHS23 - crLHS21*crLHS24 - crLHS25);
rLHS(0,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS19 - N[2]*crLHS15 - crLHS21*crLHS26 - crLHS21*crLHS27 - crLHS21*crLHS28 - crLHS29);
rLHS(0,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS16*crLHS19 - N[3]*crLHS15 - crLHS21*crLHS30 - crLHS21*crLHS31 - crLHS21*crLHS32 - crLHS33);
rLHS(1,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS37 - N[0]*crLHS34 - crLHS11*crLHS38 - crLHS13*crLHS38 - crLHS25 - crLHS38*crLHS9);
rLHS(1,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS37 - N[1]*crLHS34 - crLHS2*crLHS39 - crLHS22*crLHS38 - crLHS23*crLHS38 - crLHS24*crLHS38 - crLHS39*crLHS5 - crLHS7*(pow(DN(1,0), 2) + pow(DN(1,1), 2) + pow(DN(1,2), 2)));
rLHS(1,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS37 - N[2]*crLHS34 - crLHS26*crLHS38 - crLHS27*crLHS38 - crLHS28*crLHS38 - crLHS40);
rLHS(1,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS16*crLHS37 - N[3]*crLHS34 - crLHS30*crLHS38 - crLHS31*crLHS38 - crLHS32*crLHS38 - crLHS41);
rLHS(2,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS45 - N[0]*crLHS42 - crLHS11*crLHS46 - crLHS13*crLHS46 - crLHS29 - crLHS46*crLHS9);
rLHS(2,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS45 - N[1]*crLHS42 - crLHS22*crLHS46 - crLHS23*crLHS46 - crLHS24*crLHS46 - crLHS40);
rLHS(2,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS45 - N[2]*crLHS42 - crLHS2*crLHS47 - crLHS26*crLHS46 - crLHS27*crLHS46 - crLHS28*crLHS46 - crLHS47*crLHS5 - crLHS7*(pow(DN(2,0), 2) + pow(DN(2,1), 2) + pow(DN(2,2), 2)));
rLHS(2,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS16*crLHS45 - N[3]*crLHS42 - crLHS30*crLHS46 - crLHS31*crLHS46 - crLHS32*crLHS46 - crLHS48);
rLHS(3,0)+=-gauss_weight*(1.0*N[0]*crLHS1*crLHS16*crLHS50 - N[0]*crLHS49 - crLHS11*crLHS51 - crLHS13*crLHS51 - crLHS33 - crLHS51*crLHS9);
rLHS(3,1)+=-gauss_weight*(1.0*N[1]*crLHS1*crLHS16*crLHS50 - N[1]*crLHS49 - crLHS22*crLHS51 - crLHS23*crLHS51 - crLHS24*crLHS51 - crLHS41);
rLHS(3,2)+=-gauss_weight*(1.0*N[2]*crLHS1*crLHS16*crLHS50 - N[2]*crLHS49 - crLHS26*crLHS51 - crLHS27*crLHS51 - crLHS28*crLHS51 - crLHS48);
rLHS(3,3)+=-gauss_weight*(1.0*N[3]*crLHS1*crLHS16*crLHS50 - N[3]*crLHS49 - crLHS2*crLHS52 - crLHS30*crLHS51 - crLHS31*crLHS51 - crLHS32*crLHS51 - crLHS5*crLHS52 - crLHS7*(pow(DN(3,0), 2) + pow(DN(3,1), 2) + pow(DN(3,2), 2)));

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,3,true>>::ComputeGaussPointRHSContributionAdjoint(
    TransportTopologyOptimizationElementData<2,3,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,3> D = rData.Conductivity;
    const array_1d<double,3> k = rData.Decay;
    const array_1d<double,3> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,3>& N = rData.N;
    const BoundedMatrix<double,3,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    Vector functional_weights = rData.Functional_Weights; //  functional terms weights

    const array_1d<double,3>& t_adj = rData.Temperature_adj;
    const array_1d<double,3>& tn_adj = rData.Temperature_adj_OldStep1;
    const BoundedMatrix<double,2,3>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,2,3> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;
    const array_1d<double,3>& source_adj = rData.SourceTerm_adj;
    const auto& next_velocity = rData.NextVelocity;
    const double next_weight = rData.NextWeight;
    const array_1d<double,3>& sourcen_adj = rData.SourceTerm_adj_OldStep1;
    const array_1d<double,3>& opt_t = rData.Optimization_Temperature;
    const auto& focus = rData.FocusWeight;
    const BoundedMatrix<double,2,3> functional_v = rData.Functional_derivative_velocity;
    const array_1d<double,3>& functional_t = rData.Functional_derivative_transport_scalar;
    const array_1d<double,3>& source = rData.SourceTerm;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*source_adj[0] + N[1]*source_adj[1] + N[2]*source_adj[2];
const double crRHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2];
const double crRHS2 = N[0]*crRHS1;
const double crRHS3 = functional_weights[8]*(N[0]*source[0] + N[1]*source[1] + N[2]*source[2]);
const double crRHS4 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2];
const double crRHS5 = crRHS2*theta;
const double crRHS6 = 2*functional_weights[4]*(N[0]*focus[0] + N[1]*focus[1] + N[2]*focus[2])*(N[0]*opt_t[0] + N[1]*opt_t[1] + N[2]*opt_t[2]);
const double crRHS7 = N[0]*functional_t[0] + N[1]*functional_t[1] + N[2]*functional_t[2];
const double crRHS8 = 2*crRHS7*functional_weights[7];
const double crRHS9 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2];
const double crRHS10 = crRHS9*time_coeff/dt;
const double crRHS11 = 1.0*crRHS10;
const double crRHS12 = N[0]*crRHS11;
const double crRHS13 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2];
const double crRHS14 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2];
const double crRHS15 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2];
const double crRHS16 = crRHS15*theta;
const double crRHS17 = DN(0,0)*functional_t[0] + DN(1,0)*functional_t[1] + DN(2,0)*functional_t[2];
const double crRHS18 = DN(0,1)*functional_t[0] + DN(1,1)*functional_t[1] + DN(2,1)*functional_t[2];
const double crRHS19 = 2*crRHS15*functional_weights[5];
const double crRHS20 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0);
const double crRHS21 = DN(0,0)*crRHS20;
const double crRHS22 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1);
const double crRHS23 = DN(0,1)*crRHS22;
const double crRHS24 = crRHS9*theta;
const double crRHS25 = crRHS24*crRHS4;
const double crRHS26 = N[0]*functional_v(0,0) + N[1]*functional_v(1,0) + N[2]*functional_v(2,0);
const double crRHS27 = N[0]*functional_v(0,1) + N[1]*functional_v(1,1) + N[2]*functional_v(2,1);
const double crRHS28 = crRHS17*crRHS26 + crRHS18*crRHS27;
const double crRHS29 = crRHS9*functional_weights[6];
const double crRHS30 = stab_c2*fabs(crRHS9)/h;
const double crRHS31 = crRHS1*stab_c3 + crRHS10*dyn_tau + crRHS15*stab_c1/pow(h, 2);
const double crRHS32 = 1.0/(crRHS30*sqrt(pow(crRHS20, 2) + pow(crRHS22, 2)) + crRHS31);
const double crRHS33 = crRHS32*(crRHS12 + crRHS21*crRHS24 + crRHS23*crRHS24 + crRHS5);
const double crRHS34 = 1.0*crRHS1;
const double crRHS35 = crRHS34*crRHS4;
const double crRHS36 = 1.0*crRHS9;
const double crRHS37 = crRHS33*crRHS36;
const double crRHS38 = crRHS13*crRHS20;
const double crRHS39 = crRHS14*crRHS22;
const double crRHS40 = theta - 1.0;
const double crRHS41 = N[0]*tn_adj[0] + N[1]*tn_adj[1] + N[2]*tn_adj[2];
const double crRHS42 = crRHS40*crRHS41;
const double crRHS43 = DN(0,0)*tn_adj[0] + DN(1,0)*tn_adj[1] + DN(2,0)*tn_adj[2];
const double crRHS44 = DN(0,1)*tn_adj[0] + DN(1,1)*tn_adj[1] + DN(2,1)*tn_adj[2];
const double crRHS45 = crRHS15*crRHS40;
const double crRHS46 = N[0]*next_velocity(0,0) + N[1]*next_velocity(1,0) + N[2]*next_velocity(2,0);
const double crRHS47 = DN(0,0)*crRHS46;
const double crRHS48 = N[0]*next_velocity(0,1) + N[1]*next_velocity(1,1) + N[2]*next_velocity(2,1);
const double crRHS49 = DN(0,1)*crRHS48;
const double crRHS50 = crRHS42*crRHS9;
const double crRHS51 = 1.0/(crRHS30*sqrt(pow(crRHS46, 2) + pow(crRHS48, 2)) + crRHS31);
const double crRHS52 = -crRHS40;
const double crRHS53 = crRHS40*crRHS9;
const double crRHS54 = crRHS51*(N[0]*crRHS1*crRHS52 - crRHS12 - crRHS47*crRHS53 - crRHS49*crRHS53);
const double crRHS55 = crRHS34*crRHS41;
const double crRHS56 = crRHS36*crRHS54;
const double crRHS57 = crRHS43*crRHS46;
const double crRHS58 = crRHS44*crRHS48;
const double crRHS59 = next_weight*time_coeff;
const double crRHS60 = N[1]*crRHS1;
const double crRHS61 = crRHS60*theta;
const double crRHS62 = N[1]*crRHS11;
const double crRHS63 = DN(1,0)*crRHS20;
const double crRHS64 = DN(1,1)*crRHS22;
const double crRHS65 = crRHS24*crRHS63 + crRHS24*crRHS64 + crRHS61 + crRHS62;
const double crRHS66 = crRHS32*crRHS35;
const double crRHS67 = crRHS32*crRHS36;
const double crRHS68 = crRHS65*crRHS67;
const double crRHS69 = DN(1,0)*crRHS46;
const double crRHS70 = DN(1,1)*crRHS48;
const double crRHS71 = N[1]*crRHS1*crRHS52 - crRHS53*crRHS69 - crRHS53*crRHS70 - crRHS62;
const double crRHS72 = crRHS51*crRHS55;
const double crRHS73 = crRHS36*crRHS51;
const double crRHS74 = crRHS71*crRHS73;
const double crRHS75 = N[2]*crRHS1;
const double crRHS76 = crRHS75*theta;
const double crRHS77 = N[2]*crRHS11;
const double crRHS78 = DN(2,0)*crRHS20;
const double crRHS79 = DN(2,1)*crRHS22;
const double crRHS80 = crRHS24*crRHS78 + crRHS24*crRHS79 + crRHS76 + crRHS77;
const double crRHS81 = crRHS67*crRHS80;
const double crRHS82 = DN(2,0)*crRHS46;
const double crRHS83 = DN(2,1)*crRHS48;
const double crRHS84 = N[2]*crRHS1*crRHS52 - crRHS53*crRHS82 - crRHS53*crRHS83 - crRHS77;
const double crRHS85 = crRHS73*crRHS84;
rRHS[0]+=-gauss_weight*(-N[0]*crRHS0 - N[0]*crRHS3 + N[0]*crRHS6 + crRHS12*crRHS4 + crRHS16*(DN(0,0)*crRHS13 + DN(0,1)*crRHS14) + crRHS19*(DN(0,0)*crRHS17 + DN(0,1)*crRHS18) + crRHS2*crRHS8 + crRHS2*functional_weights[9] + crRHS25*(crRHS21 + crRHS23) + crRHS29*(N[0]*crRHS28 + crRHS7*(DN(0,0)*crRHS26 + DN(0,1)*crRHS27)) - crRHS33*crRHS35 + crRHS37*crRHS38 + crRHS37*crRHS39 + crRHS4*crRHS5 - crRHS59*(crRHS12*crRHS41 + crRHS2*crRHS42 + crRHS45*(DN(0,0)*crRHS43 + DN(0,1)*crRHS44) + crRHS50*(crRHS47 + crRHS49) + crRHS54*crRHS55 - crRHS56*crRHS57 - crRHS56*crRHS58));
rRHS[1]+=-gauss_weight*(-N[1]*crRHS0 - N[1]*crRHS3 + N[1]*crRHS6 + crRHS16*(DN(1,0)*crRHS13 + DN(1,1)*crRHS14) + crRHS19*(DN(1,0)*crRHS17 + DN(1,1)*crRHS18) + crRHS25*(crRHS63 + crRHS64) + crRHS29*(N[1]*crRHS28 + crRHS7*(DN(1,0)*crRHS26 + DN(1,1)*crRHS27)) + crRHS38*crRHS68 + crRHS39*crRHS68 + crRHS4*crRHS61 + crRHS4*crRHS62 - crRHS59*(crRHS41*crRHS62 + crRHS42*crRHS60 + crRHS45*(DN(1,0)*crRHS43 + DN(1,1)*crRHS44) + crRHS50*(crRHS69 + crRHS70) - crRHS57*crRHS74 - crRHS58*crRHS74 + crRHS71*crRHS72) + crRHS60*crRHS8 + crRHS60*functional_weights[9] - crRHS65*crRHS66);
rRHS[2]+=-gauss_weight*(-N[2]*crRHS0 - N[2]*crRHS3 + N[2]*crRHS6 + crRHS16*(DN(2,0)*crRHS13 + DN(2,1)*crRHS14) + crRHS19*(DN(2,0)*crRHS17 + DN(2,1)*crRHS18) + crRHS25*(crRHS78 + crRHS79) + crRHS29*(N[2]*crRHS28 + crRHS7*(DN(2,0)*crRHS26 + DN(2,1)*crRHS27)) + crRHS38*crRHS81 + crRHS39*crRHS81 + crRHS4*crRHS76 + crRHS4*crRHS77 - crRHS59*(crRHS41*crRHS77 + crRHS42*crRHS75 + crRHS45*(DN(2,0)*crRHS43 + DN(2,1)*crRHS44) + crRHS50*(crRHS82 + crRHS83) - crRHS57*crRHS85 - crRHS58*crRHS85 + crRHS72*crRHS84) - crRHS66*crRHS80 + crRHS75*crRHS8 + crRHS75*functional_weights[9]);

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<2,4,true>>::ComputeGaussPointRHSContributionAdjoint(
    TransportTopologyOptimizationElementData<2,4,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,2>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    Vector functional_weights = rData.Functional_Weights; //  functional terms weights

    const array_1d<double,4>& t_adj = rData.Temperature_adj;
    const array_1d<double,4>& tn_adj = rData.Temperature_adj_OldStep1;
    const BoundedMatrix<double,2,4>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,2,4> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;
    const array_1d<double,4>& source_adj = rData.SourceTerm_adj;
    const auto& next_velocity = rData.NextVelocity;
    const double next_weight = rData.NextWeight;
    const array_1d<double,4>& sourcen_adj = rData.SourceTerm_adj_OldStep1;
    const array_1d<double,4>& opt_t = rData.Optimization_Temperature;
    const auto& focus = rData.FocusWeight;
    const BoundedMatrix<double,2,4> functional_v = rData.Functional_derivative_velocity;
    const array_1d<double,4>& functional_t = rData.Functional_derivative_transport_scalar;
    const array_1d<double,4>& source = rData.SourceTerm;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*source_adj[0] + N[1]*source_adj[1] + N[2]*source_adj[2] + N[3]*source_adj[3];
const double crRHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crRHS2 = N[0]*crRHS1;
const double crRHS3 = functional_weights[8]*(N[0]*source[0] + N[1]*source[1] + N[2]*source[2] + N[3]*source[3]);
const double crRHS4 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crRHS5 = crRHS2*theta;
const double crRHS6 = 2*functional_weights[4]*(N[0]*focus[0] + N[1]*focus[1] + N[2]*focus[2] + N[3]*focus[3])*(N[0]*opt_t[0] + N[1]*opt_t[1] + N[2]*opt_t[2] + N[3]*opt_t[3]);
const double crRHS7 = N[0]*functional_t[0] + N[1]*functional_t[1] + N[2]*functional_t[2] + N[3]*functional_t[3];
const double crRHS8 = 2*crRHS7*functional_weights[7];
const double crRHS9 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crRHS10 = crRHS9*time_coeff/dt;
const double crRHS11 = 1.0*crRHS10;
const double crRHS12 = N[0]*crRHS11;
const double crRHS13 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crRHS14 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crRHS15 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crRHS16 = crRHS15*theta;
const double crRHS17 = DN(0,0)*functional_t[0] + DN(1,0)*functional_t[1] + DN(2,0)*functional_t[2] + DN(3,0)*functional_t[3];
const double crRHS18 = DN(0,1)*functional_t[0] + DN(1,1)*functional_t[1] + DN(2,1)*functional_t[2] + DN(3,1)*functional_t[3];
const double crRHS19 = 2*crRHS15*functional_weights[5];
const double crRHS20 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0) + N[3]*vconv_adj(3,0);
const double crRHS21 = DN(0,0)*crRHS20;
const double crRHS22 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1) + N[3]*vconv_adj(3,1);
const double crRHS23 = DN(0,1)*crRHS22;
const double crRHS24 = crRHS9*theta;
const double crRHS25 = crRHS24*crRHS4;
const double crRHS26 = N[0]*functional_v(0,0) + N[1]*functional_v(1,0) + N[2]*functional_v(2,0) + N[3]*functional_v(3,0);
const double crRHS27 = N[0]*functional_v(0,1) + N[1]*functional_v(1,1) + N[2]*functional_v(2,1) + N[3]*functional_v(3,1);
const double crRHS28 = crRHS17*crRHS26 + crRHS18*crRHS27;
const double crRHS29 = crRHS9*functional_weights[6];
const double crRHS30 = stab_c2*fabs(crRHS9)/h;
const double crRHS31 = crRHS1*stab_c3 + crRHS10*dyn_tau + crRHS15*stab_c1/pow(h, 2);
const double crRHS32 = 1.0/(crRHS30*sqrt(pow(crRHS20, 2) + pow(crRHS22, 2)) + crRHS31);
const double crRHS33 = crRHS32*(crRHS12 + crRHS21*crRHS24 + crRHS23*crRHS24 + crRHS5);
const double crRHS34 = 1.0*crRHS1;
const double crRHS35 = crRHS34*crRHS4;
const double crRHS36 = 1.0*crRHS9;
const double crRHS37 = crRHS33*crRHS36;
const double crRHS38 = crRHS13*crRHS20;
const double crRHS39 = crRHS14*crRHS22;
const double crRHS40 = theta - 1.0;
const double crRHS41 = N[0]*tn_adj[0] + N[1]*tn_adj[1] + N[2]*tn_adj[2] + N[3]*tn_adj[3];
const double crRHS42 = crRHS40*crRHS41;
const double crRHS43 = DN(0,0)*tn_adj[0] + DN(1,0)*tn_adj[1] + DN(2,0)*tn_adj[2] + DN(3,0)*tn_adj[3];
const double crRHS44 = DN(0,1)*tn_adj[0] + DN(1,1)*tn_adj[1] + DN(2,1)*tn_adj[2] + DN(3,1)*tn_adj[3];
const double crRHS45 = crRHS15*crRHS40;
const double crRHS46 = N[0]*next_velocity(0,0) + N[1]*next_velocity(1,0) + N[2]*next_velocity(2,0) + N[3]*next_velocity(3,0);
const double crRHS47 = DN(0,0)*crRHS46;
const double crRHS48 = N[0]*next_velocity(0,1) + N[1]*next_velocity(1,1) + N[2]*next_velocity(2,1) + N[3]*next_velocity(3,1);
const double crRHS49 = DN(0,1)*crRHS48;
const double crRHS50 = crRHS42*crRHS9;
const double crRHS51 = 1.0/(crRHS30*sqrt(pow(crRHS46, 2) + pow(crRHS48, 2)) + crRHS31);
const double crRHS52 = -crRHS40;
const double crRHS53 = crRHS40*crRHS9;
const double crRHS54 = crRHS51*(N[0]*crRHS1*crRHS52 - crRHS12 - crRHS47*crRHS53 - crRHS49*crRHS53);
const double crRHS55 = crRHS34*crRHS41;
const double crRHS56 = crRHS36*crRHS54;
const double crRHS57 = crRHS43*crRHS46;
const double crRHS58 = crRHS44*crRHS48;
const double crRHS59 = next_weight*time_coeff;
const double crRHS60 = N[1]*crRHS1;
const double crRHS61 = crRHS60*theta;
const double crRHS62 = N[1]*crRHS11;
const double crRHS63 = DN(1,0)*crRHS20;
const double crRHS64 = DN(1,1)*crRHS22;
const double crRHS65 = crRHS24*crRHS63 + crRHS24*crRHS64 + crRHS61 + crRHS62;
const double crRHS66 = crRHS32*crRHS35;
const double crRHS67 = crRHS32*crRHS36;
const double crRHS68 = crRHS65*crRHS67;
const double crRHS69 = DN(1,0)*crRHS46;
const double crRHS70 = DN(1,1)*crRHS48;
const double crRHS71 = N[1]*crRHS1*crRHS52 - crRHS53*crRHS69 - crRHS53*crRHS70 - crRHS62;
const double crRHS72 = crRHS51*crRHS55;
const double crRHS73 = crRHS36*crRHS51;
const double crRHS74 = crRHS71*crRHS73;
const double crRHS75 = N[2]*crRHS1;
const double crRHS76 = crRHS75*theta;
const double crRHS77 = N[2]*crRHS11;
const double crRHS78 = DN(2,0)*crRHS20;
const double crRHS79 = DN(2,1)*crRHS22;
const double crRHS80 = crRHS24*crRHS78 + crRHS24*crRHS79 + crRHS76 + crRHS77;
const double crRHS81 = crRHS67*crRHS80;
const double crRHS82 = DN(2,0)*crRHS46;
const double crRHS83 = DN(2,1)*crRHS48;
const double crRHS84 = N[2]*crRHS1*crRHS52 - crRHS53*crRHS82 - crRHS53*crRHS83 - crRHS77;
const double crRHS85 = crRHS73*crRHS84;
const double crRHS86 = N[3]*crRHS1;
const double crRHS87 = crRHS86*theta;
const double crRHS88 = N[3]*crRHS11;
const double crRHS89 = DN(3,0)*crRHS20;
const double crRHS90 = DN(3,1)*crRHS22;
const double crRHS91 = crRHS24*crRHS89 + crRHS24*crRHS90 + crRHS87 + crRHS88;
const double crRHS92 = crRHS67*crRHS91;
const double crRHS93 = DN(3,0)*crRHS46;
const double crRHS94 = DN(3,1)*crRHS48;
const double crRHS95 = N[3]*crRHS1*crRHS52 - crRHS53*crRHS93 - crRHS53*crRHS94 - crRHS88;
const double crRHS96 = crRHS73*crRHS95;
rRHS[0]+=-gauss_weight*(-N[0]*crRHS0 - N[0]*crRHS3 + N[0]*crRHS6 + crRHS12*crRHS4 + crRHS16*(DN(0,0)*crRHS13 + DN(0,1)*crRHS14) + crRHS19*(DN(0,0)*crRHS17 + DN(0,1)*crRHS18) + crRHS2*crRHS8 + crRHS2*functional_weights[9] + crRHS25*(crRHS21 + crRHS23) + crRHS29*(N[0]*crRHS28 + crRHS7*(DN(0,0)*crRHS26 + DN(0,1)*crRHS27)) - crRHS33*crRHS35 + crRHS37*crRHS38 + crRHS37*crRHS39 + crRHS4*crRHS5 - crRHS59*(crRHS12*crRHS41 + crRHS2*crRHS42 + crRHS45*(DN(0,0)*crRHS43 + DN(0,1)*crRHS44) + crRHS50*(crRHS47 + crRHS49) + crRHS54*crRHS55 - crRHS56*crRHS57 - crRHS56*crRHS58));
rRHS[1]+=-gauss_weight*(-N[1]*crRHS0 - N[1]*crRHS3 + N[1]*crRHS6 + crRHS16*(DN(1,0)*crRHS13 + DN(1,1)*crRHS14) + crRHS19*(DN(1,0)*crRHS17 + DN(1,1)*crRHS18) + crRHS25*(crRHS63 + crRHS64) + crRHS29*(N[1]*crRHS28 + crRHS7*(DN(1,0)*crRHS26 + DN(1,1)*crRHS27)) + crRHS38*crRHS68 + crRHS39*crRHS68 + crRHS4*crRHS61 + crRHS4*crRHS62 - crRHS59*(crRHS41*crRHS62 + crRHS42*crRHS60 + crRHS45*(DN(1,0)*crRHS43 + DN(1,1)*crRHS44) + crRHS50*(crRHS69 + crRHS70) - crRHS57*crRHS74 - crRHS58*crRHS74 + crRHS71*crRHS72) + crRHS60*crRHS8 + crRHS60*functional_weights[9] - crRHS65*crRHS66);
rRHS[2]+=-gauss_weight*(-N[2]*crRHS0 - N[2]*crRHS3 + N[2]*crRHS6 + crRHS16*(DN(2,0)*crRHS13 + DN(2,1)*crRHS14) + crRHS19*(DN(2,0)*crRHS17 + DN(2,1)*crRHS18) + crRHS25*(crRHS78 + crRHS79) + crRHS29*(N[2]*crRHS28 + crRHS7*(DN(2,0)*crRHS26 + DN(2,1)*crRHS27)) + crRHS38*crRHS81 + crRHS39*crRHS81 + crRHS4*crRHS76 + crRHS4*crRHS77 - crRHS59*(crRHS41*crRHS77 + crRHS42*crRHS75 + crRHS45*(DN(2,0)*crRHS43 + DN(2,1)*crRHS44) + crRHS50*(crRHS82 + crRHS83) - crRHS57*crRHS85 - crRHS58*crRHS85 + crRHS72*crRHS84) - crRHS66*crRHS80 + crRHS75*crRHS8 + crRHS75*functional_weights[9]);
rRHS[3]+=-gauss_weight*(-N[3]*crRHS0 - N[3]*crRHS3 + N[3]*crRHS6 + crRHS16*(DN(3,0)*crRHS13 + DN(3,1)*crRHS14) + crRHS19*(DN(3,0)*crRHS17 + DN(3,1)*crRHS18) + crRHS25*(crRHS89 + crRHS90) + crRHS29*(N[3]*crRHS28 + crRHS7*(DN(3,0)*crRHS26 + DN(3,1)*crRHS27)) + crRHS38*crRHS92 + crRHS39*crRHS92 + crRHS4*crRHS87 + crRHS4*crRHS88 - crRHS59*(crRHS41*crRHS88 + crRHS42*crRHS86 + crRHS45*(DN(3,0)*crRHS43 + DN(3,1)*crRHS44) + crRHS50*(crRHS93 + crRHS94) - crRHS57*crRHS96 - crRHS58*crRHS96 + crRHS72*crRHS95) - crRHS66*crRHS91 + crRHS8*crRHS86 + crRHS86*functional_weights[9]);

}

template <>
void TransportTopologyOptimizationElement<TransportTopologyOptimizationElementData<3,4,true>>::ComputeGaussPointRHSContributionAdjoint(
    TransportTopologyOptimizationElementData<3,4,true>& rData,
    VectorType& rRHS)
{
    const array_1d<double,4> D = rData.Conductivity;
    const array_1d<double,4> k = rData.Decay;
    const array_1d<double,4> c = rData.ConvectionCoefficient;

    const double h = rData.ElementSize;
    
    const double dt = rData.DeltaTime;
    const double theta = rData.TimeIntegrationTheta;
    const double time_coeff = rData.TopOptTimeCoefficient;

    const double dyn_tau = rData.DynamicTau;

    // Get shape function values
    const array_1d<double,4>& N = rData.N;
    const BoundedMatrix<double,4,3>& DN = rData.DN_DX;

    // Stabilization parameters 
    constexpr double stab_c1 = 4.0;
    constexpr double stab_c2 = 2.0;
    constexpr double stab_c3 = 2.0;

    Vector functional_weights = rData.Functional_Weights; //  functional terms weights

    const array_1d<double,4>& t_adj = rData.Temperature_adj;
    const array_1d<double,4>& tn_adj = rData.Temperature_adj_OldStep1;
    const BoundedMatrix<double,3,4>& vmesh = rData.MeshVelocity;
    const BoundedMatrix<double,3,4> vconv_adj = rData.ConvectionVelocity_adj - rData.MeshVelocity;
    const array_1d<double,4>& source_adj = rData.SourceTerm_adj;
    const auto& next_velocity = rData.NextVelocity;
    const double next_weight = rData.NextWeight;
    const array_1d<double,4>& sourcen_adj = rData.SourceTerm_adj_OldStep1;
    const array_1d<double,4>& opt_t = rData.Optimization_Temperature;
    const auto& focus = rData.FocusWeight;
    const BoundedMatrix<double,3,4> functional_v = rData.Functional_derivative_velocity;
    const array_1d<double,4>& functional_t = rData.Functional_derivative_transport_scalar;
    const array_1d<double,4>& source = rData.SourceTerm;

    // Assemble RHS contribution
    const double gauss_weight = rData.Weight;

    // ADJOINT TRANSPORT ELEMENTAL RHS VECTOR
    const double crRHS0 = N[0]*source_adj[0] + N[1]*source_adj[1] + N[2]*source_adj[2] + N[3]*source_adj[3];
const double crRHS1 = N[0]*k[0] + N[1]*k[1] + N[2]*k[2] + N[3]*k[3];
const double crRHS2 = N[0]*crRHS1;
const double crRHS3 = functional_weights[8]*(N[0]*source[0] + N[1]*source[1] + N[2]*source[2] + N[3]*source[3]);
const double crRHS4 = N[0]*t_adj[0] + N[1]*t_adj[1] + N[2]*t_adj[2] + N[3]*t_adj[3];
const double crRHS5 = crRHS2*theta;
const double crRHS6 = 2*functional_weights[4]*(N[0]*focus[0] + N[1]*focus[1] + N[2]*focus[2] + N[3]*focus[3])*(N[0]*opt_t[0] + N[1]*opt_t[1] + N[2]*opt_t[2] + N[3]*opt_t[3]);
const double crRHS7 = N[0]*functional_t[0] + N[1]*functional_t[1] + N[2]*functional_t[2] + N[3]*functional_t[3];
const double crRHS8 = 2*crRHS7*functional_weights[7];
const double crRHS9 = N[0]*c[0] + N[1]*c[1] + N[2]*c[2] + N[3]*c[3];
const double crRHS10 = crRHS9*time_coeff/dt;
const double crRHS11 = 1.0*crRHS10;
const double crRHS12 = N[0]*crRHS11;
const double crRHS13 = DN(0,0)*t_adj[0] + DN(1,0)*t_adj[1] + DN(2,0)*t_adj[2] + DN(3,0)*t_adj[3];
const double crRHS14 = DN(0,1)*t_adj[0] + DN(1,1)*t_adj[1] + DN(2,1)*t_adj[2] + DN(3,1)*t_adj[3];
const double crRHS15 = DN(0,2)*t_adj[0] + DN(1,2)*t_adj[1] + DN(2,2)*t_adj[2] + DN(3,2)*t_adj[3];
const double crRHS16 = D[0]*N[0] + D[1]*N[1] + D[2]*N[2] + D[3]*N[3];
const double crRHS17 = crRHS16*theta;
const double crRHS18 = DN(0,0)*functional_t[0] + DN(1,0)*functional_t[1] + DN(2,0)*functional_t[2] + DN(3,0)*functional_t[3];
const double crRHS19 = DN(0,1)*functional_t[0] + DN(1,1)*functional_t[1] + DN(2,1)*functional_t[2] + DN(3,1)*functional_t[3];
const double crRHS20 = DN(0,2)*functional_t[0] + DN(1,2)*functional_t[1] + DN(2,2)*functional_t[2] + DN(3,2)*functional_t[3];
const double crRHS21 = 2*crRHS16*functional_weights[5];
const double crRHS22 = N[0]*vconv_adj(0,0) + N[1]*vconv_adj(1,0) + N[2]*vconv_adj(2,0) + N[3]*vconv_adj(3,0);
const double crRHS23 = DN(0,0)*crRHS22;
const double crRHS24 = N[0]*vconv_adj(0,1) + N[1]*vconv_adj(1,1) + N[2]*vconv_adj(2,1) + N[3]*vconv_adj(3,1);
const double crRHS25 = DN(0,1)*crRHS24;
const double crRHS26 = N[0]*vconv_adj(0,2) + N[1]*vconv_adj(1,2) + N[2]*vconv_adj(2,2) + N[3]*vconv_adj(3,2);
const double crRHS27 = DN(0,2)*crRHS26;
const double crRHS28 = crRHS9*theta;
const double crRHS29 = crRHS28*crRHS4;
const double crRHS30 = N[0]*functional_v(0,0) + N[1]*functional_v(1,0) + N[2]*functional_v(2,0) + N[3]*functional_v(3,0);
const double crRHS31 = N[0]*functional_v(0,1) + N[1]*functional_v(1,1) + N[2]*functional_v(2,1) + N[3]*functional_v(3,1);
const double crRHS32 = N[0]*functional_v(0,2) + N[1]*functional_v(1,2) + N[2]*functional_v(2,2) + N[3]*functional_v(3,2);
const double crRHS33 = crRHS18*crRHS30 + crRHS19*crRHS31 + crRHS20*crRHS32;
const double crRHS34 = crRHS9*functional_weights[6];
const double crRHS35 = stab_c2*fabs(crRHS9)/h;
const double crRHS36 = crRHS1*stab_c3 + crRHS10*dyn_tau + crRHS16*stab_c1/pow(h, 2);
const double crRHS37 = 1.0/(crRHS35*sqrt(pow(crRHS22, 2) + pow(crRHS24, 2) + pow(crRHS26, 2)) + crRHS36);
const double crRHS38 = crRHS37*(crRHS12 + crRHS23*crRHS28 + crRHS25*crRHS28 + crRHS27*crRHS28 + crRHS5);
const double crRHS39 = 1.0*crRHS1;
const double crRHS40 = crRHS39*crRHS4;
const double crRHS41 = 1.0*crRHS9;
const double crRHS42 = crRHS38*crRHS41;
const double crRHS43 = crRHS13*crRHS22;
const double crRHS44 = crRHS14*crRHS24;
const double crRHS45 = crRHS15*crRHS26;
const double crRHS46 = theta - 1.0;
const double crRHS47 = N[0]*tn_adj[0] + N[1]*tn_adj[1] + N[2]*tn_adj[2] + N[3]*tn_adj[3];
const double crRHS48 = crRHS46*crRHS47;
const double crRHS49 = DN(0,0)*tn_adj[0] + DN(1,0)*tn_adj[1] + DN(2,0)*tn_adj[2] + DN(3,0)*tn_adj[3];
const double crRHS50 = DN(0,1)*tn_adj[0] + DN(1,1)*tn_adj[1] + DN(2,1)*tn_adj[2] + DN(3,1)*tn_adj[3];
const double crRHS51 = DN(0,2)*tn_adj[0] + DN(1,2)*tn_adj[1] + DN(2,2)*tn_adj[2] + DN(3,2)*tn_adj[3];
const double crRHS52 = crRHS16*crRHS46;
const double crRHS53 = N[0]*next_velocity(0,0) + N[1]*next_velocity(1,0) + N[2]*next_velocity(2,0) + N[3]*next_velocity(3,0);
const double crRHS54 = DN(0,0)*crRHS53;
const double crRHS55 = N[0]*next_velocity(0,1) + N[1]*next_velocity(1,1) + N[2]*next_velocity(2,1) + N[3]*next_velocity(3,1);
const double crRHS56 = DN(0,1)*crRHS55;
const double crRHS57 = N[0]*next_velocity(0,2) + N[1]*next_velocity(1,2) + N[2]*next_velocity(2,2) + N[3]*next_velocity(3,2);
const double crRHS58 = DN(0,2)*crRHS57;
const double crRHS59 = crRHS48*crRHS9;
const double crRHS60 = 1.0/(crRHS35*sqrt(pow(crRHS53, 2) + pow(crRHS55, 2) + pow(crRHS57, 2)) + crRHS36);
const double crRHS61 = -crRHS46;
const double crRHS62 = crRHS46*crRHS9;
const double crRHS63 = crRHS60*(N[0]*crRHS1*crRHS61 - crRHS12 - crRHS54*crRHS62 - crRHS56*crRHS62 - crRHS58*crRHS62);
const double crRHS64 = crRHS39*crRHS47;
const double crRHS65 = crRHS41*crRHS63;
const double crRHS66 = crRHS49*crRHS53;
const double crRHS67 = crRHS50*crRHS55;
const double crRHS68 = crRHS51*crRHS57;
const double crRHS69 = next_weight*time_coeff;
const double crRHS70 = N[1]*crRHS1;
const double crRHS71 = crRHS70*theta;
const double crRHS72 = N[1]*crRHS11;
const double crRHS73 = DN(1,0)*crRHS22;
const double crRHS74 = DN(1,1)*crRHS24;
const double crRHS75 = DN(1,2)*crRHS26;
const double crRHS76 = crRHS28*crRHS73 + crRHS28*crRHS74 + crRHS28*crRHS75 + crRHS71 + crRHS72;
const double crRHS77 = crRHS37*crRHS40;
const double crRHS78 = crRHS37*crRHS41;
const double crRHS79 = crRHS76*crRHS78;
const double crRHS80 = DN(1,0)*crRHS53;
const double crRHS81 = DN(1,1)*crRHS55;
const double crRHS82 = DN(1,2)*crRHS57;
const double crRHS83 = N[1]*crRHS1*crRHS61 - crRHS62*crRHS80 - crRHS62*crRHS81 - crRHS62*crRHS82 - crRHS72;
const double crRHS84 = crRHS60*crRHS64;
const double crRHS85 = crRHS41*crRHS60;
const double crRHS86 = crRHS83*crRHS85;
const double crRHS87 = N[2]*crRHS1;
const double crRHS88 = crRHS87*theta;
const double crRHS89 = N[2]*crRHS11;
const double crRHS90 = DN(2,0)*crRHS22;
const double crRHS91 = DN(2,1)*crRHS24;
const double crRHS92 = DN(2,2)*crRHS26;
const double crRHS93 = crRHS28*crRHS90 + crRHS28*crRHS91 + crRHS28*crRHS92 + crRHS88 + crRHS89;
const double crRHS94 = crRHS78*crRHS93;
const double crRHS95 = DN(2,0)*crRHS53;
const double crRHS96 = DN(2,1)*crRHS55;
const double crRHS97 = DN(2,2)*crRHS57;
const double crRHS98 = N[2]*crRHS1*crRHS61 - crRHS62*crRHS95 - crRHS62*crRHS96 - crRHS62*crRHS97 - crRHS89;
const double crRHS99 = crRHS85*crRHS98;
const double crRHS100 = N[3]*crRHS1;
const double crRHS101 = crRHS100*theta;
const double crRHS102 = N[3]*crRHS11;
const double crRHS103 = DN(3,0)*crRHS22;
const double crRHS104 = DN(3,1)*crRHS24;
const double crRHS105 = DN(3,2)*crRHS26;
const double crRHS106 = crRHS101 + crRHS102 + crRHS103*crRHS28 + crRHS104*crRHS28 + crRHS105*crRHS28;
const double crRHS107 = crRHS106*crRHS78;
const double crRHS108 = DN(3,0)*crRHS53;
const double crRHS109 = DN(3,1)*crRHS55;
const double crRHS110 = DN(3,2)*crRHS57;
const double crRHS111 = N[3]*crRHS1*crRHS61 - crRHS102 - crRHS108*crRHS62 - crRHS109*crRHS62 - crRHS110*crRHS62;
const double crRHS112 = crRHS111*crRHS85;
rRHS[0]+=-gauss_weight*(-N[0]*crRHS0 - N[0]*crRHS3 + N[0]*crRHS6 + crRHS12*crRHS4 + crRHS17*(DN(0,0)*crRHS13 + DN(0,1)*crRHS14 + DN(0,2)*crRHS15) + crRHS2*crRHS8 + crRHS2*functional_weights[9] + crRHS21*(DN(0,0)*crRHS18 + DN(0,1)*crRHS19 + DN(0,2)*crRHS20) + crRHS29*(crRHS23 + crRHS25 + crRHS27) + crRHS34*(N[0]*crRHS33 + crRHS7*(DN(0,0)*crRHS30 + DN(0,1)*crRHS31 + DN(0,2)*crRHS32)) - crRHS38*crRHS40 + crRHS4*crRHS5 + crRHS42*crRHS43 + crRHS42*crRHS44 + crRHS42*crRHS45 - crRHS69*(crRHS12*crRHS47 + crRHS2*crRHS48 + crRHS52*(DN(0,0)*crRHS49 + DN(0,1)*crRHS50 + DN(0,2)*crRHS51) + crRHS59*(crRHS54 + crRHS56 + crRHS58) + crRHS63*crRHS64 - crRHS65*crRHS66 - crRHS65*crRHS67 - crRHS65*crRHS68));
rRHS[1]+=-gauss_weight*(-N[1]*crRHS0 - N[1]*crRHS3 + N[1]*crRHS6 + crRHS17*(DN(1,0)*crRHS13 + DN(1,1)*crRHS14 + DN(1,2)*crRHS15) + crRHS21*(DN(1,0)*crRHS18 + DN(1,1)*crRHS19 + DN(1,2)*crRHS20) + crRHS29*(crRHS73 + crRHS74 + crRHS75) + crRHS34*(N[1]*crRHS33 + crRHS7*(DN(1,0)*crRHS30 + DN(1,1)*crRHS31 + DN(1,2)*crRHS32)) + crRHS4*crRHS71 + crRHS4*crRHS72 + crRHS43*crRHS79 + crRHS44*crRHS79 + crRHS45*crRHS79 - crRHS69*(crRHS47*crRHS72 + crRHS48*crRHS70 + crRHS52*(DN(1,0)*crRHS49 + DN(1,1)*crRHS50 + DN(1,2)*crRHS51) + crRHS59*(crRHS80 + crRHS81 + crRHS82) - crRHS66*crRHS86 - crRHS67*crRHS86 - crRHS68*crRHS86 + crRHS83*crRHS84) + crRHS70*crRHS8 + crRHS70*functional_weights[9] - crRHS76*crRHS77);
rRHS[2]+=-gauss_weight*(-N[2]*crRHS0 - N[2]*crRHS3 + N[2]*crRHS6 + crRHS17*(DN(2,0)*crRHS13 + DN(2,1)*crRHS14 + DN(2,2)*crRHS15) + crRHS21*(DN(2,0)*crRHS18 + DN(2,1)*crRHS19 + DN(2,2)*crRHS20) + crRHS29*(crRHS90 + crRHS91 + crRHS92) + crRHS34*(N[2]*crRHS33 + crRHS7*(DN(2,0)*crRHS30 + DN(2,1)*crRHS31 + DN(2,2)*crRHS32)) + crRHS4*crRHS88 + crRHS4*crRHS89 + crRHS43*crRHS94 + crRHS44*crRHS94 + crRHS45*crRHS94 - crRHS69*(crRHS47*crRHS89 + crRHS48*crRHS87 + crRHS52*(DN(2,0)*crRHS49 + DN(2,1)*crRHS50 + DN(2,2)*crRHS51) + crRHS59*(crRHS95 + crRHS96 + crRHS97) - crRHS66*crRHS99 - crRHS67*crRHS99 - crRHS68*crRHS99 + crRHS84*crRHS98) - crRHS77*crRHS93 + crRHS8*crRHS87 + crRHS87*functional_weights[9]);
rRHS[3]+=-gauss_weight*(-N[3]*crRHS0 - N[3]*crRHS3 + N[3]*crRHS6 + crRHS100*crRHS8 + crRHS100*functional_weights[9] + crRHS101*crRHS4 + crRHS102*crRHS4 - crRHS106*crRHS77 + crRHS107*crRHS43 + crRHS107*crRHS44 + crRHS107*crRHS45 + crRHS17*(DN(3,0)*crRHS13 + DN(3,1)*crRHS14 + DN(3,2)*crRHS15) + crRHS21*(DN(3,0)*crRHS18 + DN(3,1)*crRHS19 + DN(3,2)*crRHS20) + crRHS29*(crRHS103 + crRHS104 + crRHS105) + crRHS34*(N[3]*crRHS33 + crRHS7*(DN(3,0)*crRHS30 + DN(3,1)*crRHS31 + DN(3,2)*crRHS32)) - crRHS69*(crRHS100*crRHS48 + crRHS102*crRHS47 + crRHS111*crRHS84 - crRHS112*crRHS66 - crRHS112*crRHS67 - crRHS112*crRHS68 + crRHS52*(DN(3,0)*crRHS49 + DN(3,1)*crRHS50 + DN(3,2)*crRHS51) + crRHS59*(crRHS108 + crRHS109 + crRHS110)));
 
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddVelocitySystem(
    TElementData& rData,
    MatrixType& rLocalLHS,
    VectorType& rLocalRHS) 
    {
    KRATOS_TRY;

    KRATOS_ERROR << "Calling base TransportTopologyOptimizationElement::AddVelocitySystem "
                    "implementation. This method is not supported by your "
                    "element."
                 << std::endl;

    KRATOS_CATCH("");
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::AddMassLHS(
    TElementData& rData, MatrixType& rMassMatrix) {
    KRATOS_TRY;

    KRATOS_ERROR << "Calling base TransportTopologyOptimizationElement::AddMassLHS "
                    "implementation. This method is not supported by your "
                    "element."
                 << std::endl;

    KRATOS_CATCH("");
}

template <class TElementData>
void TransportTopologyOptimizationElement<TElementData>::GetCurrentValuesVector(
    const TElementData& rData,
    array_1d<double,LocalSize>& rValues) const {

    int local_index = 0;

    const auto& r_temperatures = rData.Temperature;

    for (unsigned int i = 0; i < NumNodes; ++i) {
        rValues[local_index++] = r_temperatures[i];  // Temperature Dof
    }
}


///////////////////////////////////////////////////////////////////////////////////////////////////
// Private functions
///////////////////////////////////////////////////////////////////////////////////////////////////

// serializer

template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element );
    rSerializer.save("mpConstitutiveLaw",this->mpConstitutiveLaw);
}


template< class TElementData >
void TransportTopologyOptimizationElement<TElementData>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    rSerializer.load("mpConstitutiveLaw",this->mpConstitutiveLaw);
}

///////////////////////////////////////////////////////////////////////////////////////////////////
// Template class instantiation

template class TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,3,true> >;
template class TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<2,4,true> >;
template class TransportTopologyOptimizationElement< TransportTopologyOptimizationElementData<3,4,true> >;

///////////////////////////////////////////////////////////////////////////////////////////////////
}