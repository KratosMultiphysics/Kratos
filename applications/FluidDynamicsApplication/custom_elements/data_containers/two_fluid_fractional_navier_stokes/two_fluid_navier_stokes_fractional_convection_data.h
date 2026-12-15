//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Uxue Chasco
//


#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include "fluid_dynamics_application_variables.h"
#include "custom_elements/data_containers/fluid_element_data.h"
#include "utilities/element_size_calculator.h"
#include "custom_utilities/fluid_element_utilities.h"
#include "custom_utilities/gap_q1_basis_regularization.h"
namespace Kratos {

///@addtogroup FluidDynamicsApplication
///@{

///@name Kratos classes
///@{

template< size_t TDim, size_t TNumNodes >
class TwoFluidNavierStokesFractionalConvectionData : public FluidElementData<TDim,TNumNodes, true>
{
public:

///@name Type Definitions
///@{

using NodalScalarData = typename FluidElementData<TDim,TNumNodes, true>::NodalScalarData;
using NodalVectorData = typename FluidElementData<TDim,TNumNodes, true>::NodalVectorData;
using ShapeFunctionsType = typename FluidElementData<TDim, TNumNodes, true>::ShapeFunctionsType;
using ShapeDerivativesType = typename FluidElementData<TDim, TNumNodes, true>::ShapeDerivativesType;
using MatrixRowType = typename FluidElementData<TDim, TNumNodes, true>::MatrixRowType;

static constexpr std::size_t BlockSize = TDim + 1;
///@}
///@name Public Members
///@{


NodalVectorData FractionalVelocity;
NodalVectorData VelocityOldStep1;
NodalVectorData VelocityOldStep2;
NodalVectorData MeshVelocity;

double DeltaTime;		   // Time increment
double PreviousDeltaTime;
double DynamicTau;         // Dynamic tau considered in ASGS stabilization coefficients
double bdf0;
double bdf1;
double bdf2;
double ElementSize;
bool RegularizeGapVelocity = false;
double GapBasisOnset = 0.0;
double GapBasisDecay = 1.0;
GapQ1BasisRegularization::PointType GapParentLower{};
GapQ1BasisRegularization::PointType GapParentUpper{};

///@}
///@name Public Operations
///@{

void Initialize(const Element& rElement, const ProcessInfo& rProcessInfo) override
{


    const auto& r_geometry = rElement.GetGeometry();
    if (rElement.Has(GAP_BASIS_REGULARIZATION_SETTINGS)) {
        KRATOS_ERROR_IF_NOT(TDim == 2 && TNumNodes == 4)
            << "Convection gap regularization requires a 2D Q1 element." << std::endl;
        const auto& r_settings = rElement.GetValue(GAP_BASIS_REGULARIZATION_SETTINGS);
        KRATOS_ERROR_IF(r_settings.size() != 4 || !std::isfinite(r_settings[0]) || r_settings[0] < 0.0 ||
                        !std::isfinite(r_settings[1]) || r_settings[1] <= 0.0 ||
                        (r_settings[2] != 0.0 && r_settings[2] != 1.0))
            << "Invalid convection gap regularization settings." << std::endl;
        GapParentLower = {{r_geometry[0].X(), r_geometry[0].Y()}};
        GapParentUpper = {{r_geometry[2].X(), r_geometry[2].Y()}};
        GapBasisOnset = r_settings[0];
        GapBasisDecay = r_settings[1];
        RegularizeGapVelocity = r_settings[2] == 1.0;
    }
    this->FillFromHistoricalNodalData(VelocityOldStep1,VELOCITY,r_geometry,1);
    this->FillFromHistoricalNodalData(VelocityOldStep2,VELOCITY,r_geometry,2);
    this->FillFromHistoricalNodalData(FractionalVelocity, FRACTIONAL_VELOCITY, r_geometry, 0);
    this->FillFromHistoricalNodalData(MeshVelocity,MESH_VELOCITY, r_geometry, 0);
    this->FillFromProcessInfo(DeltaTime,DELTA_TIME,rProcessInfo);
    PreviousDeltaTime = rProcessInfo.Has(PREVIOUS_DELTA_TIME) ? rProcessInfo[PREVIOUS_DELTA_TIME] : DeltaTime;
    this->FillFromProcessInfo(DynamicTau,DYNAMIC_TAU,rProcessInfo);
    if constexpr (TDim == 2 && TNumNodes == 4) {
        ElementSize = std::numeric_limits<double>::max();
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& a = r_geometry[i];
            const auto& b = r_geometry[(i + 1) % 4];
            ElementSize = std::min(ElementSize, std::hypot(a.X() - b.X(), a.Y() - b.Y()));
        }
        KRATOS_ERROR_IF(ElementSize <= 0.0) << "Fractional convection parent has a zero-length edge." << std::endl;
    }
    const Vector& BDFVector = rProcessInfo[BDF_COEFFICIENTS];
    bdf0 = BDFVector[0];
    bdf1 = BDFVector[1];
    bdf2 = BDFVector[2];
}

void UpdateGeometryValues(
    unsigned int IntegrationPointIndex,
    double NewWeight,
    const MatrixRowType& rN,
    const BoundedMatrix<double, TNumNodes, TDim>& rDN_DX) override
{
    FluidElementData<TDim,TNumNodes, true>::UpdateGeometryValues(IntegrationPointIndex, NewWeight,rN,rDN_DX);
    if constexpr (TDim == 2 && TNumNodes == 4) {
        if (RegularizeGapVelocity) {
            const double s = this->N[1] + this->N[2];
            const double t = this->N[2] + this->N[3];
            const GapQ1BasisRegularization::PointType point{{
                GapParentLower[0] + s * (GapParentUpper[0] - GapParentLower[0]),
                GapParentLower[1] + t * (GapParentUpper[1] - GapParentLower[1])}};
            const auto mapped = GapQ1BasisRegularization::Evaluate(
                GapParentLower, GapParentUpper, point, true, GapBasisOnset, GapBasisDecay);
            for (std::size_t i = 0; i < 4; ++i) {
                this->N[i] = mapped.values[i];
                for (std::size_t d = 0; d < 2; ++d) this->DN_DX(i, d) = mapped.gradients[i][d];
            }
        }
    }
    if constexpr (!(TDim == 2 && TNumNodes == 4)) {
        ElementSize = ElementSizeCalculator<TDim,TNumNodes>::GradientsElementSize(rDN_DX);
    }
}

static int Check(const Element& rElement, const ProcessInfo& rProcessInfo)
{
    const auto& r_geometry = rElement.GetGeometry();
    for (unsigned int i = 0; i < TNumNodes; i++)
    {

        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(FRACTIONAL_VELOCITY, r_geometry[i]);

    }

    return 0;
}

///@}

};

///@}

///@}

}
