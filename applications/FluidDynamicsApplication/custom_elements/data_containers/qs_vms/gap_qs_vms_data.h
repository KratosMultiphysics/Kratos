// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include "custom_elements/data_containers/time_integrated_qs_vms/time_integrated_qs_vms_data.h"
#include "custom_utilities/gap_q1_basis_regularization.h"
#include "includes/global_pointer_variables.h"

namespace Kratos {

/// QSVMS interpolation data for the 2D Q1 Gap-SBM extension.
class GapQSVMSData : public TimeIntegratedQSVMSData<2, 4>
{
public:
    using BaseType = TimeIntegratedQSVMSData<2, 4>;
    using MatrixRowType = typename BaseType::MatrixRowType;
    using ShapeDerivativesType = typename BaseType::ShapeDerivativesType;

    bool HasGapBasisRegularization = false;
    bool RegularizeGapVelocity = false;
    bool RegularizeGapPressure = false;
    double GapBasisOnset = 0.0;
    double GapBasisDecay = 1.0;
    GapQ1BasisRegularization::PointType GapParentLower{};
    GapQ1BasisRegularization::PointType GapParentUpper{};


    void Initialize(const Element& rElement, const ProcessInfo& rProcessInfo) override
    {
        BaseType::Initialize(rElement, rProcessInfo);
        if (rElement.Has(GAP_BASIS_REGULARIZATION_SETTINGS)) {
            KRATOS_ERROR_IF_NOT(rElement.Has(NEIGHBOUR_ELEMENTS))
                << "Gap basis regularization requires a 2D Q1 gap element with a parent." << std::endl;
            const auto& r_settings = rElement.GetValue(GAP_BASIS_REGULARIZATION_SETTINGS);
            KRATOS_ERROR_IF(r_settings.size() != 4 || !std::isfinite(r_settings[0]) || r_settings[0] < 0.0 ||
                            !std::isfinite(r_settings[1]) || r_settings[1] <= 0.0 ||
                            (r_settings[2] != 0.0 && r_settings[2] != 1.0) ||
                            (r_settings[3] != 0.0 && r_settings[3] != 1.0))
                << "Invalid gap basis regularization settings." << std::endl;
            const auto& r_parents = rElement.GetValue(NEIGHBOUR_ELEMENTS);
            KRATOS_ERROR_IF(r_parents.size() != 1) << "Gap basis requires exactly one parent." << std::endl;
            const auto& r_parent = r_parents[0].GetGeometry();
            KRATOS_ERROR_IF(r_parent.size() != 4) << "Gap basis requires a Q1 parent." << std::endl;
            GapParentLower = {{r_parent[0].X(), r_parent[0].Y()}};
            GapParentUpper = {{r_parent[2].X(), r_parent[2].Y()}};
            GapBasisOnset = r_settings[0];
            GapBasisDecay = r_settings[1];
            RegularizeGapVelocity = r_settings[2] == 1.0;
            RegularizeGapPressure = r_settings[3] == 1.0;
            HasGapBasisRegularization = true;
        }
    }

    void UpdateGeometryValues(unsigned int IntegrationPointIndex, double NewWeight,
                              const MatrixRowType& rN, const ShapeDerivativesType& rDN_DX) override
    {
        BaseType::UpdateGeometryValues(IntegrationPointIndex, NewWeight, rN, rDN_DX);
        if (HasGapBasisRegularization && (RegularizeGapVelocity || RegularizeGapPressure)) {
            // The unmapped Q1 interpolation of Cartesian nodal coordinates is
            // the physical quadrature point; retain the original weight.
            const double s = this->N[1] + this->N[2];
            const double t = this->N[2] + this->N[3];
            const GapQ1BasisRegularization::PointType point{{
                GapParentLower[0] + s * (GapParentUpper[0] - GapParentLower[0]),
                GapParentLower[1] + t * (GapParentUpper[1] - GapParentLower[1])}};
            const auto mapped = GapQ1BasisRegularization::Evaluate(
                GapParentLower, GapParentUpper, point, true, GapBasisOnset, GapBasisDecay);
            for (std::size_t i = 0; i < 4; ++i) {
                if (RegularizeGapVelocity) this->N[i] = mapped.values[i];
                if (RegularizeGapPressure) PressureN[i] = mapped.values[i];
                for (std::size_t d = 0; d < 2; ++d) {
                    if (RegularizeGapVelocity) this->DN_DX(i, d) = mapped.gradients[i][d];
                    if (RegularizeGapPressure) PressureDN_DX(i, d) = mapped.gradients[i][d];
                }
            }
        }
    }
};

} // namespace Kratos
