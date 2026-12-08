// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Mohamed Nabi
//                   John van Esch 
//                   Gennady Markelov
//

#include "custom_elements/Pw_element.hpp"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "custom_utilities/dof_utilities.hpp"
#include "custom_utilities/element_utilities.hpp"
#include "custom_utilities/hydraulic_discharge.h"
#include "custom_utilities/transport_equation_utilities.hpp"
#include "custom_utilities/variables_utilities.hpp"
#include "geo_mechanics_application_variables.h"
#include "includes/cfd_variables.h"

namespace Kratos
{

template <unsigned int TDim, unsigned int TNumNodes>
PwElement<TDim, TNumNodes>::PwElement(IndexType NewId) : Element(NewId)
{
}

template <unsigned int TDim, unsigned int TNumNodes>
PwElement<TDim, TNumNodes>::PwElement(IndexType                                   NewId,
                                      const GeometryType::Pointer&                pGeometry,
                                      const std::vector<CalculationContribution>& rContributions,
                                      std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier)
    : Element(NewId, pGeometry),
      mContributions(rContributions),
      mIntegrationCoefficientsCalculator{std::move(pCoefficientModifier)}
{
}

template <unsigned int TDim, unsigned int TNumNodes>
PwElement<TDim, TNumNodes>::PwElement(IndexType                                   NewId,
                                      const GeometryType::Pointer&                pGeometry,
                                      const PropertiesType::Pointer&              pProperties,
                                      const std::vector<CalculationContribution>& rContributions,
                                      std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier)
    : Element(NewId, pGeometry, pProperties),
      mContributions(rContributions),
      mIntegrationCoefficientsCalculator{std::move(pCoefficientModifier)}
{
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::Pointer PwElement<TDim, TNumNodes>::Create(IndexType               NewId,
                                                    const NodesArrayType&   rThisNodes,
                                                    PropertiesType::Pointer pProperties) const
{
    return make_intrusive<PwElement>(NewId, GetGeometry().Create(rThisNodes), pProperties,
                                     mContributions, this->CloneIntegrationCoefficientModifier());
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::Pointer PwElement<TDim, TNumNodes>::Create(IndexType               NewId,
                                                    GeometryType::Pointer   pGeom,
                                                    PropertiesType::Pointer pProperties) const
{
    return make_intrusive<PwElement>(NewId, pGeom, pProperties, mContributions,
                                     this->CloneIntegrationCoefficientModifier());
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo&) const
{
    rElementalDofList = GetDofs();
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo&) const
{
    rResult = Geo::DofUtilities::ExtractEquationIdsFrom(GetDofs());
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::Initialize(const ProcessInfo&)
{
    mRetentionLawVector.resize(GetGeometry().IntegrationPointsNumber(GetIntegrationMethod()));

    for (auto& r_retention_law : mRetentionLawVector) {
        r_retention_law = RetentionLawFactory::Clone(GetProperties());
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    if (this->GetGeometry().LocalSpaceDimension() != 1) {
        for (auto& r_node : this->GetGeometry()) {
            r_node.FastGetSolutionStepValue(HYDRAULIC_DISCHARGE) = 0.0;
        }
    }
    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (this->GetGeometry().LocalSpaceDimension() != 1) {
        GeometryType& r_geometry = this->GetGeometry();
        const auto    number_of_integration_points =
            r_geometry.IntegrationPointsNumber(this->GetIntegrationMethod());
        Vector                                    det_J_container(number_of_integration_points);
        GeometryType::ShapeFunctionsGradientsType dN_dx_container;
        r_geometry.ShapeFunctionsIntegrationPointsGradients(dN_dx_container, det_J_container,
                                                            GetIntegrationMethod());
        const auto integration_coefficients = this->CalculateIntegrationCoefficients(det_J_container);
        std::vector<array_1d<double, 3>> fluid_flux;
        this->CalculateOnIntegrationPoints(FLUID_FLUX_VECTOR, fluid_flux, rCurrentProcessInfo);
        HydraulicDischarge::CalculateHydraulicDischarge(fluid_flux, integration_coefficients, dN_dx_container,
                                                        this->GetIntegrationMethod(), r_geometry);
    }

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateOnIntegrationPoints(const Variable<double>& rVariable,
                                                              std::vector<double>&    rOutput,
                                                              const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const GeometryType& r_geometry = this->GetGeometry();
    const auto          number_of_integration_points =
        r_geometry.IntegrationPointsNumber(this->GetIntegrationMethod());

    auto& r_properties = this->GetProperties();
    rOutput.resize(number_of_integration_points);

    if (rVariable == DEGREE_OF_SATURATION || rVariable == EFFECTIVE_SATURATION || rVariable == BISHOP_COEFFICIENT ||
        rVariable == DERIVATIVE_OF_SATURATION || rVariable == RELATIVE_PERMEABILITY) {
        const Matrix& N_container = r_geometry.ShapeFunctionsValues(this->GetIntegrationMethod());
        RetentionLaw::Parameters RetentionParameters(r_properties);
        Vector                   Np(TNumNodes);
        const auto pressure_vector = VariablesUtilities::GetNodalValues<TNumNodes>(r_geometry, WATER_PRESSURE);

        for (unsigned int integration_point = 0; integration_point < number_of_integration_points;
             ++integration_point) {
            noalias(Np) = row(N_container, integration_point);

            RetentionParameters.SetFluidPressure(
                GeoTransportEquationUtilities::CalculateFluidPressure(Np, pressure_vector));
            rOutput[integration_point] = mRetentionLawVector[integration_point]->CalculateValue(
                RetentionParameters, rVariable, rOutput[integration_point]);
        }
    } else if (rVariable == HYDRAULIC_HEAD) {
        const Matrix& N_container = r_geometry.ShapeFunctionsValues(GetIntegrationMethod());

        const auto nodal_hydraulic_head =
            GeoElementUtilities::CalculateNodalHydraulicHeadFromWaterPressures(r_geometry, r_properties);

        for (unsigned int integration_point = 0; integration_point < number_of_integration_points;
             ++integration_point) {
            const auto& shape_function_values = row(N_container, integration_point);
            rOutput[integration_point] =
                std::inner_product(shape_function_values.begin(), shape_function_values.end(),
                                   nodal_hydraulic_head.begin(), 0.0);
        }
    } else if (r_properties.Has(rVariable)) {
        std::fill_n(rOutput.begin(), number_of_integration_points, r_properties.GetValue(rVariable));
    } else {
        std::ranges::fill(rOutput, 0.0);
    }

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable,
                                                              std::vector<array_1d<double, 3>>& rOutput,
                                                              const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const GeometryType& r_geom = this->GetGeometry();
    const IndexType     number_of_integration_points =
        r_geom.IntegrationPointsNumber(this->GetIntegrationMethod());
    if (rOutput.size() != number_of_integration_points)
        rOutput.resize(number_of_integration_points);

    if (rVariable == FLUID_FLUX_VECTOR) {
        std::vector<double> permeability_update_factors(number_of_integration_points, 1.0);
        const auto fluid_fluxes = GeoTransportEquationUtilities::CalculateFluidFluxes<TDim, TNumNodes>(
            this->GetGeometry(), this->GetIntegrationMethod(), this->GetProperties(),
            mRetentionLawVector, permeability_update_factors);

        for (unsigned int integration_point = 0; integration_point < number_of_integration_points;
             ++integration_point) {
            GeoElementUtilities::FillArray1dOutput(rOutput[integration_point], fluid_fluxes[integration_point]);
        }
    } else {
        for (unsigned int integration_point = 0; integration_point < number_of_integration_points;
             ++integration_point) {
            noalias(rOutput[integration_point]) = ZeroVector(3);
        }
    }

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    bool has_permeability = false;
    bool has_compressibility = false;
    bool has_fluid_body_flow = false;
    int perm_count = 0, comp_count = 0, flow_count = 0;

    for (const auto& rContribution : mContributions) {
        switch (rContribution) {
            using enum CalculationContribution;
        case Permeability:
            has_permeability = true;
            ++perm_count;
            break;
        case Compressibility:
            has_compressibility = true;
            ++comp_count;
            break;
        case FluidBodyFlow:
            has_fluid_body_flow = true;
            ++flow_count;
            break;
        default:
            KRATOS_ERROR << "Unknown contribution" << std::endl;
        }
    }

    if (perm_count > 1 || comp_count > 1 || flow_count > 1) {
        CachingDataForCalculator();

        if (rRightHandSideVector.size() != TNumNodes) {
            rRightHandSideVector.resize(TNumNodes, false);
        }
        noalias(rRightHandSideVector) = ZeroVector{TNumNodes};

        if (rLeftHandSideMatrix.size1() != TNumNodes || rLeftHandSideMatrix.size2() != TNumNodes) {
            rLeftHandSideMatrix.resize(TNumNodes, TNumNodes, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix{TNumNodes, TNumNodes};

        for (const auto& rContribution : mContributions) {
            switch (rContribution) {
                using enum CalculationContribution;
            case Permeability: {
                PermeabilityCalculator<TNumNodes> calculator(CreatePermeabilityInputProvider());
                const auto [LHSContribution, RHSContribution] = calculator.LocalSystemContribution();
                if (LHSContribution) noalias(rLeftHandSideMatrix) += *LHSContribution;
                noalias(rRightHandSideVector) += RHSContribution;
                break;
            }
            case Compressibility: {
                if (GetProperties()[RETENTION_LAW] == "PressureFilterLaw") {
                    FilterCompressibilityCalculator<TNumNodes> calculator(
                        CreateFilterCompressibilityInputProvider(rCurrentProcessInfo));
                    const auto [LHSContribution, RHSContribution] = calculator.LocalSystemContribution();
                    if (LHSContribution) noalias(rLeftHandSideMatrix) += *LHSContribution;
                    noalias(rRightHandSideVector) += RHSContribution;
                } else {
                    CompressibilityCalculator<TNumNodes> calculator(
                        CreateCompressibilityInputProvider(rCurrentProcessInfo));
                    const auto [LHSContribution, RHSContribution] = calculator.LocalSystemContribution();
                    if (LHSContribution) noalias(rLeftHandSideMatrix) += *LHSContribution;
                    noalias(rRightHandSideVector) += RHSContribution;
                }
                break;
            }
            case FluidBodyFlow: {
                FluidBodyFlowCalculator<TNumNodes> calculator(CreateFluidBodyFlowInputProvider());
                const auto [LHSContribution, RHSContribution] = calculator.LocalSystemContribution();
                if (LHSContribution) noalias(rLeftHandSideMatrix) += *LHSContribution;
                noalias(rRightHandSideVector) += RHSContribution;
                break;
            }
            default:
                KRATOS_ERROR << "Unknown contribution" << std::endl;
            }
        }
        return;
    }

    if (rRightHandSideVector.size() != TNumNodes) {
        rRightHandSideVector.resize(TNumNodes, false);
    }
    if (rLeftHandSideMatrix.size1() != TNumNodes || rLeftHandSideMatrix.size2() != TNumNodes) {
        rLeftHandSideMatrix.resize(TNumNodes, TNumNodes, false);
    }

    if (mContributions.empty()) {
        noalias(rRightHandSideVector) = ZeroVector{TNumNodes};
        noalias(rLeftHandSideMatrix) = ZeroMatrix{TNumNodes, TNumNodes};
        return;
    }

    const auto& r_geom = GetGeometry();
    const auto integration_method = GetIntegrationMethod();
    const auto local_dim = r_geom.LocalSpaceDimension();
    const auto& r_prop = GetProperties();

    if constexpr (TDim == 3 && TNumNodes == 4) {
        if (local_dim == 3) {
            const auto& n0 = r_geom[0];
            const auto& n1 = r_geom[1];
            const auto& n2 = r_geom[2];
            const auto& n3 = r_geom[3];

            const double J00 = n1.X() - n0.X(), J01 = n2.X() - n0.X(), J02 = n3.X() - n0.X();
            const double J10 = n1.Y() - n0.Y(), J11 = n2.Y() - n0.Y(), J12 = n3.Y() - n0.Y();
            const double J20 = n1.Z() - n0.Z(), J21 = n2.Z() - n0.Z(), J22 = n3.Z() - n0.Z();

            const double c00 = J11 * J22 - J12 * J21;
            const double c01 = J12 * J20 - J10 * J22;
            const double c02 = J10 * J21 - J11 * J20;

            const double detJ = J00 * c00 + J01 * c01 + J02 * c02;
            const double inv_detJ = 1.0 / detJ;

            // dN_dx (4x3): rows 1,2,3 are inv(J), row 0 is -sum(rows 1..3)
            const double dN1x = c00 * inv_detJ;
            const double dN2x = c01 * inv_detJ;
            const double dN3x = c02 * inv_detJ;
            const double dN0x = -(dN1x + dN2x + dN3x);

            const double dN1y = (J02 * J21 - J01 * J22) * inv_detJ;
            const double dN2y = (J00 * J22 - J02 * J20) * inv_detJ;
            const double dN3y = (J01 * J20 - J00 * J21) * inv_detJ;
            const double dN0y = -(dN1y + dN2y + dN3y);

            const double dN1z = (J01 * J12 - J02 * J11) * inv_detJ;
            const double dN2z = (J02 * J10 - J00 * J12) * inv_detJ;
            const double dN3z = (J00 * J11 - J01 * J10) * inv_detJ;
            const double dN0z = -(dN1z + dN2z + dN3z);

            const double dN_dx[4][3] = {
                {dN0x, dN0y, dN0z},
                {dN1x, dN1y, dN1z},
                {dN2x, dN2y, dN2z},
                {dN3x, dN3y, dN3z}
            };

            const Matrix& N_container = r_geom.ShapeFunctionsValues(integration_method);
            const unsigned int num_gps = N_container.size1();
            const auto& integration_points = r_geom.IntegrationPoints(integration_method);

            const double p0 = n0.FastGetSolutionStepValue(WATER_PRESSURE);
            const double p1 = n1.FastGetSolutionStepValue(WATER_PRESSURE);
            const double p2 = n2.FastGetSolutionStepValue(WATER_PRESSURE);
            const double p3 = n3.FastGetSolutionStepValue(WATER_PRESSURE);

            bool is_filter_compressibility = false;
            if (has_compressibility && r_prop.Has(RETENTION_LAW) && r_prop[RETENTION_LAW] == "PressureFilterLaw") {
                is_filter_compressibility = true;
            }

            const bool needs_permeability_matrix = has_permeability || has_fluid_body_flow;
            const bool needs_gravity = has_fluid_body_flow || is_filter_compressibility;

            const double inv_viscosity = needs_permeability_matrix ? (1.0 / r_prop[DYNAMIC_VISCOSITY]) : 0.0;
            const double density_water = (has_fluid_body_flow || is_filter_compressibility) ? r_prop[DENSITY_WATER] : 0.0;
            const double dt_pressure_coeff = has_compressibility ? rCurrentProcessInfo[DT_PRESSURE_COEFFICIENT] : 0.0;

            double biot_solid_term = 0.0;
            double porosity_fluid_term = 0.0;
            double porosity = 0.0;
            double bulk_fluid_inv = 0.0;
            double inv_density_filter = 0.0;

            if (has_compressibility) {
                bulk_fluid_inv = 1.0 / r_prop[BULK_MODULUS_FLUID];
                if (is_filter_compressibility) {
                    inv_density_filter = 1.0 / (density_water * r_prop[FILTER_LENGTH]);
                } else {
                    const double biot_coeff = r_prop[BIOT_COEFFICIENT];
                    porosity = r_prop[POROSITY];
                    const double bulk_solid_inv = (r_prop.Has(IGNORE_UNDRAINED) && r_prop[IGNORE_UNDRAINED]) ? 0.0 : (1.0 / r_prop[BULK_MODULUS_SOLID]);
                    biot_solid_term = (biot_coeff - porosity) * bulk_solid_inv;
                    porosity_fluid_term = porosity * bulk_fluid_inv;
                }
            }

            // Precompute B_perm = dN_dx * perm_mat (4x3) once per element
            double B_perm[4][3];
            if (needs_permeability_matrix) {
                const double kxx = r_prop[PERMEABILITY_XX];
                const double kyy = r_prop[PERMEABILITY_YY];
                const double kzz = r_prop[PERMEABILITY_ZZ];
                const double kxy = r_prop[PERMEABILITY_XY];
                const double kyz = r_prop[PERMEABILITY_YZ];
                const double kzx = r_prop[PERMEABILITY_ZX];

                for (unsigned int i = 0; i < 4; ++i) {
                    const double gx = dN_dx[i][0], gy = dN_dx[i][1], gz = dN_dx[i][2];
                    B_perm[i][0] = gx * kxx + gy * kxy + gz * kzx;
                    B_perm[i][1] = gx * kxy + gy * kyy + gz * kyz;
                    B_perm[i][2] = gx * kzx + gy * kyz + gz * kzz;
                }
            }

            double acc0x = 0.0, acc0y = 0.0, acc0z = 0.0;
            double acc1x = 0.0, acc1y = 0.0, acc1z = 0.0;
            double acc2x = 0.0, acc2y = 0.0, acc2z = 0.0;
            double acc3x = 0.0, acc3y = 0.0, acc3z = 0.0;
            if (needs_gravity) {
                const auto& a0 = n0.FastGetSolutionStepValue(VOLUME_ACCELERATION);
                const auto& a1 = n1.FastGetSolutionStepValue(VOLUME_ACCELERATION);
                const auto& a2 = n2.FastGetSolutionStepValue(VOLUME_ACCELERATION);
                const auto& a3 = n3.FastGetSolutionStepValue(VOLUME_ACCELERATION);
                acc0x = a0[0]; acc0y = a0[1]; acc0z = a0[2];
                acc1x = a1[0]; acc1y = a1[1]; acc1z = a1[2];
                acc2x = a2[0]; acc2y = a2[1]; acc2z = a2[2];
                acc3x = a3[0]; acc3y = a3[1]; acc3z = a3[2];
            }

            double total_perm_scalar = 0.0;
            double flow_n0 = 0.0, flow_n1 = 0.0, flow_n2 = 0.0, flow_n3 = 0.0;
            double C_mat[4][4] = {{0.0}};

            RetentionLaw::Parameters retention_params(r_prop);
            const double* N_ptr = &(N_container(0, 0));

            for (unsigned int gp = 0; gp < num_gps; ++gp) {
                const double N0 = N_ptr[gp * 4 + 0];
                const double N1 = N_ptr[gp * 4 + 1];
                const double N2 = N_ptr[gp * 4 + 2];
                const double N3 = N_ptr[gp * 4 + 3];

                const double weight = detJ * integration_points[gp].Weight();
                const double p = N0 * p0 + N1 * p1 + N2 * p2 + N3 * p3;

                retention_params.SetFluidPressure(p);
                auto& r_ret_law = mRetentionLawVector[gp];

                double rel_perm = 0.0;
                if (needs_permeability_matrix) {
                    rel_perm = r_ret_law->CalculateRelativePermeability(retention_params);
                }

                if (has_permeability) {
                    total_perm_scalar += -weight * rel_perm * inv_viscosity;
                }

                if (has_fluid_body_flow) {
                    const double bishop = r_ret_law->CalculateBishopCoefficient(retention_params);
                    const double flow_scalar = weight * density_water * bishop * rel_perm * inv_viscosity;
                    flow_n0 += flow_scalar * N0;
                    flow_n1 += flow_scalar * N1;
                    flow_n2 += flow_scalar * N2;
                    flow_n3 += flow_scalar * N3;
                }

                if (has_compressibility) {
                    double cap = 0.0;
                    if (is_filter_compressibility) {
                        const double proj_g0 = N0 * acc0x + N1 * acc1x + N2 * acc2x + N3 * acc3x;
                        cap = inv_density_filter / proj_g0 + bulk_fluid_inv;
                    } else {
                        const double sat = r_ret_law->CalculateSaturation(retention_params);
                        const double dsat_dp = r_ret_law->CalculateDerivativeOfSaturation(retention_params);
                        cap = (biot_solid_term + porosity_fluid_term) * sat - porosity * dsat_dp;
                    }
                    const double cs = -cap * weight;
                    C_mat[0][0] += cs * N0 * N0;
                    C_mat[0][1] += cs * N0 * N1;
                    C_mat[0][2] += cs * N0 * N2;
                    C_mat[0][3] += cs * N0 * N3;
                    C_mat[1][1] += cs * N1 * N1;
                    C_mat[1][2] += cs * N1 * N2;
                    C_mat[1][3] += cs * N1 * N3;
                    C_mat[2][2] += cs * N2 * N2;
                    C_mat[2][3] += cs * N2 * N3;
                    C_mat[3][3] += cs * N3 * N3;
                }
            }

            if (has_compressibility) {
                C_mat[1][0] = C_mat[0][1];
                C_mat[2][0] = C_mat[0][2];
                C_mat[2][1] = C_mat[1][2];
                C_mat[3][0] = C_mat[0][3];
                C_mat[3][1] = C_mat[1][3];
                C_mat[3][2] = C_mat[2][3];
            }

            double K_mat[4][4];
            if (has_permeability) {
                for (unsigned int i = 0; i < 4; ++i) {
                    for (unsigned int j = i; j < 4; ++j) {
                        const double val = total_perm_scalar * (
                            B_perm[i][0] * dN_dx[j][0] +
                            B_perm[i][1] * dN_dx[j][1] +
                            B_perm[i][2] * dN_dx[j][2]);
                        K_mat[i][j] = val;
                        K_mat[j][i] = val;
                    }
                }
            }

            double flow_rhs[4] = {0.0, 0.0, 0.0, 0.0};
            if (has_fluid_body_flow) {
                const double gx = flow_n0 * acc0x + flow_n1 * acc1x + flow_n2 * acc2x + flow_n3 * acc3x;
                const double gy = flow_n0 * acc0y + flow_n1 * acc1y + flow_n2 * acc2y + flow_n3 * acc3y;
                const double gz = flow_n0 * acc0z + flow_n1 * acc1z + flow_n2 * acc2z + flow_n3 * acc3z;
                for (unsigned int i = 0; i < 4; ++i) {
                    flow_rhs[i] = B_perm[i][0] * gx + B_perm[i][1] * gy + B_perm[i][2] * gz;
                }
            }

            double* lhs_ptr = &(rLeftHandSideMatrix(0, 0));
            double* rhs_ptr = &(rRightHandSideVector[0]);

            if (has_permeability && has_compressibility) {
                const double pd0 = n0.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd1 = n1.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd2 = n2.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd3 = n3.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                for (unsigned int i = 0; i < 4; ++i) {
                    lhs_ptr[i * 4 + 0] = K_mat[i][0] + dt_pressure_coeff * C_mat[i][0];
                    lhs_ptr[i * 4 + 1] = K_mat[i][1] + dt_pressure_coeff * C_mat[i][1];
                    lhs_ptr[i * 4 + 2] = K_mat[i][2] + dt_pressure_coeff * C_mat[i][2];
                    lhs_ptr[i * 4 + 3] = K_mat[i][3] + dt_pressure_coeff * C_mat[i][3];

                    const double kp = K_mat[i][0] * p0 + K_mat[i][1] * p1 + K_mat[i][2] * p2 + K_mat[i][3] * p3;
                    const double cp = C_mat[i][0] * pd0 + C_mat[i][1] * pd1 + C_mat[i][2] * pd2 + C_mat[i][3] * pd3;
                    rhs_ptr[i] = -kp - cp + flow_rhs[i];
                }
            } else if (has_permeability) {
                for (unsigned int i = 0; i < 4; ++i) {
                    lhs_ptr[i * 4 + 0] = K_mat[i][0];
                    lhs_ptr[i * 4 + 1] = K_mat[i][1];
                    lhs_ptr[i * 4 + 2] = K_mat[i][2];
                    lhs_ptr[i * 4 + 3] = K_mat[i][3];

                    const double kp = K_mat[i][0] * p0 + K_mat[i][1] * p1 + K_mat[i][2] * p2 + K_mat[i][3] * p3;
                    rhs_ptr[i] = -kp + flow_rhs[i];
                }
            } else if (has_compressibility) {
                const double pd0 = n0.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd1 = n1.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd2 = n2.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                const double pd3 = n3.FastGetSolutionStepValue(DT_WATER_PRESSURE);
                for (unsigned int i = 0; i < 4; ++i) {
                    lhs_ptr[i * 4 + 0] = dt_pressure_coeff * C_mat[i][0];
                    lhs_ptr[i * 4 + 1] = dt_pressure_coeff * C_mat[i][1];
                    lhs_ptr[i * 4 + 2] = dt_pressure_coeff * C_mat[i][2];
                    lhs_ptr[i * 4 + 3] = dt_pressure_coeff * C_mat[i][3];

                    const double cp = C_mat[i][0] * pd0 + C_mat[i][1] * pd1 + C_mat[i][2] * pd2 + C_mat[i][3] * pd3;
                    rhs_ptr[i] = -cp + flow_rhs[i];
                }
            } else {
                noalias(rLeftHandSideMatrix) = ZeroMatrix{4, 4};
                for (unsigned int i = 0; i < 4; ++i) {
                    rhs_ptr[i] = flow_rhs[i];
                }
            }
            return;
        }
    }

    GeometryType::ShapeFunctionsGradientsType dN_dx_container;
    if (local_dim == 1) {
        r_geom.DeterminantOfJacobian(mDetJCcontainer, integration_method);
        dN_dx_container = r_geom.ShapeFunctionsLocalGradients(integration_method);
        std::transform(dN_dx_container.begin(), dN_dx_container.end(),
                       mDetJCcontainer.begin(), dN_dx_container.begin(), std::divides<>());
    } else {
        r_geom.ShapeFunctionsIntegrationPointsGradients(
            dN_dx_container, mDetJCcontainer, integration_method);
    }

    const auto& integration_points = r_geom.IntegrationPoints(integration_method);
    mIntegrationCoefficients = mIntegrationCoefficientsCalculator.Run<>(
        integration_points, mDetJCcontainer, this);

    const Matrix& N_container = r_geom.ShapeFunctionsValues(integration_method);
    const unsigned int num_gps = N_container.size1();

    array_1d<double, TNumNodes> nodal_p;
    for (unsigned int i = 0; i < TNumNodes; ++i) {
        nodal_p[i] = r_geom[i].FastGetSolutionStepValue(WATER_PRESSURE);
    }

    mFluidPressures.resize(num_gps);
    for (unsigned int gp = 0; gp < num_gps; ++gp) {
        double p = 0.0;
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            p += N_container(gp, i) * nodal_p[i];
        }
        mFluidPressures[gp] = p;
    }

    bool is_filter_compressibility = false;
    if (has_compressibility && r_prop.Has(RETENTION_LAW) && r_prop[RETENTION_LAW] == "PressureFilterLaw") {
        is_filter_compressibility = true;
    }

    const bool needs_permeability_matrix = has_permeability || has_fluid_body_flow;
    const bool needs_gravity = has_fluid_body_flow || is_filter_compressibility;

    const double inv_viscosity = needs_permeability_matrix ? (1.0 / r_prop[DYNAMIC_VISCOSITY]) : 0.0;
    const double density_water = (has_fluid_body_flow || is_filter_compressibility) ? r_prop[DENSITY_WATER] : 0.0;
    const double dt_pressure_coeff = has_compressibility ? rCurrentProcessInfo[DT_PRESSURE_COEFFICIENT] : 0.0;

    double biot_coeff = 0.0;
    double bulk_fluid_inv = 0.0;
    double bulk_solid_inv = 0.0;
    double porosity = 0.0;
    double filter_length = 0.0;

    if (has_compressibility) {
        bulk_fluid_inv = 1.0 / r_prop[BULK_MODULUS_FLUID];
        if (is_filter_compressibility) {
            filter_length = r_prop[FILTER_LENGTH];
        } else {
            biot_coeff = r_prop[BIOT_COEFFICIENT];
            porosity = r_prop[POROSITY];
            bulk_solid_inv = (r_prop.Has(IGNORE_UNDRAINED) && r_prop[IGNORE_UNDRAINED]) ? 0.0 : (1.0 / r_prop[BULK_MODULUS_SOLID]);
        }
    }

    array_1d<double, TNumNodes> nodal_p_dot;
    if (has_compressibility) {
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            nodal_p_dot[i] = r_geom[i].FastGetSolutionStepValue(DT_WATER_PRESSURE);
        }
    }

    array_1d<double, TNumNodes * TDim> volume_acceleration;
    GeometryType::JacobiansType J_container;
    if (needs_gravity) {
        GeoElementUtilities::GetNodalVariableVector<TDim, TNumNodes>(volume_acceleration, r_geom, VOLUME_ACCELERATION);
        if (local_dim == 1) {
            J_container.resize(num_gps);
            for (auto& j : J_container) {
                j.resize(r_geom.WorkingSpaceDimension(), 1, false);
            }
            r_geom.Jacobian(J_container, integration_method);
        }
    }

    BoundedMatrix<double, TNumNodes, TNumNodes> K_mat = ZeroMatrix(TNumNodes, TNumNodes);
    BoundedMatrix<double, TNumNodes, TNumNodes> C_mat = ZeroMatrix(TNumNodes, TNumNodes);
    array_1d<double, TNumNodes> flow_rhs = ZeroVector(TNumNodes);

    RetentionLaw::Parameters retention_params(r_prop);

    if (local_dim == TDim) {
        BoundedMatrix<double, TDim, TDim> perm_mat;
        if (needs_permeability_matrix) {
            GeoElementUtilities::FillPermeabilityMatrix(perm_mat, r_prop);
        }

        for (unsigned int gp = 0; gp < num_gps; ++gp) {
            const double weight = mIntegrationCoefficients[gp];
            const double p = mFluidPressures[gp];
            retention_params.SetFluidPressure(p);
            auto& r_ret_law = mRetentionLawVector[gp];

            double rel_perm = 0.0;
            if (needs_permeability_matrix) {
                rel_perm = r_ret_law->CalculateRelativePermeability(retention_params);
            }

            const auto& dN_dx = dN_dx_container[gp];

            if (has_permeability) {
                const double perm_scalar = -weight * rel_perm * inv_viscosity;
                const BoundedMatrix<double, TNumNodes, TDim> temp = prod(dN_dx, perm_mat);
                noalias(K_mat) += perm_scalar * prod(temp, trans(dN_dx));
            }

            if (has_fluid_body_flow) {
                const double bishop = r_ret_law->CalculateBishopCoefficient(retention_params);
                const double flow_scalar = weight * density_water * bishop * rel_perm * inv_viscosity;

                array_1d<double, TDim> body_acc;
                GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                    body_acc, N_container, volume_acceleration, gp);

                if constexpr (TDim == 1) {
                    array_1d<double, 1> tangent = column(J_container[gp], 0);
                    tangent /= norm_2(tangent);
                    body_acc[0] = tangent[0] * body_acc[0];
                }

                const array_1d<double, TDim> perm_g = prod(perm_mat, body_acc);
                noalias(flow_rhs) += flow_scalar * prod(dN_dx, perm_g);
            }

            if (has_compressibility) {
                double cap = 0.0;
                if (is_filter_compressibility) {
                    array_1d<double, TDim> body_acc;
                    GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                        body_acc, N_container, volume_acceleration, gp);
                    double proj_g0 = body_acc[0];
                    if constexpr (TDim == 1) {
                        array_1d<double, 1> tangent = column(J_container[gp], 0);
                        tangent /= norm_2(tangent);
                        proj_g0 = tangent[0] * body_acc[0];
                    }
                    cap = 1.0 / (density_water * proj_g0 * filter_length) + bulk_fluid_inv;
                } else {
                    const double sat = r_ret_law->CalculateSaturation(retention_params);
                    const double dsat_dp = r_ret_law->CalculateDerivativeOfSaturation(retention_params);
                    cap = (biot_coeff - porosity) * bulk_solid_inv * sat + porosity * bulk_fluid_inv * sat - porosity * dsat_dp;
                }
                const double comp_scalar = -cap * weight;
                const auto& N = row(N_container, gp);
                noalias(C_mat) += comp_scalar * outer_prod(N, N);
            }
        }
    } else {
        const Matrix permeability_matrix = GeoElementUtilities::FillPermeabilityMatrix(r_prop, local_dim);

        for (unsigned int gp = 0; gp < num_gps; ++gp) {
            const double weight = mIntegrationCoefficients[gp];
            const double p = mFluidPressures[gp];
            retention_params.SetFluidPressure(p);
            auto& r_ret_law = mRetentionLawVector[gp];

            double rel_perm = 0.0;
            if (needs_permeability_matrix) {
                rel_perm = r_ret_law->CalculateRelativePermeability(retention_params);
            }

            const auto& dN_dx = dN_dx_container[gp];

            if (has_permeability) {
                const double perm_scalar = -weight * rel_perm * inv_viscosity;
                noalias(K_mat) += perm_scalar * prod( Matrix(prod(dN_dx, permeability_matrix)), trans(dN_dx) );
            }

            if (has_fluid_body_flow) {
                const double bishop = r_ret_law->CalculateBishopCoefficient(retention_params);
                const double flow_scalar = weight * density_water * bishop * rel_perm * inv_viscosity;

                array_1d<double, TDim> body_acc;
                GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                    body_acc, N_container, volume_acceleration, gp);

                if (local_dim == 1) {
                    array_1d<double, TDim> tangent = column(J_container[gp], 0);
                    tangent /= norm_2(tangent);
                    const double proj_g = std::inner_product(tangent.begin(), tangent.end(), body_acc.begin(), 0.0);
                    const ScalarVector g_vec(1, proj_g);
                    noalias(flow_rhs) += flow_scalar * prod( Matrix(prod(dN_dx, permeability_matrix)), g_vec );
                } else {
                    noalias(flow_rhs) += flow_scalar * prod( Matrix(prod(dN_dx, permeability_matrix)), body_acc );
                }
            }

            if (has_compressibility) {
                double cap = 0.0;
                if (is_filter_compressibility) {
                    array_1d<double, TDim> body_acc;
                    GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                        body_acc, N_container, volume_acceleration, gp);
                    double proj_g0 = body_acc[0];
                    if (local_dim == 1) {
                        array_1d<double, TDim> tangent = column(J_container[gp], 0);
                        tangent /= norm_2(tangent);
                        proj_g0 = std::inner_product(tangent.begin(), tangent.end(), body_acc.begin(), 0.0);
                    }
                    cap = 1.0 / (density_water * proj_g0 * filter_length) + bulk_fluid_inv;
                } else {
                    const double sat = r_ret_law->CalculateSaturation(retention_params);
                    const double dsat_dp = r_ret_law->CalculateDerivativeOfSaturation(retention_params);
                    cap = (biot_coeff - porosity) * bulk_solid_inv * sat + porosity * bulk_fluid_inv * sat - porosity * dsat_dp;
                }
                const double comp_scalar = -cap * weight;
                const auto& N = row(N_container, gp);
                noalias(C_mat) += comp_scalar * outer_prod(N, N);
            }
        }
    }

    if (has_permeability && has_compressibility) {
        noalias(rLeftHandSideMatrix) = K_mat + dt_pressure_coeff * C_mat;
        if (has_fluid_body_flow) {
            noalias(rRightHandSideVector) = -prod(K_mat, nodal_p) - prod(C_mat, nodal_p_dot) + flow_rhs;
        } else {
            noalias(rRightHandSideVector) = -prod(K_mat, nodal_p) - prod(C_mat, nodal_p_dot);
        }
    } else if (has_permeability) {
        noalias(rLeftHandSideMatrix) = K_mat;
        if (has_fluid_body_flow) {
            noalias(rRightHandSideVector) = -prod(K_mat, nodal_p) + flow_rhs;
        } else {
            noalias(rRightHandSideVector) = -prod(K_mat, nodal_p);
        }
    } else if (has_compressibility) {
        noalias(rLeftHandSideMatrix) = dt_pressure_coeff * C_mat;
        if (has_fluid_body_flow) {
            noalias(rRightHandSideVector) = -prod(C_mat, nodal_p_dot) + flow_rhs;
        } else {
            noalias(rRightHandSideVector) = -prod(C_mat, nodal_p_dot);
        }
    } else {
        noalias(rLeftHandSideMatrix) = ZeroMatrix{TNumNodes, TNumNodes};
        if (has_fluid_body_flow) {
            noalias(rRightHandSideVector) = flow_rhs;
        } else {
            noalias(rRightHandSideVector) = ZeroVector{TNumNodes};
        }
    }

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateRightHandSide(VectorType&        rRightHandSideVector,
                                                        const ProcessInfo& rCurrentProcessInfo)
{
    if (rRightHandSideVector.size() != TNumNodes) {
        rRightHandSideVector.resize(TNumNodes, false);
    }
    noalias(rRightHandSideVector) = ZeroVector{TNumNodes};
    CachingDataForCalculator();
    for (const auto& rContribution : mContributions) {
        const auto calculator = CreateCalculator(rContribution, rCurrentProcessInfo);
        noalias(rRightHandSideVector) += calculator->RHSContribution();
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateLeftHandSide(MatrixType&        rLeftHandSideMatrix,
                                                       const ProcessInfo& rCurrentProcessInfo)
{
    if (rLeftHandSideMatrix.size1() != TNumNodes || rLeftHandSideMatrix.size2() != TNumNodes) {
        rLeftHandSideMatrix.resize(TNumNodes, TNumNodes, false);
    }
    noalias(rLeftHandSideMatrix) = ZeroMatrix{TNumNodes, TNumNodes};
    CachingDataForCalculator();
    for (const auto& rContribution : mContributions) {
        const auto calculator = CreateCalculator(rContribution, rCurrentProcessInfo);
        if (const auto LHSContribution = calculator->LHSContribution())
            noalias(rLeftHandSideMatrix) += *LHSContribution;
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
GeometryData::IntegrationMethod PwElement<TDim, TNumNodes>::GetIntegrationMethod() const
{
    switch (this->GetGeometry().GetGeometryOrderType()) {
        using enum GeometryData::KratosGeometryOrderType;
        using enum GeometryData::IntegrationMethod;
    case Kratos_Cubic_Order:
        return GetGeometry().LocalSpaceDimension() == 1 ? GI_GAUSS_3 : GI_GAUSS_4;
    case Kratos_Quartic_Order:
        return GI_GAUSS_5;
    default:
        return GI_GAUSS_2;
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
int PwElement<TDim, TNumNodes>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    CheckUtilities::CheckDomainSize(
        GetGeometry().DomainSize(), Id(),
        GetGeometry().LocalSpaceDimension() == 1 ? "Length" : std::optional<std::string>{});

    const auto r_geometry = this->GetGeometry();
    CheckUtilities::CheckHasNodalSolutionStepData(
        r_geometry, {std::cref(WATER_PRESSURE), std::cref(DT_WATER_PRESSURE), std::cref(VOLUME_ACCELERATION)});
    CheckUtilities::CheckHasDofs(r_geometry, {std::cref(WATER_PRESSURE)});

    const auto            r_properties = this->GetProperties();
    const CheckProperties check_properties(r_properties, "material properties at element",
                                           this->Id(), CheckProperties::Bounds::AllInclusive);
    check_properties.Check(DENSITY_WATER);
    check_properties.Check(DENSITY_SOLID);
    constexpr auto max_value_porosity = 1.0;
    check_properties.Check(POROSITY, max_value_porosity);
    check_properties.Check(BULK_MODULUS_SOLID);
    check_properties.Check(BULK_MODULUS_FLUID);
    check_properties.Check(DYNAMIC_VISCOSITY);
    check_properties.Check(BIOT_COEFFICIENT);

    check_properties.Check(PERMEABILITY_XX);
    if (GetGeometry().LocalSpaceDimension() > 1) {
        check_properties.Check(PERMEABILITY_YY);
        check_properties.Check(PERMEABILITY_XY);
        if constexpr (TDim > 2) {
            check_properties.Check(PERMEABILITY_ZZ);
            check_properties.Check(PERMEABILITY_YZ);
            check_properties.Check(PERMEABILITY_ZX);
        }
    }
    if (this->GetGeometry().WorkingSpaceDimension() == 2)
        CheckUtilities::CheckForNonZeroZCoordinateIn2D(this->GetGeometry());

    return RetentionLaw::Check(mRetentionLawVector, r_properties, rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CalculateOnIntegrationPoints(const Variable<Matrix>& rVariable,
                                                              std::vector<Matrix>&    rOutput,
                                                              const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_geometry = this->GetGeometry();
    const auto number_of_integration_points = r_geometry.IntegrationPointsNumber(GetIntegrationMethod());

    rOutput.resize(number_of_integration_points);

    if (rVariable == PERMEABILITY_MATRIX) {
        BoundedMatrix<double, TDim, TDim> permeability_matrix;
        GeoElementUtilities::FillPermeabilityMatrix(permeability_matrix, this->GetProperties());
        std::fill_n(rOutput.begin(), number_of_integration_points, permeability_matrix);
    } else {
        for (unsigned int i = 0; i < number_of_integration_points; ++i) {
            rOutput[i].resize(TDim, TDim, false);
            noalias(rOutput[i]) = ZeroMatrix(TDim, TDim);
        }
    }

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
std::vector<double> PwElement<TDim, TNumNodes>::CalculateIntegrationCoefficients(const Vector& rDetJs) const
{
    const GeometryType::IntegrationPointsArrayType& integration_points =
        this->GetGeometry().IntegrationPoints(GetIntegrationMethod());
    return mIntegrationCoefficientsCalculator.Run<>(integration_points, rDetJs, this);
}

template <unsigned int TDim, unsigned int TNumNodes>
std::vector<Vector> PwElement<TDim, TNumNodes>::CalculateProjectedGravityAtIntegrationPoints(const Matrix& rNContainer) const
{
    const auto number_integration_points = GetGeometry().IntegrationPointsNumber(GetIntegrationMethod());

    array_1d<double, TNumNodes * TDim> volume_acceleration;
    GeoElementUtilities::GetNodalVariableVector<TDim, TNumNodes>(volume_acceleration, GetGeometry(),
                                                                 VOLUME_ACCELERATION);
    array_1d<double, TDim> body_acceleration;

    std::vector<Vector> projected_gravity;
    projected_gravity.reserve(number_integration_points);
    if (GetGeometry().LocalSpaceDimension() == 1) {
        GeometryType::JacobiansType J_container{number_integration_points};
        for (auto& j : J_container) {
            j.resize(GetGeometry().WorkingSpaceDimension(), GetGeometry().LocalSpaceDimension(), false);
        }
        GetGeometry().Jacobian(J_container, this->GetIntegrationMethod());
        for (unsigned int integration_point_index = 0;
             integration_point_index < number_integration_points; ++integration_point_index) {
            GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                body_acceleration, rNContainer, volume_acceleration, integration_point_index);
            array_1d<double, TDim> tangent_vector = column(J_container[integration_point_index], 0);
            tangent_vector /= norm_2(tangent_vector);
            projected_gravity.emplace_back(
                ScalarVector(1, std::inner_product(tangent_vector.begin(), tangent_vector.end(),
                                                   body_acceleration.begin(), 0.0)));
        }
    } else {
        for (unsigned int integration_point_index = 0;
             integration_point_index < number_integration_points; ++integration_point_index) {
            GeoElementUtilities::InterpolateVariableWithComponents<TDim, TNumNodes>(
                body_acceleration, rNContainer, volume_acceleration, integration_point_index);
            projected_gravity.emplace_back(body_acceleration);
        }
    }

    return projected_gravity;
}

template <unsigned int TDim, unsigned int TNumNodes>
std::unique_ptr<IntegrationCoefficientModifier> PwElement<TDim, TNumNodes>::CloneIntegrationCoefficientModifier() const
{
    return mIntegrationCoefficientsCalculator.CloneModifier();
}

template <unsigned int TDim, unsigned int TNumNodes>
std::unique_ptr<ContributionCalculator<TNumNodes>> PwElement<TDim, TNumNodes>::CreateCalculator(
    const CalculationContribution& rContribution, const ProcessInfo& rCurrentProcessInfo)
{
    switch (rContribution) {
        using enum CalculationContribution;
    case Permeability:
        return std::make_unique<PermeabilityCalculator<TNumNodes>>(CreatePermeabilityInputProvider());
    case Compressibility:
        if (GetProperties()[RETENTION_LAW] == "PressureFilterLaw") {
            return std::make_unique<FilterCompressibilityCalculator<TNumNodes>>(
                CreateFilterCompressibilityInputProvider(rCurrentProcessInfo));
        }
        return std::make_unique<CompressibilityCalculator<TNumNodes>>(
            CreateCompressibilityInputProvider(rCurrentProcessInfo));
    case FluidBodyFlow:
        return std::make_unique<FluidBodyFlowCalculator<TNumNodes>>(CreateFluidBodyFlowInputProvider());
    default:
        KRATOS_ERROR << "Unknown contribution" << std::endl;
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::CachingDataForCalculator()
{
    mIntegrationCoefficients = CalculateIntegrationCoefficients();
    mNContainer              = CalculateNContainer();
    mFluidPressures          = CalculateFluidPressure();
}

template <unsigned int TDim, unsigned int TNumNodes>
typename CompressibilityCalculator<TNumNodes>::InputProvider PwElement<TDim, TNumNodes>::CreateCompressibilityInputProvider(
    const ProcessInfo& rCurrentProcessInfo)
{
    return typename CompressibilityCalculator<TNumNodes>::InputProvider(
        MakePropertiesGetter(), MakeRetentionLawsGetter(), GetNContainer(), GetIntegrationCoefficients(),
        MakeMatrixScalarFactorGetter(rCurrentProcessInfo), MakeNodalVariableGetter(), GetFluidPressures());
}

template <unsigned int TDim, unsigned int TNumNodes>
typename FilterCompressibilityCalculator<TNumNodes>::InputProvider PwElement<TDim, TNumNodes>::CreateFilterCompressibilityInputProvider(
    const ProcessInfo& rCurrentProcessInfo)
{
    return typename FilterCompressibilityCalculator<TNumNodes>::InputProvider(
        MakePropertiesGetter(), GetNContainer(), GetIntegrationCoefficients(),
        MakeProjectedGravityForIntegrationPointsGetter(),
        MakeMatrixScalarFactorGetter(rCurrentProcessInfo), MakeNodalVariableGetter());
}

template <unsigned int TDim, unsigned int TNumNodes>
typename PermeabilityCalculator<TNumNodes>::InputProvider PwElement<TDim, TNumNodes>::CreatePermeabilityInputProvider()
{
    return typename PermeabilityCalculator<TNumNodes>::InputProvider(
        MakePropertiesGetter(), MakeRetentionLawsGetter(), MakeMaterialPermeabilityGetter(),
        GetIntegrationCoefficients(), MakeNodalVariableGetter(),
        MakeShapeFunctionLocalGradientsGetter(), GetFluidPressures());
}

template <unsigned int TDim, unsigned int TNumNodes>
typename FluidBodyFlowCalculator<TNumNodes>::InputProvider PwElement<TDim, TNumNodes>::CreateFluidBodyFlowInputProvider()
{
    return typename FluidBodyFlowCalculator<TNumNodes>::InputProvider(
        MakePropertiesGetter(), MakeRetentionLawsGetter(), MakeMaterialPermeabilityGetter(),
        GetIntegrationCoefficients(), MakeProjectedGravityForIntegrationPointsGetter(),
        MakeShapeFunctionLocalGradientsGetter(), GetFluidPressures());
}

template <unsigned int TDim, unsigned int TNumNodes>
Matrix PwElement<TDim, TNumNodes>::CalculateNContainer()
{
    return GetGeometry().ShapeFunctionsValues(GetIntegrationMethod());
}

template <unsigned int TDim, unsigned int TNumNodes>
std::vector<double> PwElement<TDim, TNumNodes>::CalculateIntegrationCoefficients()
{
    GetGeometry().DeterminantOfJacobian(mDetJCcontainer, this->GetIntegrationMethod());
    return mIntegrationCoefficientsCalculator.Run<>(
        GetGeometry().IntegrationPoints(GetIntegrationMethod()), mDetJCcontainer, this);
}

template <unsigned int TDim, unsigned int TNumNodes>
std::vector<double> PwElement<TDim, TNumNodes>::CalculateFluidPressure()
{
    return GeoTransportEquationUtilities::CalculateFluidPressures(
        mNContainer, VariablesUtilities::GetNodalValues<TNumNodes>(this->GetGeometry(), WATER_PRESSURE));
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::DofsVectorType PwElement<TDim, TNumNodes>::GetDofs() const
{
    return Geo::DofUtilities::ExtractDofsFromNodes(GetGeometry(), WATER_PRESSURE);
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    std::vector<size_t> contributions(mContributions.size());
    std::transform(mContributions.begin(), mContributions.end(), contributions.begin(),
                   [](CalculationContribution c) { return static_cast<size_t>(c); });
    rSerializer.save("Contribution", contributions);
    rSerializer.save("RetentionlawVector", mRetentionLawVector);
    rSerializer.save("IntegrationCoefficientsCalculator", mIntegrationCoefficientsCalculator);
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwElement<TDim, TNumNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    std::vector<size_t> contributions;
    rSerializer.load("Contribution", contributions);
    mContributions.clear();
    std::transform(contributions.begin(), contributions.end(), std::back_inserter(mContributions),
                   [](size_t c) { return static_cast<CalculationContribution>(c); });
    rSerializer.load("RetentionlawVector", mRetentionLawVector);
    rSerializer.save("IntegrationCoefficientsCalculator", mIntegrationCoefficientsCalculator);
}

template class PwElement<2, 2>;
template class PwElement<2, 3>;
template class PwElement<2, 4>;
template class PwElement<2, 5>;
template class PwElement<3, 2>;
template class PwElement<3, 3>;
template class PwElement<3, 4>;

} // Namespace Kratos
