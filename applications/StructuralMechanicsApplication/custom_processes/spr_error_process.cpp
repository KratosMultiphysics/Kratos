// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Anna Rehr
//  Co-author   :    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "structural_mechanics_application_variables.h"
#include "utilities/math_utils.h"
#include "processes/find_nodal_neighbours_process.h"
#include "custom_processes/spr_error_process.h"
#include "utilities/variable_utils.h"

namespace Kratos
{
template<SizeType TDim>
SPRErrorProcess<TDim>::SPRErrorProcess(
    ModelPart& rThisModelPart,
    Parameters ThisParameters
    ): mThisModelPart(rThisModelPart)
{
    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());

    mpStressVariable = &KratosComponents<Variable<Vector>>::Get(ThisParameters["stress_vector_variable"].GetString());
    mEchoLevel = ThisParameters["echo_level"].GetInt();
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
void SPRErrorProcess<TDim>::Execute()
{
    // Getting process info
    ProcessInfo::Pointer p_process_info = mThisModelPart.pGetProcessInfo();

    // Some initializations
    VariableUtils().SetNonHistoricalVariable(ELEMENT_ERROR, 0.0, mThisModelPart.Elements());
    VariableUtils().SetNonHistoricalVariable(ELEMENT_H, 0.0, mThisModelPart.Elements());

    /************************************************************************
    --1-- Calculate superconvergent stresses (at the nodes) --1--
    ************************************************************************/
    CalculateSuperconvergentStresses();

    /******************************************************************************
    --2-- Calculate error estimation --2--
    ******************************************************************************/
    double energy_norm_overall = 0.0;
    double error_overall = 0.0;
    CalculateErrorEstimation(energy_norm_overall, error_overall);

    // Final calculations
    const double tolerance = std::numeric_limits<double>::epsilon();
    const double denominator = std::sqrt(std::pow(error_overall, 2) + std::pow(energy_norm_overall , 2));
    const double coeff = denominator < tolerance ? 1.0 : 1.0/denominator;
    KRATOS_WARNING_IF("SPRErrorProcess", denominator < tolerance) << "Denominator of error estimate zero or almost zero " << denominator << std::endl;
    p_process_info->SetValue(ENERGY_NORM_OVERALL, energy_norm_overall);
    p_process_info->SetValue(ERROR_OVERALL, error_overall);
    p_process_info->SetValue(ERROR_RATIO, coeff * error_overall);
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
void SPRErrorProcess<TDim>::CalculateSuperconvergentStresses()
{
    // We do a find of neighbours
    FindNodalNeighbours(mThisModelPart);

    // Iteration over all nodes -- construction of patches
    NodesArrayType& r_nodes_array = mThisModelPart.Nodes();
    if (r_nodes_array.empty()) {
        return;
    }
    r_nodes_array.Sort();

    const int num_nodes = static_cast<int>(r_nodes_array.size());
    const auto it_node_begin = r_nodes_array.begin();

    // Some initializations
    VariableUtils().SetNonHistoricalVariableToZero(RECOVERED_STRESS, r_nodes_array);

    // Precompute stresses and integration coordinates once per element to avoid OpenMP races on shared elements
    ElementsArrayType& r_elements_array = mThisModelPart.Elements();
    r_elements_array.Sort();
    const int num_elem = static_cast<int>(r_elements_array.size());
    const auto it_elem_begin = r_elements_array.begin();
    const auto& r_process_info = mThisModelPart.GetProcessInfo();

    mElementStresses.resize(num_elem);
    mElementIntegrationCoordinates.resize(num_elem);

    #pragma omp parallel for
    for (int i_elem = 0; i_elem < num_elem; ++i_elem) {
        auto it_elem = it_elem_begin + i_elem;
        it_elem->CalculateOnIntegrationPoints(*mpStressVariable, mElementStresses[i_elem], r_process_info);
        it_elem->CalculateOnIntegrationPoints(INTEGRATION_COORDINATES, mElementIntegrationCoordinates[i_elem], r_process_info);
    }

    #pragma omp parallel for
    for (int i_node = 0; i_node < num_nodes; ++i_node) {
        auto it_node = it_node_begin + i_node;

        KRATOS_DEBUG_ERROR_IF_NOT(it_node->Has(NEIGHBOUR_ELEMENTS)) << "SPRErrorProcess:: Search didn't work with elements" << std::endl;
        const SizeType neighbour_size = it_node->GetValue(NEIGHBOUR_ELEMENTS).size();

        Vector sigma_recovered = ZeroVector(SigmaSize);

        if (neighbour_size > TDim) {
            CalculatePatch(it_node, it_node, neighbour_size, sigma_recovered);
            it_node->SetValue(RECOVERED_STRESS, sigma_recovered);

            KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 2) << "Recovered sigma: " << sigma_recovered << std::endl;
        } else {
            KRATOS_DEBUG_ERROR_IF_NOT(it_node->Has(NEIGHBOUR_NODES)) << "SPRErrorProcess:: Search didn't work with nodes" << std::endl;
            auto& r_neigh_nodes = it_node->GetValue(NEIGHBOUR_NODES);
            IndexType count_i = 0;
            for (auto it_neighbour_nodes = r_neigh_nodes.begin(); it_neighbour_nodes != r_neigh_nodes.end(); ++it_neighbour_nodes) {
                const auto it_node_loop = r_nodes_array.find(it_neighbour_nodes->Id());
                if (it_node_loop != r_nodes_array.end()) {
                    const SizeType size_elem_neigh = it_node_loop->GetValue(NEIGHBOUR_ELEMENTS).size();
                    if (size_elem_neigh > TDim) {
                        Vector sigma_recovered_i = ZeroVector(SigmaSize);
                        CalculatePatch(it_node, it_node_loop, neighbour_size, sigma_recovered_i);
                        noalias(sigma_recovered) += sigma_recovered_i;
                        ++count_i;
                    }
                }
            }

            // Average solution from different patches
            if (count_i > 0) {
                sigma_recovered /= static_cast<double>(count_i);
            }

            it_node->SetValue(RECOVERED_STRESS, sigma_recovered);
            KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 2) << "Recovered sigma: " << sigma_recovered << std::endl;
        }
    }

    mElementStresses.clear();
    mElementIntegrationCoordinates.clear();
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
void SPRErrorProcess<TDim>::CalculateErrorEstimation(
    double& rEnergyNormOverall,
    double& rErrorOverall
    )
{
    // Loop over all elements:
    ElementsArrayType& r_elements_array = mThisModelPart.Elements();
    const int num_elem = static_cast<int>(r_elements_array.size());
    const auto it_elem_begin = r_elements_array.begin();

    // Process info
    const auto& r_process_info = mThisModelPart.GetProcessInfo();

    // Compute the error estimate per element
    double error_overall= 0.0;
    double energy_norm_overall = 0.0;

    // Auxiliary GP vectors
    std::vector<double> error_integration_point, strain_energy;

    #pragma omp parallel for reduction(+:error_overall, energy_norm_overall) firstprivate(error_integration_point,strain_energy)
    for(int i_elem = 0; i_elem < num_elem; ++i_elem){
        auto it_elem = it_elem_begin + i_elem;

        it_elem->CalculateOnIntegrationPoints(ERROR_INTEGRATION_POINT, error_integration_point, r_process_info);

        // The error_integration_point is printed
        if (mEchoLevel > 2) {
            std::stringstream ss_error_integration_point;
            ss_error_integration_point << error_integration_point;
            KRATOS_INFO("SPRErrorProcess") << "Error GP:" << ss_error_integration_point.str() << std::endl;
        }

        // We compute the error overall
        double error_energy_norm = 0.0;
        for(IndexType i = 0;i < error_integration_point.size();++i) {
            error_energy_norm += error_integration_point[i];
        }
        error_overall += error_energy_norm;
        error_energy_norm = std::sqrt(error_energy_norm);
        it_elem->SetValue(ELEMENT_ERROR, error_energy_norm);

        // We compute now the energy norm
        it_elem->CalculateOnIntegrationPoints(STRAIN_ENERGY, strain_energy, r_process_info);

        double energy_norm = 0.0;
        for(IndexType i = 0;i < strain_energy.size(); ++i) {
            energy_norm += 2.0 * strain_energy[i];
        }
        energy_norm_overall += energy_norm;
        energy_norm= std::sqrt(energy_norm);

        KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 2) << "Element Id:" << it_elem->Id() << ". Element error: " << error_energy_norm << ". Energy norm: " << energy_norm << std::endl;
    }

    rErrorOverall = std::sqrt(error_overall);
    rEnergyNormOverall = std::sqrt(energy_norm_overall);
    const double error_percentage = rErrorOverall/std::sqrt((std::pow(rErrorOverall, 2) + std::pow(rEnergyNormOverall, 2)));

    KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 1)
        << "Overall error norm: " << rErrorOverall << std::endl
        << "Overall energy norm: "<< rEnergyNormOverall << std::endl
        << "Error in percent: " << error_percentage << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
void SPRErrorProcess<TDim>::CalculatePatch(
    NodeItType itNode,
    NodeItType itPatchNode,
    const SizeType NeighbourSize,
    Vector& rSigmaRecovered
    )
{
    std::vector<Vector> local_stress_vector;
    std::vector<array_1d<double, 3>> local_coordinates_vector;

    // Our interest is to assemble the system A and b to solve a local problem for the element and estimate the new element size
    BoundedMatrix<double, TDim + 1, TDim + 1> A = ZeroMatrix(TDim + 1, TDim + 1);
    BoundedMatrix<double, TDim + 1, SigmaSize> b = ZeroMatrix(TDim + 1, SigmaSize);
    BoundedMatrix<double, 1, TDim + 1> p_k;
    BoundedMatrix<double, 1, SigmaSize> sigma;

    // Getting the process info and precomputed element cache (if available)
    const auto& r_process_info = mThisModelPart.GetProcessInfo();
    const ElementsArrayType& r_elements_array = mThisModelPart.Elements();
    const bool use_cache = (!mElementStresses.empty() && mElementStresses.size() == r_elements_array.size());

    auto& neigh_elements = itPatchNode->GetValue(NEIGHBOUR_ELEMENTS);
    for (WeakElementItType it_elem = neigh_elements.begin(); it_elem != neigh_elements.end(); ++it_elem) {
        const std::vector<Vector>* p_stress_vector = nullptr;
        const std::vector<array_1d<double, 3>>* p_coordinates_vector = nullptr;

        if (use_cache) {
            const auto it_found = r_elements_array.find(it_elem->Id());
            if (it_found != r_elements_array.end()) {
                const SizeType elem_index = static_cast<SizeType>(std::distance(r_elements_array.begin(), it_found));
                p_stress_vector = &mElementStresses[elem_index];
                p_coordinates_vector = &mElementIntegrationCoordinates[elem_index];
            }
        }

        if (p_stress_vector == nullptr) {
            it_elem->CalculateOnIntegrationPoints(*mpStressVariable, local_stress_vector, r_process_info);
            it_elem->CalculateOnIntegrationPoints(INTEGRATION_COORDINATES, local_coordinates_vector, r_process_info);
            p_stress_vector = &local_stress_vector;
            p_coordinates_vector = &local_coordinates_vector;
        }

        const SizeType num_gp = std::min(p_stress_vector->size(), p_coordinates_vector->size());
        for (IndexType i_gp = 0; i_gp < num_gp; ++i_gp) {
            const Vector& r_stress = (*p_stress_vector)[i_gp];
            const array_1d<double, 3>& r_coords = (*p_coordinates_vector)[i_gp];

            KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 3)
                << "\tStress: " << r_stress << std::endl
                << "\tx: " << r_coords[0] << "\ty: " << r_coords[1] << "\tz_coordinate: " << r_coords[2] << std::endl;

            for (IndexType j = 0; j < SigmaSize; ++j) {
                sigma(0, j) = r_stress[j];
            }
            p_k(0, 0) = 1.0;
            p_k(0, 1) = r_coords[0] - itPatchNode->X();
            p_k(0, 2) = r_coords[1] - itPatchNode->Y();
            if constexpr (TDim == 3) {
                p_k(0, 3) = r_coords[2] - itPatchNode->Z();
            }

            // Finally we add the contributions to our local system (A, b)
            noalias(A) += prod(trans(p_k), p_k);
            noalias(b) += prod(trans(p_k), sigma);
        }
    }

    double det;
    BoundedMatrix<double, TDim + 1, TDim + 1> invA;
    MathUtils<double>::InvertMatrix(A, invA, det, -1.0); // We consider a negative tolerance in order to avoid error

    KRATOS_INFO_IF("SPRErrorProcess", mEchoLevel > 3) << A << std::endl << invA << std::endl << det << std::endl;

    // Diagonal regularization (Tikhonov) in case of almost zero determinant
    const double tolerance = std::numeric_limits<double>::epsilon();
    if (std::abs(det) < tolerance) {
        KRATOS_WARNING_IF("SPRErrorProcess", mEchoLevel == 2) << A << std::endl;
        for (IndexType i = 0; i < TDim + 1; ++i) {
            A(i, i) += 0.001;
        }
        MathUtils<double>::InvertMatrix(A, invA, det);
        KRATOS_WARNING_IF("SPRErrorProcess", mEchoLevel > 0) << "det: " << det << std::endl;
    }

    const BoundedMatrix<double, TDim + 1, SigmaSize> coeff = prod(invA, b);

    if (NeighbourSize > TDim) {
        noalias(rSigmaRecovered) = row(coeff, 0);
    } else {
        p_k(0, 0) = 1.0;
        p_k(0, 1) = itNode->X() - itPatchNode->X();
        p_k(0, 2) = itNode->Y() - itPatchNode->Y();
        if constexpr (TDim == 3) {
            p_k(0, 3) = itNode->Z() - itPatchNode->Z();
        }
        const BoundedMatrix<double, 1, SigmaSize> sigma = prod(p_k, coeff);
        noalias(rSigmaRecovered) = row(sigma, 0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
inline void SPRErrorProcess<TDim>::FindNodalNeighbours(ModelPart& rModelPart)
{
    auto& r_nodes_array = rModelPart.Nodes();
    if (r_nodes_array.empty()) {
        return;
    }

    FindNodalNeighboursProcess find_neighbours(rModelPart);
    const auto it_node_begin = r_nodes_array.begin();
    if (it_node_begin->Has(NEIGHBOUR_ELEMENTS)) { // Clear previous neighbours
        find_neighbours.ClearNeighbours();
    } else { // Initialize neighbours
        #pragma omp parallel for
        for (int i = 0; i < static_cast<int>(r_nodes_array.size()); ++i) {
            auto it_node = it_node_begin + i;
            it_node->SetValue(NEIGHBOUR_NODES, GlobalPointersVector<Node>());
            it_node->SetValue(NEIGHBOUR_ELEMENTS, GlobalPointersVector<Element>());
        }
    }
    find_neighbours.Execute();
}


/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim>
const Parameters SPRErrorProcess<TDim>::GetDefaultParameters() const
{
    const Parameters default_parameters = Parameters(R"(
    {
        "stress_vector_variable" : "CAUCHY_STRESS_VECTOR",
        "echo_level"             : 0
    })" );

    return default_parameters;
}

/***********************************************************************************/
/***********************************************************************************/

template class SPRErrorProcess<2>;
template class SPRErrorProcess<3>;

};// namespace Kratos.
