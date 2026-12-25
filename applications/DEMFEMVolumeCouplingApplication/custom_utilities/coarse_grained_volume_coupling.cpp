#include "custom_utilities/coarse_grained_volume_coupling.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "DEMFEM_volume_coupling_application.h"
#include "custom_elements/volume_coupling_element.h"
#include "custom_elements/volume_coupling_particle.h"
#include "includes/checks.h"
#include "includes/model_part.h"
#include "spatial_containers/bins_dynamic.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{
namespace
{
using Coordinates = array_1d<double, 3>;
using ParticleBins = BinsDynamic<3, Node, std::vector<Node*>>;

struct ParticleContribution
{
    Node* pNode;
    double Weight;
    bool IsInside;
    Coordinates Force = ZeroVector(3);
};

struct ElementContributions
{
    Vector Force;
    std::vector<ParticleContribution> Particles;
};

ElementContributions CalculateElementContributions(
    const Element& rElement,
    ParticleBins& rBins,
    std::vector<Node*>& rCandidates,
    const double Width,
    const double Penalty,
    const double DeltaTime,
    const double MinimumParticleWeight)
{
    ElementContributions result;
    if (rElement.IsDefined(ACTIVE) && rElement.IsNot(ACTIVE)) {
        return result;
    }

    const auto& r_geometry = rElement.GetGeometry();
    const auto integration_method = rElement.GetIntegrationMethod();
    const auto& r_points = r_geometry.IntegrationPoints(integration_method);
    const auto& r_shape_functions = r_geometry.ShapeFunctionsValues(integration_method);
    const auto number_of_nodes = r_geometry.PointsNumber();
    const auto dimension = r_geometry.WorkingSpaceDimension();
    Coordinates lower = r_geometry[0].Coordinates();
    Coordinates upper = lower;
    for (const auto& r_node : r_geometry) {
        for (IndexType d = 0; d < 3; ++d) {
            lower[d] = std::min(lower[d], r_node.Coordinates()[d]);
            upper[d] = std::max(upper[d], r_node.Coordinates()[d]);
        }
    }

    std::vector<Coordinates> gauss_positions(r_points.size());
    Vector measures;
    r_geometry.DeterminantOfJacobian(measures, integration_method);
    for (IndexType q = 0; q < r_points.size(); ++q) {
        r_geometry.GlobalCoordinates(gauss_positions[q], q, integration_method);
        KRATOS_ERROR_IF_NOT(measures[q] > 0.0 && std::isfinite(measures[q]))
            << "Invalid Jacobian in coupling element " << rElement.Id() << std::endl;
        measures[q] *= r_points[q].Weight();
        if (dimension == 2 && rElement.GetProperties().Has(THICKNESS)) {
            measures[q] *= rElement.GetProperties()[THICKNESS];
        }
    }

    const Coordinates center = 0.5 * (lower + upper);
    double radius = norm_2(upper - center);
    for (const auto& r_position : gauss_positions) {
        radius = std::max(radius, norm_2(r_position - center));
    }
    const double tolerance = 1e-10 * radius;
    const auto count = rBins.SearchInRadius(Node(0, center[0], center[1], center[2]),
        radius + Width + tolerance, rCandidates.begin(), rCandidates.size());
    if (count == 0) {
        return result;
    }

    Matrix projection(number_of_nodes, count, 0.0);
    Vector local_shape_functions(number_of_nodes);
    for (IndexType p = 0; p < count; ++p) {
        const auto& r_position = rCandidates[p]->Coordinates();
        bool in_box = true;
        for (IndexType d = 0; d < 3; ++d) {
            in_box = in_box && r_position[d] >= lower[d] - tolerance && r_position[d] <= upper[d] + tolerance;
        }
        Coordinates local_position;
        const bool inside = in_box && r_geometry.IsInside(r_position, local_position, 1e-10);
        double particle_weight = 1.0;
        if (inside) {
            r_geometry.ShapeFunctionsValues(local_shape_functions, local_position);
            particle_weight = 0.0;
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                particle_weight += local_shape_functions[i] * r_geometry[i].FastGetSolutionStepValue(NODAL_COUPLING_WEIGHT);
            }
            particle_weight = std::clamp(particle_weight, MinimumParticleWeight, 1.0);
        }
        result.Particles.push_back({rCandidates[p], particle_weight, inside});

        const double mass = rCandidates[p]->FastGetSolutionStepValue(NODAL_MASS);
        if (Width == 0.0) {
            if (inside) {
                for (IndexType i = 0; i < number_of_nodes; ++i) {
                    projection(i, p) = mass * local_shape_functions[i];
                }
            }
            continue;
        }
        for (IndexType q = 0; q < r_points.size(); ++q) {
            const double distance = norm_2(gauss_positions[q] - r_position) / Width;
            if (distance < 1.0) {
                // Lucy's kernel, Eq. (10). Its common normalization cancels in Eq. (27).
                const double complement = 1.0 - distance;
                const double factor = mass * measures[q] * (1.0 + 3.0 * distance)
                    * complement * complement * complement;
                for (IndexType i = 0; i < number_of_nodes; ++i) {
                    projection(i, p) += factor * r_shape_functions(q, i);
                }
            }
        }
    }

    std::vector<bool> supported(number_of_nodes, false);
    std::vector<Coordinates> displacement_gap(number_of_nodes, ZeroVector(3));
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        double mass_sum = 0.0;
        double absolute_sum = 0.0;
        for (IndexType p = 0; p < count; ++p) {
            mass_sum += projection(i, p);
            absolute_sum += std::abs(projection(i, p));
        }
        if (std::abs(mass_sum) <= 64.0 * std::numeric_limits<double>::epsilon() * absolute_sum) {
            continue;
        }
        supported[i] = true;
        for (IndexType p = 0; p < count; ++p) {
            projection(i, p) /= mass_sum;
            noalias(displacement_gap[i]) += projection(i, p) * DeltaTime
                * rCandidates[p]->FastGetSolutionStepValue(VELOCITY);
        }
        const auto& r_node = r_geometry[i];
        displacement_gap[i] -= r_node.FastGetSolutionStepValue(DISPLACEMENT, 1)
            - r_node.FastGetSolutionStepValue(DISPLACEMENT, 2);
    }

    // Integrate the interpolated gap once per Gauss point (Appendix B, Eq. (38)).
    std::vector<Coordinates> nodal_forces(number_of_nodes, ZeroVector(3));
    for (IndexType q = 0; q < r_points.size(); ++q) {
        Coordinates gap = ZeroVector(3);
        for (IndexType j = 0; j < number_of_nodes; ++j) {
            noalias(gap) += r_shape_functions(q, j) * displacement_gap[j];
        }
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            if (supported[i]) {
                noalias(nodal_forces[i]) += Penalty * measures[q] * r_shape_functions(q, i) * gap;
            }
        }
    }

    result.Force.resize(dimension * number_of_nodes, false);
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        for (IndexType d = 0; d < dimension; ++d) {
            result.Force[dimension * i + d] = nodal_forces[i][d];
        }
        if (supported[i]) {
            for (IndexType p = 0; p < count; ++p) {
                for (IndexType d = 0; d < dimension; ++d) {
                    result.Particles[p].Force[d] -= projection(i, p) * nodal_forces[i][d];
                }
            }
        }
    }
    return result;
}
} // namespace

void ComputeCoarseGrainedVolumeCoupling(
    ModelPart& rFEMModelPart,
    ModelPart& rDEMModelPart,
    const double Width,
    const double Penalty,
    const double DeltaTime,
    const double MinimumParticleWeight)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(rFEMModelPart.IsDistributed() || rDEMModelPart.IsDistributed())
        << "Coarse-grained DEM–FEM coupling requires shared-memory model parts." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(Width) && Width >= 0.0 && std::isfinite(Penalty) && Penalty >= 0.0
        && std::isfinite(DeltaTime) && DeltaTime > 0.0 && MinimumParticleWeight > 0.0 && MinimumParticleWeight <= 1.0)
        << "Expected nonnegative finite width and penalty, positive finite time step, "
        << "and minimum particle weight in (0, 1]." << std::endl;
    KRATOS_ERROR_IF(rFEMModelPart.GetBufferSize() < 3)
        << "Coarse-grained coupling requires a FEM buffer size of at least three." << std::endl;

    KRATOS_ERROR_IF_NOT(rFEMModelPart.HasNodalSolutionStepVariable(DISPLACEMENT)
        && rFEMModelPart.HasNodalSolutionStepVariable(NODAL_COUPLING_WEIGHT)
        && rFEMModelPart.HasNodalSolutionStepVariable(DEMFEM_VOLUME_COUPLING_FORCE))
        << "The FEM model part must register displacement, coupling weight and coupling force." << std::endl;

    for (const auto& r_element : rFEMModelPart.Elements()) {
        KRATOS_ERROR_IF_NOT(dynamic_cast<const VolumeCouplingElement*>(&r_element))
            << "Expected a VolumeCouplingElement at FEM element " << r_element.Id() << std::endl;
    }
    for (const auto& r_element : rDEMModelPart.Elements()) {
        KRATOS_ERROR_IF_NOT(dynamic_cast<const VolumeCouplingParticle*>(&r_element))
            << "Expected a VolumeCouplingParticle at DEM element " << r_element.Id() << std::endl;
    }

    std::vector<Node*> particles;
    particles.reserve(rDEMModelPart.NumberOfNodes());
    for (auto& r_node : rDEMModelPart.Nodes()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(NODAL_MASS, r_node);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VELOCITY, r_node);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(PARTICLE_COUPLING_WEIGHT, r_node);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DEMFEM_VOLUME_COUPLING_FORCE, r_node);
        const double mass = r_node.FastGetSolutionStepValue(NODAL_MASS);
        KRATOS_ERROR_IF_NOT(std::isfinite(mass) && mass >= 0.0)
            << "Invalid mass at DEM node " << r_node.Id() << std::endl;
        if (mass > 0.0 && r_node.IsNot(TO_ERASE)) {
            particles.push_back(&r_node);
        }
    }

    std::vector<ElementContributions> contributions(rFEMModelPart.NumberOfElements());
    if (!particles.empty()) {
        ParticleBins bins(particles.begin(), particles.end());
        const auto elements_begin = rFEMModelPart.ElementsBegin();
        IndexPartition<std::size_t>(contributions.size()).for_each(std::vector<Node*>(particles.size()),
            [&](std::size_t i, std::vector<Node*>& rCandidates) {
                contributions[i] = CalculateElementContributions(*(elements_begin + i), bins, rCandidates,
                    Width, Penalty, DeltaTime, MinimumParticleWeight);
            });
    }

    for (auto& r_node : rFEMModelPart.Nodes()) {
        r_node.FastGetSolutionStepValue(DEMFEM_VOLUME_COUPLING_FORCE).clear();
    }
    for (auto& r_node : rDEMModelPart.Nodes()) {
        r_node.FastGetSolutionStepValue(DEMFEM_VOLUME_COUPLING_FORCE).clear();
        r_node.FastGetSolutionStepValue(PARTICLE_COUPLING_WEIGHT) = 1.0;
    }
    // Assemble in element order for reproducible sums. If a center lies on a shared face,
    // the two conforming elements interpolate the same nodal weight there.
    IndexType index = 0;
    for (auto& r_element : rFEMModelPart.Elements()) {
        auto& r_contribution = contributions[index++];
        const auto dimension = r_element.GetGeometry().WorkingSpaceDimension();
        if (r_contribution.Force.size() > 0) {
            for (IndexType i = 0; i < r_element.GetGeometry().PointsNumber(); ++i) {
                auto& r_force = r_element.GetGeometry()[i].FastGetSolutionStepValue(DEMFEM_VOLUME_COUPLING_FORCE);
                for (IndexType d = 0; d < dimension; ++d) {
                    r_force[d] += r_contribution.Force[dimension * i + d];
                }
            }
        }
        r_element.SetValue(ELEMENTAL_DEMFEM_VOLUME_COUPLING_FORCE, std::move(r_contribution.Force));
        for (const auto& r_particle : r_contribution.Particles) {
            r_particle.pNode->FastGetSolutionStepValue(DEMFEM_VOLUME_COUPLING_FORCE) += r_particle.Force;
            if (r_particle.IsInside) {
                r_particle.pNode->FastGetSolutionStepValue(PARTICLE_COUPLING_WEIGHT) = r_particle.Weight;
            }
        }
    }
    KRATOS_CATCH("")
}
} // namespace Kratos
