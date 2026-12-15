// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include "includes/model_part.h"
#include "processes/process.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{
/// Project a (v . grad b) onto nodes by mass lumping after Gauss-point evaluation.
/// All three input fields are historical. The result and area are non-historical.
class ComputeNodalScalarTimesVectorDotGradientProcess final : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComputeNodalScalarTimesVectorDotGradientProcess);

    ComputeNodalScalarTimesVectorDotGradientProcess(
        ModelPart& rModelPart,
        const Variable<double>& rScalar,
        const Variable<array_1d<double, 3>>& rVector,
        const Variable<double>& rGradientScalar,
        const Variable<double>& rOutput,
        const Variable<double>& rArea)
        : mrModelPart(rModelPart), mrScalar(rScalar), mrVector(rVector),
          mrGradientScalar(rGradientScalar), mrOutput(rOutput), mrArea(rArea)
    {
    }

    int Check() override
    {
        const int dim = mrModelPart.GetProcessInfo()[DOMAIN_SIZE];
        KRATOS_ERROR_IF(dim != 2 && dim != 3) << "Expected DOMAIN_SIZE 2 or 3." << std::endl;
        KRATOS_ERROR_IF(mrOutput.Key() == mrArea.Key() || mrOutput.IsComponent() || mrArea.IsComponent())
            << "Expected distinct scalar output and area variables." << std::endl;
        const auto& r_variables = mrModelPart.GetNodalSolutionStepVariablesList();
        KRATOS_ERROR_IF_NOT(r_variables.Has(mrScalar)) << "Missing historical " << mrScalar.Name() << std::endl;
        KRATOS_ERROR_IF_NOT(r_variables.Has(mrVector)) << "Missing historical " << mrVector.Name() << std::endl;
        KRATOS_ERROR_IF_NOT(r_variables.Has(mrGradientScalar)) << "Missing historical " << mrGradientScalar.Name() << std::endl;
        return 0;
    }

    void Execute() override
    {
        KRATOS_TRY
        Check();
        block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
            rNode.SetValue(mrOutput, 0.0);
            rNode.SetValue(mrArea, 0.0);
        });

        auto& r_comm = mrModelPart.GetCommunicator();
        const std::size_t dim = mrModelPart.GetProcessInfo()[DOMAIN_SIZE];
        block_for_each(r_comm.LocalMesh().Elements(), LocalData{}, [&](Element& rElement, LocalData& rData) {
            AddElementContributions(rElement, dim, rData);
        });

        // Normalize only after collecting contributions from all neighboring partitions.
        r_comm.AssembleNonHistoricalData(mrOutput);
        r_comm.AssembleNonHistoricalData(mrArea);
        block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
            const double area = rNode.GetValue(mrArea);
            if (area > 0.0) {
                rNode.GetValue(mrOutput) /= area;
            }
        });
        KRATOS_CATCH("")
    }

    std::string Info() const override
    {
        return "ComputeNodalScalarTimesVectorDotGradientProcess";
    }

private:
    ModelPart& mrModelPart;
    const Variable<double>& mrScalar;
    const Variable<array_1d<double, 3>>& mrVector;
    const Variable<double>& mrGradientScalar;
    const Variable<double>& mrOutput;
    const Variable<double>& mrArea;

    struct LocalData
    {
        Geometry<Node>::ShapeFunctionsGradientsType Gradients;
        Vector DetJ;
        Vector Contributions;
        Vector Areas;
    };

    void AddElementContributions(Element& rElement, std::size_t Dim, LocalData& rData) const
    {
        auto& r_geometry = rElement.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != Dim || r_geometry.LocalSpaceDimension() != Dim)
            << "Expected a volume element, got element " << rElement.Id() << std::endl;
        // Match the quadrature of the topology optimization elements.
        constexpr auto method = GeometryData::IntegrationMethod::GI_GAUSS_2;
        const auto& r_points = r_geometry.IntegrationPoints(method);
        const auto& r_N = r_geometry.ShapeFunctionsValues(method);
        r_geometry.ShapeFunctionsIntegrationPointsGradients(rData.Gradients, rData.DetJ, method);
        const std::size_t n = r_geometry.PointsNumber();
        rData.Contributions.resize(n, false);
        rData.Areas.resize(n, false);
        rData.Contributions.clear();
        rData.Areas.clear();

        for (std::size_t g = 0; g < r_points.size(); ++g) {
            KRATOS_ERROR_IF(rData.DetJ[g] <= 0.0) << "Non-positive Jacobian in element " << rElement.Id() << std::endl;
            const auto& r_DN_DX = rData.Gradients[g];
            double scalar = 0.0;
            array_1d<double, 3> vector = ZeroVector(3);
            array_1d<double, 3> gradient = ZeroVector(3);
            for (std::size_t a = 0; a < n; ++a) {
                const double value = r_geometry[a].FastGetSolutionStepValue(mrScalar);
                const auto& r_vector = r_geometry[a].FastGetSolutionStepValue(mrVector);
                const double field = r_geometry[a].FastGetSolutionStepValue(mrGradientScalar);
                scalar += r_N(g,a) * value;
                for (std::size_t d = 0; d < Dim; ++d) {
                    vector[d] += r_N(g,a) * r_vector[d];
                    gradient[d] += r_DN_DX(a,d) * field;
                }
            }
            const double product = scalar * inner_prod(vector, gradient);
            const double weight = rData.DetJ[g] * r_points[g].Weight();
            for (std::size_t a = 0; a < n; ++a) {
                const double nodal_weight = weight * r_N(g,a);
                rData.Contributions[a] += nodal_weight * product;
                rData.Areas[a] += nodal_weight;
            }
        }
        for (std::size_t a = 0; a < n; ++a) {
            AtomicAdd(r_geometry[a].GetValue(mrOutput), rData.Contributions[a]);
            AtomicAdd(r_geometry[a].GetValue(mrArea), rData.Areas[a]);
        }
    }
};
} // namespace Kratos
