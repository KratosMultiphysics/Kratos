// BSD License, Kratos default license: kratos/license.txt
#pragma once
#include <array>
#include <tuple>
#include <vector>
#include "includes/model_part.h"

namespace Kratos {
/// Build the one-phase convection integration domain and its upwind seams.
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) ConvectionPredictorGapUtility
{
public:
    using Triangle = std::array<std::array<double, 2>, 3>;
    using Endpoints = std::array<std::array<double, 2>, 2>;
    using TriangleRecord = std::tuple<ModelPart::IndexType, Triangle>;
    using ConditionRecord = std::tuple<ModelPart::IndexType, ModelPart::IndexType, Endpoints>;
    static void Create(ModelPart& rPhase, ModelPart& rComputing, const Matrix& rContour, double Tolerance);
    static Element::Pointer CreateTriangle(ModelPart::IndexType Id, Element& rParent,
        const std::array<std::array<double, 2>, 3>& rVertices);
    static Condition::Pointer CreateCondition(ModelPart& rDestination, ModelPart::IndexType Id,
        Element& rFirst, Element* pSecond, const std::array<std::array<double, 2>, 2>& rEndpoints);
    static void CreateTriangles(ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
        const std::vector<TriangleRecord>& rTriangles);
    static void CreateConditions(ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
        const std::vector<ConditionRecord>& rConditions);
};
}
