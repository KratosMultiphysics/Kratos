// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include "includes/model_part.h"
#include <array>
#include <tuple>
#include <vector>

namespace Kratos {
/// Materialize air-side scalar Gap-SBM entities in an auxiliary model part.
class KRATOS_API(CONVECTION_DIFFUSION_APPLICATION) LaplacianGapGeometryUtility
{
public:
    using Id = ModelPart::IndexType;
    using Point = std::array<double, 2>;
    using Triangle = std::tuple<Id, std::array<Point, 3>>;
    using Segment = std::tuple<Id, Id, Point, Point>;
    static void Create(ModelPart& rPhase, ModelPart& rComputing, const Matrix& rContour,
                       Properties::Pointer pConditionProperties, double Tolerance);
    static void CreateGeneral(ModelPart& rPatch, ModelPart& rComputing,
                              const std::vector<Id>& rBulkIds, const std::vector<Triangle>& rTriangles,
                              const std::vector<Segment>& rSegments, Properties::Pointer pProperties);
};
}
