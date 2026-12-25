#pragma once

#include "includes/define.h"

namespace Kratos
{
class ModelPart;

/// Assemble the FEM and DEM penalty forces using Cheng et al. (2023), Eqs. (27)–(32).
/// The FEM model part defines the coupling elements. Its buffer stores both accepted displacements.
KRATOS_API(DEMFEM_VOLUME_COUPLING_APPLICATION) void ComputeCoarseGrainedVolumeCoupling(
    ModelPart& rFEMModelPart,
    ModelPart& rDEMModelPart,
    double Width,
    double Penalty,
    double DeltaTime,
    double MinimumParticleWeight);
} // namespace Kratos
