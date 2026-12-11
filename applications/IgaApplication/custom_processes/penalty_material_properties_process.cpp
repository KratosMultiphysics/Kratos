#include "penalty_material_properties_process.h"
#include <limits>

namespace Kratos
{

PenaltyMaterialPropertiesProcess::PenaltyMaterialPropertiesProcess(
    ModelPart& rModelPart)
    : mrModelPart(rModelPart)
{
}

void PenaltyMaterialPropertiesProcess::ExecuteInitialize()
{
    KRATOS_ERROR_IF(mrModelPart.NumberOfConditions() == 0)
        << "Penalty coupling model part has no conditions.";

    auto& r_root = mrModelPart.GetRootModelPart();

    const auto& r_geometry =
        mrModelPart.ConditionsBegin()->GetGeometry();

    KRATOS_ERROR_IF(r_geometry.NumberOfGeometryParts() < 2)
        << "Expected two geometry parts in coupling condition.";

    const auto master_id =
        r_geometry.GetGeometryPart(0)
            .GetGeometryParent(0)
            .pGetGeometryPart(std::numeric_limits<IndexType>::max())->Id();

    const auto slave_id =
        r_geometry.GetGeometryPart(1)
            .GetGeometryParent(0)
            .pGetGeometryPart(std::numeric_limits<IndexType>::max())->Id();

    Properties::Pointer p_master;
    Properties::Pointer p_slave;

    for (auto& r_element : r_root.Elements())
    {
        const auto surface_id =
            r_element.GetGeometry()
                .GetGeometryParent(0)
                .pGetGeometryPart(std::numeric_limits<IndexType>::max())->Id();

        if (surface_id == master_id && !p_master)
            p_master = r_element.pGetProperties();

        if (surface_id == slave_id && !p_slave)
            p_slave = r_element.pGetProperties();

        if (p_master && p_slave)
            break;
    }

    KRATOS_ERROR_IF_NOT(p_master)
        << "Master patch properties not found.";

    KRATOS_ERROR_IF_NOT(p_slave)
        << "Slave patch properties not found.";

    auto p_coupling_properties =
        mrModelPart.ConditionsBegin()->pGetProperties();

    KRATOS_ERROR_IF(p_coupling_properties->NumberOfSubProperties() != 0)
        << "Coupling properties already contain subproperties.";

    p_coupling_properties->AddSubProperties(p_master);

    if (p_master != p_slave)
        p_coupling_properties->AddSubProperties(p_slave);
}

} // namespace Kratos
