#include "custom_processes/compute_volume_process.h"


namespace Kratos
{

void ComputeVolumeProcess::Execute()
{
    KRATOS_TRY

    typedef Geometry<Node>::CoordinatesArrayType CoordinatesArrayType;

    auto& rGeoms = mrThisModelPart.Geometries();
    auto& rNodes = mrThisModelPart.Nodes();
    const SizeType number_of_nodes = rNodes.size();
    
    SizeType domain_size = mrThisModelPart.GetProcessInfo()[DOMAIN_SIZE];

    VectorType counter(number_of_nodes); counter.clear();

    for (auto& r_node : rNodes){
        r_node.SetValue(VOLUME, 0.0);
        r_node.SetValue(INTEGRATION_WEIGHT, 0.0);
        r_node.SetValue(BOUNDARY_NORMAL_AREA, ZeroVector(domain_size));
    }

    double volume_integration_weight = 0.0; 

    for (auto& r_geom : rGeoms){
        
        double volume = r_geom.DomainSize();
        int number_of_points = r_geom.PointsNumber();

        ComputeVolumeUtilities::CalculateBoundaryNetNormal(r_geom);
        
        double volume_aux = volume / number_of_points;
        volume_integration_weight += volume; 
        for (auto& node : r_geom.Points()){
            node.GetValue(INTEGRATION_WEIGHT) += volume_aux;
        }
    }

    ComputeVolumeUtilities::CheckBoundaryNetNormal(rNodes);
    volume_integration_weight /= number_of_nodes;

    for (auto& r_node : rNodes){
        r_node.GetValue(VOLUME) = volume_integration_weight;
    }

    KRATOS_CATCH("")
}

void ComputeVolumeProcess::ExecuteInitialize(){
    this->Execute();
}

}
