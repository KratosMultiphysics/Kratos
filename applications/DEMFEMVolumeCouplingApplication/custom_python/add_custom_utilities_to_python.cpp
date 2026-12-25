/*
 * Author: Miguel Angel Celigueta
 *
 *  maceli@cimne.upc.edu
 */

#include "custom_python/add_custom_utilities_to_python.h"
#include "includes/model_part.h"
#include "includes/kratos_parameters.h"
#include "custom_utilities/coarse_grained_volume_coupling.h"
#include "custom_utilities/utility_functions.h"
#include <pybind11/stl.h>   

namespace Kratos {

    namespace Python {

        using namespace pybind11;

        void  AddCustomUtilitiesToPython(pybind11::module& m) {

            m.def("ComputeCoarseGrainedVolumeCoupling", &ComputeCoarseGrainedVolumeCoupling,
                arg("fem_model_part"), arg("dem_model_part"), arg("width"), arg("penalty"),
                arg("delta_time"), arg("minimum_particle_weight") = 0.01,
                call_guard<gil_scoped_release>(),
                "Assemble FEM penalty loads and their opposite DEM forces using a Lucy kernel. "
                "Width zero uses the local shape-function projection.");

            class_<DEMFEMVolumeCouplingUtilities> (m, "DEMFEMVolumeCouplingUtilities")
                .def(init<>())
                .def("SetNodalCouplingWeightsOnFEMLinearly", &DEMFEMVolumeCouplingUtilities::SetNodalCouplingWeightsOnFEMLinearly)
                .def("SetNodalCouplingWeightsFromLayers", &DEMFEMVolumeCouplingUtilities::SetNodalCouplingWeightsFromLayers, arg("model_part"), arg("layer_weights"))
                .def("CalculateDisplacementDifference", &DEMFEMVolumeCouplingUtilities::CalculateDisplacementDifference)
                .def("AssignPointLoads", &DEMFEMVolumeCouplingUtilities::AssignPointLoads)
                .def("CalculateNodalCouplingForces", &DEMFEMVolumeCouplingUtilities::CalculateNodalCouplingForces)
                .def("CalculateNodalDEMCouplingForces", &DEMFEMVolumeCouplingUtilities::CalculateNodalDEMCouplingForces)
                .def("CalculateMomentum", &DEMFEMVolumeCouplingUtilities::CalculateMomentum)
                .def("CalculateDEMForces", &DEMFEMVolumeCouplingUtilities::CalculateDEMForces)
            ;



        }
    }  // namespace Python
} // Namespace Kratos
