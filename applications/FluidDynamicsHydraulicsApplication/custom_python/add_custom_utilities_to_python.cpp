//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//


// System includes

// External includes

// Project includes
#include "includes/define.h"
#include "custom_python/add_custom_utilities_to_python.h"
#include "custom_utilities/hydraulic_fluid_auxiliary_utilities.h"

namespace Kratos::Python {

void AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;
    py::class_<HydraulicFluidAuxiliaryUtilities>(m, "HydraulicFluidAuxiliaryUtilities")
        .def_static("CalculateWettedPetimeter", [](ModelPart &rModelPart, const Flags &rSkinFlag, const Variable<double> &rDistanceVariable, const bool IsHistorical)
                    { return HydraulicFluidAuxiliaryUtilities::CalculateWettedPetimeter(rModelPart, rSkinFlag, rDistanceVariable, IsHistorical); })
        .def_static("CalculateWettedArea", [](ModelPart &rModelPart, const Flags &rSkinFlag, const Variable<double> &rDistanceVariable, const bool IsHistorical)
                    { return HydraulicFluidAuxiliaryUtilities::CalculateWettedArea(rModelPart, rSkinFlag, rDistanceVariable, IsHistorical); })
        .def_static("CalculateFreeSurfaceWidth", &HydraulicFluidAuxiliaryUtilities::CalculateFreeSurfaceWidth,
                    py::arg("model_part"), py::arg("skin_flag"), py::arg("distance_variable"), py::arg("is_historical"),
                    "Calculate the total free-surface width of a vertical triangular inlet skin.")
        .def_static("InitialWaterDepth", [](ModelPart &rModelPart)
                    { return HydraulicFluidAuxiliaryUtilities::InitialWaterDepth(rModelPart); })
        .def_static("SetInletVelocity", [](ModelPart &rModelPart, double InletVelocity, const Variable<double> &rDistanceVariable)
                    { return HydraulicFluidAuxiliaryUtilities::SetInletVelocity(rModelPart, InletVelocity, rDistanceVariable); })
        .def_static("SubmergedInletCheck", &HydraulicFluidAuxiliaryUtilities::SubmergedInletCheck,
                    py::arg("inlet_model_part"), py::arg("distance_variable"), py::arg("delta_time"),
                    "Relax the inlet free surface towards the free surface of the domain (submerged inlet).")
        .def_static("FreeInlet", [](ModelPart &rModelPart)
                    { return HydraulicFluidAuxiliaryUtilities::FreeInlet(rModelPart); })
        .def_static("SetInletFreeSurface", [](ModelPart &rModelPart, const Flags &rSkinFlag, const Variable<double> &rDistanceVariable)
                    { return HydraulicFluidAuxiliaryUtilities::SetInletFreeSurface(rModelPart, rSkinFlag, rDistanceVariable); })
        .def_static("CalculateNonIntersectedElementsArtificialViscosity", [](ModelPart &rModelPart, double WaterDynamicViscosityMax)
                    { return HydraulicFluidAuxiliaryUtilities::CalculateNonIntersectedElementsArtificialViscosity(rModelPart, WaterDynamicViscosityMax); })
        .def_static("ApplyOutletInflowLimiter", [](ModelPart &rModelPart, Variable<array_1d<double, 3>> &rVariable, Variable<array_1d<double, 3>> &rVariableNormal)
                    { return HydraulicFluidAuxiliaryUtilities::ApplyOutletInflowLimiter(rModelPart, rVariable, rVariableNormal); })
        .def_static("ImposeOutletPressure", [](ModelPart &rModelPart, const double ImposedLevel, const double Gravity)
                    { return HydraulicFluidAuxiliaryUtilities::ImposeOutletPressure(rModelPart, ImposedLevel, Gravity); });
}

} // namespace Kratos::Python