//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Uxue Chasco

#pragma once

// System includes

// External includes

// Project includes
#include "geometries/geometry.h"
#include "includes/node.h"
#include "includes/model_part.h"
#include "includes/default_interface.h"
#include "includes/global_pointer_variables.h"
#include "modified_shape_functions/modified_shape_functions.h"
#include "../../FluidDynamicsApplication/custom_utilities/fluid_auxiliary_utilities.h"

// Application includes
#include "hydraulic_fluid_auxiliary_utilities.h"

namespace Kratos
{
///@addtogroup FluidDynamicsHydraulicsApplication
///@{

///@name Kratos classes
///@{

class KRATOS_API(FLUID_DYNAMICS_HYDRAULICS_APPLICATION) HydraulicFluidAuxiliaryUtilities
{
public:
    ///@name Type Definitions
    ///@{

    using SizeType = std::size_t;

    using IndexType = std::size_t;

    using NodeType = Node;

    using GeometryType = Geometry<NodeType>;

    using PointsArrayType = typename GeometryType::PointsArrayType;

    using ModifiedShapeFunctionsFactoryType = std::function<ModifiedShapeFunctions::UniquePointer(const GeometryType::Pointer, const Vector&)>;

    ///@}
    ///@name Static Operations
    ///@{
    /**
     * @brief This functions calculates the wetted perimeter of a given condition in order to apply the
     * corresponding inlet boundary condition.
     * @param rModelPart Inlet Model Part
     * @param rSkinFlag Flag that marks the conditions to be included in the calculation
     * @param rDistanceVariable Reference to the variable containing the distance
     * @param IsHistorical True if the distance is in the historical database, false otherwise
     * @return Wetted perimeter
     */
    static double CalculateWettedPetimeter(
        ModelPart &rModelPart,
        const Flags &rSkinFlag,
        const Variable<double> &rDistanceVariable,
        const bool IsHistorical);
    ///@}
    ///@{
    /**
     * @brief Measure the free-surface width of a vertical planar inlet section.
     * @details Sums the zero-distance segments on triangular skin conditions.
     * In 2D (line conditions) each free-surface crossing counts as a unit width (per unit thickness).
     * Edges on the free surface are counted from the negative (water) side.
     * @param rModelPart Inlet model part
     * @param rSkinFlag Flag selecting the skin conditions
     * @param rDistanceVariable Signed distance to the horizontal water surface
     * @param IsHistorical Whether to read historical nodal distances
     * @return Total free-surface width, summed over owned conditions
     */
    static double CalculateFreeSurfaceWidth(
        ModelPart& rModelPart,
        const Flags& rSkinFlag,
        const Variable<double>& rDistanceVariable,
        const bool IsHistorical);

    /**
     * @brief This functions calculates the wetted area of a given condition in order to apply the
     * corresponding inlet boundary condition.
     * @param rModelPart Inlet Model Part
     * @param rSkinFlag Flag that marks the conditions to be included in the calculation
     * @param rDistanceVariable Reference to the variable containing the distance
     * @param IsHistorical True if the distance is in the historical database, false otherwise
     * @return Wetted area (wetted length per unit thickness in 2D)
     */
    static double CalculateWettedArea(
        ModelPart &rModelPart,
        const Flags &rSkinFlag,
        const Variable<double> &rDistanceVariable,
        const bool IsHistorical);

    /**
     * @brief Calculates initial water depth guess by taking the average between the maximum and minimum coordinates.
     *@param rModelPart Inlet Model Part
     * @return Initial water depth guess
     */
    static double InitialWaterDepth(ModelPart &rModelPart);

    /**
     * @brief
     * Assign the inlet velocity to the inlet nodes with negative distance (water) and fix it.
     * Nodes with positive distance (air) get a fixed zero velocity.
     * @param  rModelPart Inlet Model Part
     * @param  InletVelocity the velocity value to be assigned to wet nodes.
     * @param  rDistancesVariable Variable name of the inlet distance.
     */
    static void SetInletVelocity(ModelPart &rModelPart, double InletVelocity, const Variable<double> &rDistanceVariable);

    /**
     * @brief Submerged inlet check: relaxes the inlet free surface towards the free surface of the domain.
     * @details For each inlet condition cut by the inlet free surface (rDistanceVariable, non-historical), averages over its nodes
     * DISTANCE_GRADIENT (historical) projected on the inflow direction (-INLET_NORMAL, which must be computed).
     * The mean over the cut conditions (negative if the free surface rises downstream) is added to rDistanceVariable in all
     * inlet nodes, multiplied by DeltaTime and an empirical relaxation velocity of 1 m/s (numerical parameter, not a physical
     * characteristic velocity). Nothing is changed if no inlet condition is cut by the inlet free surface.
     * @param rInletModelPart Inlet model part
     * @param rDistanceVariable Non-historical variable with the inlet free surface (level set)
     * @param DeltaTime Time step
     * @return Mean free surface slope, or NaN if no inlet condition is cut by the inlet free surface
     */
    static double SubmergedInletCheck(
        ModelPart& rInletModelPart,
        const Variable<double>& rDistanceVariable,
        const double DeltaTime);

    /**
     * @brief Free the inlet velocity in the nodes belonging to inlet model part.
     * @param  rModelPart Inlet Model Part
     */
    static void FreeInlet(ModelPart& rModelPart);

    /**
     * @brief  Set the free surface (DISTANCE) in the rModelPart equal to the water depth corresponding to Froude 1
     * @param  rModelPart Inlet Model Part
     * @param  rSkinFlag Flag that marks the conditions to be included in the calculation
     * @param  rDistancesVariable Variable name of the inlet distance.
     */
    static void SetInletFreeSurface(ModelPart &rModelPart, const Flags &rSkinFlag, const Variable<double> &rDistanceVariable);

    /**
     * @brief  Artificial viscosity is calculated. The purpose of adding this artificial viscosity is to avoid non-physical spikes in velocities.
     * @param  rModelPart Fluid Model Part
     * @param  DynamicViscosityMax It is a threshold value to prevent adding excessive artificial numerical viscosity and thereby losing the real physics.
     */
    static void CalculateNonIntersectedElementsArtificialViscosity(
        ModelPart &rModelPart,
        double DynamicViscosityMax);

    /**
     * @brief  When there is inflow on a boundary considered as an outlet, this function retains only the tangential component, preventing inflows that cause instabilities.
     * @param  rModelPart Fluid Model Part
     * @param  rVariable it is possible to use the variable VELOCITY_FRACTIONAL or VELOCITY
     * @param  rVariableNormal it is possible to use an auxiliar normal such as INLET_NORMAL
     */
    static void ApplyOutletInflowLimiter(ModelPart &rModelPart,
    const Variable<array_1d<double,3>>& rVariable,
    const Variable<array_1d<double, 3>>& rVariableNormal);

    /**
     * @brief  Imposes the nodal hydrostatic EXTERNAL_PRESSURE on the outlet nodes.
     * Wet nodes (DISTANCE < 0) get p_ext = Gravity * DENSITY * min(ImposedLevel - vertical coordinate, -DISTANCE), i.e. the
     * local water depth limited by the imposed level. The rest of the nodes (dry or above the imposed level) get p_ext = 0.
     * The vertical direction is Y in 2D and Z in 3D.
     * @param  rModelPart Outlet model part
     * @param  ImposedLevel Vertical coordinate of the imposed free surface
     * @param  Gravity Gravity acceleration
     * @return Number of dry nodes below the imposed level (non-zero while the water has not reached the imposed level)
     */
    static std::size_t ImposeOutletPressure(
        ModelPart &rModelPart,
        const double ImposedLevel,
        const double Gravity);

    ///@}

    private :

    struct EdgeDataContainer
    {
        NodeType::Pointer pNodeI = nullptr;
        NodeType::Pointer pNodeJ = nullptr;
        SizeType NumberOfRepetitions = 0;
    };

}; // namespace Kratos
}
