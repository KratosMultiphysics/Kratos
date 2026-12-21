import KratosMultiphysics
import KratosMultiphysics.FluidDynamicsHydraulicsApplication as KratosFluidHydraulics
import KratosMultiphysics.FluidDynamicsApplication as KratosFluidDynamics
from KratosMultiphysics.read_csv_table_utility import ReadCsvTableUtility

class ApplyHydraulicOutletProcess(KratosMultiphysics.Process):
    """
    Hydraulic outlet: imposes the EXTERNAL_PRESSURE of the outlet according to the flow regime.
    - subcritical: nodal hydrostatic pressure of the local water depth limited by the imposed water depth (downstream control).
      While the water is below the imposed level, the pressure follows the water.
    - supercritical: free outflow. Zero pressure until the outlet discharge matches the inlet one, then the pressure of the previous step.
    """
    def __init__(self, Model, settings):
        KratosMultiphysics.Process.__init__(self)

        # Set default settings
        # Note the trick to allow scalar, function and table values of the water depth
        default_settings = self.GetDefaultParameters()
        if settings.Has("water_depth"):
            default_settings.RemoveValue("water_depth")
            default_settings.AddValue("water_depth", settings["water_depth"])

        settings.ValidateAndAssignDefaults(default_settings)

        self.outlet_model_part = Model[settings["outlet_model_part_name"].GetString()]

        # Get and check domain size. The vertical direction is Y in 2D and Z in 3D.
        self.domain_size = self.outlet_model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE]
        if self.domain_size not in [2,3]:
            raise ValueError(f"Wrong 'DOMAIN_SIZE' value {self.domain_size} in ProcessInfo container.")

        # Flow regime at the outlet and accepted input data:
        # - 1. Subcritical: water depth (constant, function or table)
        # - 2. Supercritical: no data until the uniform state is reached, then the pressure of the previous step is imposed.
        self.regime = settings["regime"].GetString()
        has_water_depth = not settings["water_depth"].IsNull()
        if self.regime == "subcritical":
            if not has_water_depth:
                raise Exception("Subcritical hydraulic outlet: provide the 'water_depth'.")
        elif self.regime == "supercritical":
            if has_water_depth:
                raise Exception("Supercritical hydraulic outlet: the 'water_depth' is not used, remove it.")
        else:
            raise Exception(f"Unknown hydraulic outlet 'regime' '{self.regime}'. Available options are 'subcritical' and 'supercritical'.")

        self.continuity_tolerance = settings["continuity_tolerance"].GetDouble()
        self.gravity = settings["gravity"].GetDouble()
        self.inflow_detection = settings["inflow_detection"].GetBool()

        # Set the input value type of the water depth
        self.water_depth_is_function = False
        self.water_depth_is_table = False
        if self.regime == "subcritical":
            if settings["water_depth"].IsNumber():
                self.water_depth = settings["water_depth"].GetDouble()
            elif settings["water_depth"].IsString():
                self.water_depth_is_function = True
                self.aux_function = KratosMultiphysics.GenericFunctionUtility(settings["water_depth"].GetString())
                if self.aux_function.DependsOnSpace():
                    raise ValueError("Hydraulic outlet: only time-dependent 'water_depth' functions are implemented.")
            else:
                self.water_depth_is_table = True
                self.table = ReadCsvTableUtility(settings["water_depth"]).Read(self.outlet_model_part)

        # The water depth is measured from the lowest point of the outlet
        self.outlet_bottom = min([self._VerticalCoordinate(node) for node in self.outlet_model_part.Nodes])

        # The filling warning is printed only when its state changes
        self.outlet_is_filling = False

        # Set OUTLET flag to all nodes and conditions belonging to the outlet model part.
        for node in self.outlet_model_part.Nodes:
            node.Set(KratosMultiphysics.OUTLET, True)
        for condition in self.outlet_model_part.Conditions:
            condition.Set(KratosMultiphysics.OUTLET, True)

    @staticmethod
    def GetDefaultParameters():
        default_settings = KratosMultiphysics.Parameters("""
        {
            "outlet_model_part_name" : "",
            "regime"                 : "subcritical",
            "water_depth"            : null,
            "continuity_tolerance"   : 0.01,
            "gravity"                : 9.81,
            "inflow_detection"       : true
        }
        """)
        return default_settings

    def ExecuteBeforeSolutionLoop(self):
        self.ExecuteInitializeSolutionStep()

    def ExecuteInitializeSolutionStep(self):
        # The outlet is always active
        current_time = self.outlet_model_part.ProcessInfo[KratosMultiphysics.TIME]
        if self.regime == "subcritical":
            self._ImposeSubcriticalPressure(current_time)
        else:
            self._ImposeSupercriticalPressure()

    def ExecuteFinalizeSolutionStep(self):
        if self.inflow_detection:
            KratosMultiphysics.NormalCalculationUtils().CalculateOnSimplexNonHistorical(
                self.outlet_model_part, self.domain_size, KratosFluidDynamics.OUTLET_NORMAL)
            KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.ApplyOutletInflowLimiter(
                self.outlet_model_part, KratosMultiphysics.VELOCITY, KratosFluidDynamics.OUTLET_NORMAL)
            # The fractional velocity only exists with the fractional solver
            if self.outlet_model_part.HasNodalSolutionStepVariable(KratosFluidDynamics.FRACTIONAL_VELOCITY):
                KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.ApplyOutletInflowLimiter(
                    self.outlet_model_part, KratosFluidDynamics.FRACTIONAL_VELOCITY, KratosFluidDynamics.OUTLET_NORMAL)

    def _ImposeSubcriticalPressure(self, current_time):
        # Imposed water depth for the current time
        if self.water_depth_is_function:
            self.water_depth = self.aux_function.CallFunction(0.0, 0.0, 0.0, current_time, 0.0, 0.0, 0.0)
        elif self.water_depth_is_table:
            self.water_depth = self.table.GetValue(current_time)
        imposed_level = self.outlet_bottom + self.water_depth

        # Nodal hydrostatic pressure of the local water depth, limited by the imposed level
        dry_nodes_below_level = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.ImposeOutletPressure(
            self.outlet_model_part, imposed_level, self.gravity)

        # Dry nodes below the imposed level: the water has not reached it yet. The domain is still filling.
        is_filling = dry_nodes_below_level > 0
        if is_filling and not self.outlet_is_filling:
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicOutletProcess]::",
                f"Outlet '{self.outlet_model_part.FullName()}': the water is below the imposed level ({imposed_level}), "
                "the domain is still filling. The outlet pressure follows the water level.")
        elif not is_filling and self.outlet_is_filling:
            KratosMultiphysics.Logger.PrintInfo("::[ApplyHydraulicOutletProcess]::",
                f"Outlet '{self.outlet_model_part.FullName()}' reached the imposed level ({imposed_level}).")
        self.outlet_is_filling = is_filling

    def _ImposeSupercriticalPressure(self):
        # Free outflow: zero pressure until the water discharge leaving the domain matches the one entering through all the inlets, then the pressure of the previous step.

        inlet_discharge = -KratosFluidDynamics.FluidAuxiliaryUtilities.CalculateFlowRateNegativeSkin(
            self.outlet_model_part.GetRootModelPart(), KratosMultiphysics.INLET)
        outlet_discharge = KratosFluidDynamics.FluidAuxiliaryUtilities.CalculateFlowRateNegativeSkin(
            self.outlet_model_part, KratosMultiphysics.OUTLET)
        if abs(outlet_discharge - inlet_discharge) > self.continuity_tolerance * abs(inlet_discharge):
            KratosMultiphysics.VariableUtils().SetVariable(KratosMultiphysics.EXTERNAL_PRESSURE, 0.0, self.outlet_model_part.Nodes)
        else:
            for node in self.outlet_model_part.Nodes:
                node.SetSolutionStepValue(KratosMultiphysics.EXTERNAL_PRESSURE, node.GetSolutionStepValue(KratosMultiphysics.PRESSURE, 1))

    def _VerticalCoordinate(self, node):
        return node.Y if self.domain_size == 2 else node.Z
