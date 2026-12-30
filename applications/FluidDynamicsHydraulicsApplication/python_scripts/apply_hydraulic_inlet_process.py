from math import sqrt
import KratosMultiphysics
import KratosMultiphysics.FluidDynamicsHydraulicsApplication as KratosFluidHydraulics
import KratosMultiphysics.FluidDynamicsApplication as KratosFluidDynamics
from KratosMultiphysics.read_csv_table_utility import ReadCsvTableUtility
import KratosMultiphysics.kratos_utilities as KratosUtils

class ApplyHydraulicInletProcess(KratosMultiphysics.Process):
    """
    Class to compute hydraulic inlet profile
    """
    def __init__(self, Model, settings):
        KratosMultiphysics.Process.__init__(self)

        # Set default settings
        # Note the trick to allow scalar, function and table values of the inlet discharge
        default_settings = self.GetDefaultParameters()
        self.has_discharge = settings.Has("value")
        if self.has_discharge:
            if settings["value"].IsString():
                default_settings["value"].SetString("0.0")
            elif settings["value"].IsDouble():
                default_settings["value"].SetDouble(0.0)
        for name in ("water_depth", "velocity"):
            if settings.Has(name) and settings[name].IsNumber():
                default_settings[name].SetDouble(0.0)

        self.interval = KratosMultiphysics.IntervalUtility(settings)
        settings.ValidateAndAssignDefaults(default_settings)

        # Get the inlet model part , the inlet free surface (water depth) variable name and user tolerances.
        self.inlet_model_part = Model[settings["inlet_model_part_name"].GetString()]

        # Get and check domain size. H1: The vertical direction is assumed Y in 2D and Z in 3D.
        # In 2D the inlet is a (vertical) line: discharge is per unit thickness and the wetted area is the wetted length. TODO: We need to add inclined inlets in 2D and 3D, where the wetted area is the wetted cross section and the discharge is the volumetric flow rate.
        self.domain_size = self.inlet_model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE]
        if self.domain_size not in [2,3]:
            raise ValueError(f"Wrong 'DOMAIN_SIZE' value {self.domain_size} in ProcessInfo container.")
        if self.domain_size == 2:
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                f"2D hydraulic inlet '{self.inlet_model_part.FullName()}': only valid for channels with rectangular cross sections. "
                "The discharge is per unit width. Use a 3D model for other cross sections.")

        # User defined water depth and velocity
        self.imposed_water_depth = None if settings["water_depth"].IsNull() else settings["water_depth"].GetDouble()
        self.imposed_velocity = None if settings["velocity"].IsNull() else settings["velocity"].GetDouble()
        self.inlet_bottom_z = min([self._VerticalCoordinate(node) for node in self.inlet_model_part.Nodes])

        # Flow regime at the inlet and accepted input data:
        # HYDRAULIC BOUNDARY CONDITIONS
        # - subcritical: discharge only (critical water depth) or discharge + water depth.
        # - supercritical: discharge + water depth or water depth + velocity.
        self.regime = settings["regime"].GetString()
        given_data = (self.has_discharge, self.imposed_water_depth is not None, self.imposed_velocity is not None)
        if self.regime == "subcritical":
            if given_data not in [(True, False, False), (True, True, False)]:
                raise Exception("Subcritical hydraulic inlet: provide the discharge ('value'), optionally with the 'water_depth'.")
        elif self.regime == "supercritical":
            if given_data not in [(True, True, False), (False, True, True)]:
                raise Exception("Supercritical hydraulic inlet: provide the 'water_depth' and either the discharge ('value') or the 'velocity'.")
        else:
            raise Exception(f"Unknown hydraulic inlet 'regime' '{self.regime}'. Available options are 'subcritical' and 'supercritical'.")

        # Submerged inlet (subcritical only): the inlet free surface follows the free surface of the domain in order to capture the backwater effect under subcritical conditions.
        self.check_submerged = self.regime == "subcritical" and settings["check_submerged"].GetBool()
        if self.regime == "subcritical" and self.imposed_water_depth is not None:
            if self.check_submerged:
                KratosMultiphysics.Logger.PrintInfo("::[ApplyHydraulicInletProcess]::",
                    f"Subcritical inlet '{self.inlet_model_part.FullName()}': discharge and water depth imposed. The imposed water depth "
                    "is used as the inlet level while the downstream water level is lower (e.g. initially dry domain); "
                    "afterwards the inlet follows the downstream level.")
            else:
                KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                    f"Subcritical inlet '{self.inlet_model_part.FullName()}': discharge and water depth imposed with 'check_submerged' "
                    "disabled. The inlet level is kept fixed: waves coming from downstream will be reflected at the inlet.")
        self.inlet_is_submerged = False
        # The inlet is active (imposing values) only within its interval
        self.step_is_active = False
        self.distance_is_fixed = False
        # Consistency warnings are printed only when their state changes
        self.froude_warning_active = False

        # Velocity components of the inlet nodes already fixed by other processes (e.g. walls) and their values.
        # They are kept as they are. Detected at each step.
        self.inlet_prefixed_components = []

        variable_name =settings["water_depth_variable"].GetString()
        self.water_depth_variable = KratosMultiphysics.KratosGlobals.GetVariable(variable_name)
        self.critical_depth_tolerance = settings["critical_depth_tolerance"].GetDouble()
        self.water_depth_tolerance = settings["water_depth_tolerance"].GetDouble()
        self.maximum_iterations = settings["maximum_iterations"].GetDouble()
        self.gravity = settings["gravity"].GetDouble()

        # Set the input vale type data
        self.discharge_value_is_constant= False
        self.discharge_value_is_function = False
        self.discharge_value_is_table = False

        if not self.has_discharge:
            pass  # Computed at each step from the imposed water depth and velocity
        elif settings["value"].IsNumber():
            self.discharge_value_is_constant = True
            self.inlet_discharge = settings["value"].GetDouble()
        elif settings["value"].IsString():
            self.discharge_value_is_function = True
            self.function_string = settings["value"].GetString()
            self.aux_function = KratosMultiphysics.GenericFunctionUtility(self.function_string)
        else:
            self.discharge_value_is_table = True

            self.table = ReadCsvTableUtility(settings["value"]).Read(self.inlet_model_part)

        # Set INLET flag to all nodes and conditions belonging to inlet model part.
        for node in self.inlet_model_part.Nodes:
            node.Set(KratosMultiphysics.INLET, True)
        for condition in self.inlet_model_part.Conditions:
            condition.Set(KratosMultiphysics.INLET, True)

    @staticmethod
    def GetDefaultParameters():
        default_settings = KratosMultiphysics.Parameters("""
        {
            "inlet_model_part_name" : "",
            "value":{},
            "regime": "subcritical",
            "water_depth": null,
            "velocity": null,
            "check_submerged": false,
            "interval"        : [0.0,"End"],
            "water_depth_variable": "AUX_DISTANCE",
            "water_depth_tolerance":1e-8,
            "critical_depth_tolerance":1e-8,
            "maximum_iterations":100,
            "gravity"      : 9.81
        }
        """)
        return default_settings

    def ExecuteBeforeSolutionLoop(self):
        # Note that this is not required at all but we do it just in case any other class needs the inlet distance and velocity
        self.ExecuteInitializeSolutionStep()
        # Release the inlet fixity so that the first step only detects the velocity fixed by other processes
        self.ExecuteFinalizeSolutionStep()

    def ExecuteInitializeSolutionStep(self):

        # Outside the interval the inlet does nothing: no imposed values and no fixity of its own
        current_time = self.inlet_model_part.ProcessInfo[KratosMultiphysics.TIME]
        self.step_is_active = self.interval.IsInInterval(current_time)
        if not self.step_is_active:
            if self.distance_is_fixed:
                # The velocity was already released at the end of the last active step
                KratosMultiphysics.VariableUtils().ApplyFixity(KratosMultiphysics.DISTANCE, False, self.inlet_model_part.Nodes)
                self.distance_is_fixed = False
            return

        # For each time step obtain the corresponding inlet discharge value according to the external data type; table, function or value.
        if self.discharge_value_is_function:
            if self.aux_function.DependsOnSpace() == False:  # depends on time only
                self.inlet_discharge = self.aux_function.CallFunction(0.0, 0.0, 0.0, current_time, 0.0, 0.0, 0.0)
            else:  # Only time-dependent hydrograms are implemented.
                err_msg = "There is no space-dependent function implemented "
                raise ValueError(err_msg)
        elif self.discharge_value_is_table:
            self.inlet_discharge = self.table.GetValue(current_time)

        # Inlet normal, needed to compute the free surface slope at the inlet and to impose the inlet velocity
        KratosMultiphysics.NormalCalculationUtils().CalculateOnSimplexNonHistorical(
             self.inlet_model_part, self.domain_size, KratosFluidDynamics.INLET_NORMAL)

        if self.imposed_water_depth is not None:
            # User-defined water depth: the free surface is placed at the given height above the inlet bottom.
            free_surface_z = self.inlet_bottom_z + self.imposed_water_depth
            self._SetInletFreeSurfaceLevel(free_surface_z)
        elif self.domain_size == 2:
            # 2D (vertical inlet, discharge per unit thickness q): closed-form critical water depth h_c = (q^2/g)^(1/3)
            free_surface_z = self.inlet_bottom_z + (self.inlet_discharge**2 / self.gravity)**(1.0 / 3.0)
            self._SetInletFreeSurfaceLevel(free_surface_z)
        else:
            # Determine the critical water depth based on the given inlet discharge value and the shape of the inlet model part. It is an iterative process based on the bisection method.

            # Define an interval within which the critical water depth belongs.
            water_depth_a = min([self._VerticalCoordinate(node) for node in self.inlet_model_part.Nodes])
            water_depth_b = max([self._VerticalCoordinate(node) for node in self.inlet_model_part.Nodes])
            # The froude number for supercritical(small water depth) flows has a big value while for subcritical(High water depth) flows the froude number is small less than one.
            froude_number_a = 100000
            froude_number_c = 0.0

            #  Bisection method.
            iter_count = 0
            while (abs(froude_number_c - 1) > self.critical_depth_tolerance) and iter_count < self.maximum_iterations:
                water_depth_c = 0.5*(water_depth_a+water_depth_b)
                froude_number_c = self.CalculateFroudeNumber(water_depth_c)
                if (froude_number_c-1)*(froude_number_a-1)<0:
                    water_depth_b=water_depth_c
                else:
                    water_depth_a=water_depth_c
                    froude_number_a = froude_number_c
                iter_count +=1
            if iter_count == self.maximum_iterations:
                KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                    f"Inlet '{self.inlet_model_part.FullName()}': maximum iterations for calculating the critical water depth have been exceeded.")
            free_surface_z = water_depth_c

        # Supercritical inlet defined by water depth and velocity
        if self.imposed_velocity is not None:
            self.inlet_discharge = self.imposed_velocity * self.wetted_area

        if self.check_submerged:
            self._CheckSubmergedInlet(free_surface_z)
        # The critical water depth (discharge only) is consistent with the subcritical regime by construction
        if self.imposed_water_depth is not None:
            self._CheckFroudeNumber()

        KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.SetInletFreeSurface(self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable)
        self.distance_is_fixed = True

        # Obtain the corresponding velocity according to the wetted area and the inlet discharge value.
        inlet_velocity = self.inlet_discharge/self.wetted_area

        # Assing the inlet velocity to inlet nodes and fix it. The velocity components already fixed by other processes. No-slip and slip bc keep their value and fixity.
        self._StorePrefixedComponents()
        KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.SetInletVelocity(
            self.inlet_model_part, inlet_velocity, self.water_depth_variable)
        self._RestorePrefixedComponents()


        # Dry nodes of cut conditions and no-slip wall nodes have zero velocity, so the nodal field underestimates the discharge. Scale the velocity so that the integrated water discharge equals the prescribed one. The prefixed components are restored afterwards (the discharge is exact if they are zero, as in walls).
        self._CorrectInletVelocity()
        self._RestorePrefixedComponents()
        # Discharge actually imposed, used to warn if a later process overwrites the inlet velocity
        self.imposed_discharge = self._CalculateInletDischarge()

    def ExecuteFinalizeSolutionStep(self):
        # Here we free all of the nodes in the inlet
        if self.step_is_active:
            self._CheckImposedDischarge()
            # Velocity components fixed by other processes must not be released by the inlet
            KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.FreeInlet(
                self.inlet_model_part)
            for node, component, _ in self.inlet_prefixed_components:
                node.Fix(component)
        self.step_is_active = False

    def CalculateFroudeNumber(self, water_depth):
        #The Froude number is computed, and this value will be included into the objective function for the bisection method.
        # Assing the inlet free surface and calculate the wetted area and free-surface width
        self._SetInletFreeSurfaceLevel(water_depth)
        self.free_surface_width = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateFreeSurfaceWidth(
            self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable, False)

        # Calculate froude number.
        froude_number = self.inlet_discharge/self.wetted_area /(sqrt(self.gravity * self.wetted_area / self.free_surface_width))
        return froude_number

    def _CheckSubmergedInlet(self, free_surface_z):
        # Raise the inlet level to the domain free surface if higher, then relax it towards a horizontal free surface.
        for node in self.inlet_model_part.Nodes:
            domain_distance = node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            if domain_distance < node.GetValue(self.water_depth_variable):
                node.SetValue(self.water_depth_variable, domain_distance)
        KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.SetInletFreeSurface(
            self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable)
        self._GetDistanceGradientProcess().Execute()
        if self.inlet_discharge != 0.0:
            delta_time = self.inlet_model_part.ProcessInfo[KratosMultiphysics.DELTA_TIME]
            KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.SubmergedInletCheck(
                self.inlet_model_part, self.water_depth_variable, delta_time)
        self.wetted_area = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedArea(
            self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable, False)

        inlet_levels = [self._VerticalCoordinate(node) - node.GetValue(self.water_depth_variable) for node in self.inlet_model_part.Nodes]
        level = sum(inlet_levels) / len(inlet_levels)
        is_submerged = level > free_surface_z + self.water_depth_tolerance
        if is_submerged != self.inlet_is_submerged:
            state = f"submerged (inlet level {level})" if is_submerged else "not submerged"
            KratosMultiphysics.Logger.PrintInfo("::[ApplyHydraulicInletProcess]::", f"Inlet '{self.inlet_model_part.FullName()}' is {state}.")
        self.inlet_is_submerged = is_submerged

    def _GetDistanceGradientProcess(self):
        if not hasattr(self, "_distance_gradient_process"):
            self._distance_gradient_process = KratosMultiphysics.ComputeNodalGradientProcess(
                self.inlet_model_part.GetRootModelPart(),
                KratosMultiphysics.DISTANCE,
                KratosMultiphysics.DISTANCE_GRADIENT,
                KratosMultiphysics.NODAL_AREA)
        return self._distance_gradient_process

    def _CheckFroudeNumber(self):
        # Warn if the Froude number at the inlet level does not match the requested regime
        width = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateFreeSurfaceWidth(
            self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable, False)
        if width <= 0.0 or self.wetted_area <= 0.0:
            return  # No free surface across the inlet (fully submerged or dry)
        froude_number = self.inlet_discharge / self.wetted_area / sqrt(self.gravity * self.wetted_area / width)
        is_inconsistent = froude_number > 1.0 if self.regime == "subcritical" else froude_number < 1.0
        if is_inconsistent and not self.froude_warning_active:
            if self.regime == "subcritical":
                message = (f"Subcritical inlet '{self.inlet_model_part.FullName()}': Froude number {froude_number} > 1 for the imposed "
                    "discharge and water depth, i.e. the imposed depth is below the critical one. "
                    "Increase the water depth or use the 'supercritical' regime.")
            else:
                message = (f"Supercritical inlet '{self.inlet_model_part.FullName()}': Froude number {froude_number} < 1 for the imposed "
                    "data, i.e. the imposed depth is above the critical one. "
                    "Reduce the water depth, increase the velocity, or use the 'subcritical' regime.")
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::", message)
        self.froude_warning_active = is_inconsistent

    def _SetInletFreeSurfaceLevel(self, free_surface_z):
        # Set the inlet water depth variable for a horizontal free surface at free_surface_z and compute the wetted area
        for node in self.inlet_model_part.Nodes:
            aux_distance = self._VerticalCoordinate(node) - free_surface_z
            if abs(aux_distance) < self.water_depth_tolerance:
                aux_distance = self.water_depth_tolerance if aux_distance > 0.0 else - self.water_depth_tolerance
            node.SetValue(self.water_depth_variable, aux_distance)
        self.wetted_area = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedArea(
            self.inlet_model_part, KratosMultiphysics.INLET, self.water_depth_variable, False)

    def _VerticalCoordinate(self, node):
        return node.Y if self.domain_size == 2 else node.Z

    @staticmethod
    def _VelocityComponents():
        return (KratosMultiphysics.VELOCITY_X, KratosMultiphysics.VELOCITY_Y, KratosMultiphysics.VELOCITY_Z)

    def _StorePrefixedComponents(self):
        self.inlet_prefixed_components = [(node, component, node.GetSolutionStepValue(component))
            for node in self.inlet_model_part.Nodes for component in self._VelocityComponents() if node.IsFixed(component)]

    def _RestorePrefixedComponents(self):
        for node, component, value in self.inlet_prefixed_components:
            node.SetSolutionStepValue(component, value)

    def _CalculateInletDischarge(self):
        # Water discharge entering through the inlet, integrated over the wet part of the inlet conditions.
        # Warning Ux:The conditions must have their parent element assigned (NEIGHBOUR_ELEMENTS), as done by the fluid solvers.
        return -KratosFluidDynamics.FluidAuxiliaryUtilities.CalculateFlowRateNegativeSkin(
            self.inlet_model_part, KratosMultiphysics.INLET)

    def _CorrectInletVelocity(self):
        # The discharge is linear in the nodal velocity: a single scaling recovers the prescribed one. Zero velocities remain zero.
        if self.inlet_discharge == 0.0:
            return
        computed_discharge = self._CalculateInletDischarge()
        if computed_discharge <= 1.0e-12 * abs(self.inlet_discharge):
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                f"Inlet '{self.inlet_model_part.FullName()}': the nodal velocity carries no discharge ({computed_discharge}). "
                "No wet node can carry the inlet velocity (e.g. water depth below the first element row). Velocity is not corrected.")
            return
        factor = self.inlet_discharge / computed_discharge
        if factor > 2.0:
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                f"Inlet '{self.inlet_model_part.FullName()}': velocity correction factor is {factor}. "
                "The mesh is probably too coarse for the inlet water depth.")
        for node in self.inlet_model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, factor * node.GetSolutionStepValue(KratosMultiphysics.VELOCITY))

    def _CheckImposedDischarge(self):
        # A process placed after the inlet in the list may overwrite the inlet velocity (e.g. a no-slip wall),
        # which changes the imposed discharge.
        current_discharge = self._CalculateInletDischarge()
        tolerance = 1.0e-8 * max(abs(self.imposed_discharge), 1.0e-12)
        if abs(current_discharge - self.imposed_discharge) > tolerance:
            KratosMultiphysics.Logger.PrintWarning("::[ApplyHydraulicInletProcess]::",
                f"Inlet velocity in '{self.inlet_model_part.FullName()}' was modified after the inlet process: imposed discharge "
                f"{self.imposed_discharge}, current discharge {current_discharge}.")
