import KratosMultiphysics as KM
from KratosMultiphysics.CoSimulationApplication.base_classes.co_simulation_coupled_solver import CoSimulationCoupledSolver
from KratosMultiphysics.CoSimulationApplication.coupling_operations.compute_dem_momentum import ComputeDemMomentum


def Create(settings, models, solver_name):
    return DemFemVolumeCoupledSolver(settings, models, solver_name)


class DemFemVolumeCoupledSolver(CoSimulationCoupledSolver):
    def Initialize(self):
        settings = self.settings["coarse_graining"]
        self.use_coarse_graining = bool(settings.keys())
        if self.use_coarse_graining:
            settings.ValidateAndAssignDefaults(KM.Parameters('''{
                "fem_solver": "structure",
                "dem_solver": "dem",
                "fem_model_part_name": "",
                "dem_model_part_name": "",
                "width": 0.0,
                "penalty": 0.0,
                "minimum_particle_weight": 0.01,
                "layer_weights": {}
            }'''))
            if self.settings["coupling_operations"].keys() or any(
                entry["input_data_list"].size() or entry["output_data_list"].size()
                for entry in self.settings["coupling_sequence"].values()
            ):
                raise ValueError("Coarse graining computes both transfers directly. Use empty coupling_operations "
                                 "and empty input/output data lists in the coupling sequence.")
            fem_solver = self.solver_wrappers[settings["fem_solver"].GetString()]
            dem_solver = self.solver_wrappers[settings["dem_solver"].GetString()]
            fem_solver.RequireDisplacementHistoryForCoupling()

        super().Initialize()
        if self.use_coarse_graining:
            from KratosMultiphysics import DEMFEMVolumeCouplingApplication as VCA
            self.fem_model_part = fem_solver.model[settings["fem_model_part_name"].GetString()]
            self.dem_model_part = dem_solver.model[settings["dem_model_part_name"].GetString()]
            self.cg_width = settings["width"].GetDouble()
            self.cg_penalty = settings["penalty"].GetDouble()
            self.minimum_particle_weight = settings["minimum_particle_weight"].GetDouble()
            self.compute_coupling = VCA.ComputeCoarseGrainedVolumeCoupling
            weights = {name: value.GetDouble() for name, value in settings["layer_weights"].items()}
            if any(not 0.0 <= weight <= 1.0 for weight in weights.values()):
                raise ValueError("The layer weights must be in [0, 1].")
            VCA.DEMFEMVolumeCouplingUtilities().SetNodalCouplingWeightsFromLayers(
                self.fem_model_part.GetRootModelPart(), weights)

    def SolveSolutionStep(self):
        if self.use_coarse_graining:
            # Step 0 contains the predictor. Compare displacements at accepted steps 1 and 2.
            process_info = self.fem_model_part.ProcessInfo
            dt = process_info.GetPreviousTimeStepInfo()[KM.DELTA_TIME]
            if dt == 0.0:
                dt = process_info[KM.DELTA_TIME]
            self.compute_coupling(self.fem_model_part, self.dem_model_part, self.cg_width,
                                  self.cg_penalty, dt, self.minimum_particle_weight)
        else:
            self._ApplyMappedCoupling()

        for solver in self.solver_wrappers.values():
            solver.SolveSolutionStep()
        return True

    def _ApplyMappedCoupling(self):
        for operation in self.coupling_operations_dict.values():
            operation.InitializeCouplingIteration()
            if isinstance(operation, ComputeDemMomentum) and "structure" in self.solver_wrappers:
                self._SynchronizeInputData("structure")

        for solver_name in self.solver_wrappers:
            self._SynchronizeOutputData(solver_name)

        for operation in self.coupling_operations_dict.values():
            operation.FinalizeCouplingIteration()

    @classmethod
    def _GetDefaultParameters(cls):
        defaults = KM.Parameters('{"coarse_graining": {}}')
        defaults.AddMissingParameters(super()._GetDefaultParameters())
        return defaults
