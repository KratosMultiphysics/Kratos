import math
import time
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as KratosFluid
import KratosMultiphysics.analysis_stage as analysis_stage
import KratosMultiphysics.FluidDynamicsApplication.python_pool as python_pool
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
import KratosMultiphysics.scipy_conversion_tools as scipy_conversion_tools
import KratosMultiphysics.python_linear_solver_factory as linear_solver_factory

if cfd_utils.USE_CUPY:
    from cupyx.scipy.sparse.linalg import LinearOperator
else:
    import scipy
    from scipy.sparse.linalg import LinearOperator
import scipy.io as spio #TODO remove

xp = None

class JacobiPreconditioner(LinearOperator):
    def __init__(self, A):
        """
        Computes and stores the inverse diagonal of A just once upon initialization.
        """
        self.shape = A.shape
        self.dtype = A.dtype

        # Store the inverse diagonal as a class attribute
        self.inv_diag = 1.0 / A.diagonal()

    def _matvec(self, v):
        """
        Applies the preconditioner to vector v.
        CuPy's solver automatically calls this method.
        """
        return self.inv_diag * v

class VectorizedCFDStage(analysis_stage.AnalysisStage):
    def __init__(self, model, project_parameters):

        # Get configuration from problem data settings
        problem_data = project_parameters["problem_data"]
        precision = problem_data["precision"].GetString() if problem_data.Has("precision") else "float64"
        parallel_type = problem_data["parallel_type"].GetString() if problem_data.Has("parallel_type") else "open_mp"

        # Set the backend environment
        # Note that this imports the modules corresponding to the parallelism (i.e., CuPy, SciPy, ...)
        cfd_utils.configure(parallel_type, precision)
        global xp, USE_CUPY
        xp = cfd_utils.xp
        USE_CUPY = cfd_utils.USE_CUPY

        # Create CFDUtils instance
        self.cfd_utils = cfd_utils.CFDUtils()

        # Get and validate the solving settings
        # Note that these are encapsulated within the customary "solver_settings" block
        settings = project_parameters["solver_settings"]
        settings.RecursivelyValidateAndAssignDefaults(self._GetDefaultSolvingSettings())
      

        # Either retrieve the model part from the model or create a new one
        model_part_name = settings["model_part_name"].GetString()
        if model_part_name == "":
            raise ValueError('Please provide the model part name as the "model_part_name" (string) parameter!')

        if model.HasModelPart(model_part_name):
            self.model_part = model.GetModelPart(model_part_name)
        else:
            self.model_part = model.CreateModelPart(model_part_name)

        # Set the problem dimension
        self.dim = settings["domain_size"].GetInt()
        if self.dim not in (2,3):
            raise ValueError(f"Provided domain size is '{self.dim}'. Only 2 or 3 are supported.")
        self.model_part.ProcessInfo.SetValue(KM.DOMAIN_SIZE, self.dim)

        # Set the number of nodes in elements and conditions
        # Note that only linear simplicial elements are supported (i.e., linear triangle and tetrahedron)
        self.n_in_el = 3 if self.dim == 2 else 4
        self.n_in_cond = 2 if self.dim == 2 else 3

        # Set time integration parameters
        self.dt = settings["time_stepping"]["time_step"].GetDouble()
        self.max_cfl = settings["time_stepping"]["max_cfl_number"].GetDouble()
        self.cfl = self.max_cfl
        self.cfl_number_increase_factor = settings["time_stepping"]["cfl_number_increase_factor"].GetDouble()
        self.cfl_number_decrease_factor = settings["time_stepping"]["cfl_number_decrease_factor"].GetDouble()
        # Maximum number of consecutive rejected attempts (step 1, step 2 or step 3) of a single
        # substep before giving up. Each rejection reduces the CFL, so without a limit a persistently
        # failing solution would shrink the time step indefinitely.
        self.max_consecutive_rejections = 50
        self.max_fourier = settings["time_stepping"]["max_fourier_number"].GetDouble()

        self.time_scheme = settings["time_scheme"].GetString()
        self.startup_time = settings["startup_time"].GetDouble()
        self.startup_time_scheme = settings["startup_time_scheme"].GetString() if self.startup_time > 0.0 else None

        # Set problem solving parameters
        self.velocity_safety_factor = settings["velocity_safety_factor"].GetDouble()
        self.pressure_max_iteration = settings["linear_solver_settings"]["max_iteration"].GetInt()
        self.pressure_tolerance = settings["linear_solver_settings"]["tolerance"].GetDouble()

        # Save materials import settings
        self.material_import_settings = settings["material_import_settings"]

        # Flags to control algorithmic behaviour
        self.first_order_splitting = False #if true a first order scheme (i.e., Chorin projection) is used
        self.deactivate_pressure_stabilization = False #switches on and off the stabilizaiton in the pressure Laplacian problem (step 2)
        self.startup_first_order_splitting = settings["startup_first_order_splitting"].GetBool() if self.startup_time > 0.0 else False

        # Set compressibility parameter
        if settings["weak_compressibility"].GetBool():
            if settings["weak_compressibility_matrix"].GetString() == "lumped":
                self.compressibility = "lumped"
            elif settings["weak_compressibility_matrix"].GetString() == "consistent":
                self.compressibility = "consistent"
            else:
                raise ValueError(f"Provided compressibility is '{self.compressibility}'. It must be either 'lumped' or 'consistent'.")
        else:
            self.compressibility = None

        # Call base analysis stage constructor
        # Note that this must be done at the end (indeed, after creating the model part)
        # Otherwise the model part is not created when calling the _AddVariables()
        # Note that the echo level is taken from problem_data by the base AnalysisStage class
        super().__init__(model,project_parameters)

    def ComputeLumpedMass(self):
        Mscalar = xp.zeros(len(self.model_part.Nodes), dtype=cfd_utils.PRECISION)
        Mel = xp.einsum("e,i->ei", self.elemental_volumes, self.N)
        self.cfd_utils.AssembleVector(self.connectivity, Mel, Mscalar)
        # Returned in nodal (scalar) form: every consumer multiplies it against a (nnodes, dim)
        # field, where the per-component tile below broadcasted the same value dim times.
        return Mscalar

    def ApplyVelocityDirichletConditions(self, vold, v_end_of_step, dt_factor, v):
        v.ravel()[self.fix_vel_indices] = (1-dt_factor)*vold.ravel()[self.fix_vel_indices] + dt_factor*v_end_of_step

    def ApplyVelocitySlipConditions(self, v):
        # Slip normals are pre-normalized once in GetSlipIndices (boundary node order);
        # the zero-normal nodes were detected there and are treated as no-slip.
        n_unit = self.slip_unit_normals
        v_slip = v[self.slip_node_ids]

        # Remove normal velocity component
        v_dot_n = xp.sum(v_slip * n_unit, axis=1)
        v[self.slip_node_ids] -= (v_dot_n[:,None] * n_unit)

        # Set velocity to zero at nodes with zero normal (i.e., treat them as no-slip)
        v[self.slip_zero_normal_indices,:] = 0.0

    def ApplyOutletBackflowCorrection(self, v):
        # Outlet normals are pre-normalized once in GetOutletIndices (boundary node order);
        # the zero-normal nodes were detected there and are treated as no-slip.
        n_unit = self.outlet_normals_onlyoutlet
        v_outlet = v[self.outlet_node_ids]

        # Remove normal velocity component to prevent inflow. Using a value mask (instead
        # of boolean row indexing) avoids GPU gather/scatter overhead and preserves the
        # previous handling of non-finite values.
        v_dot_n = xp.sum(v_outlet * n_unit, axis=1)
        inlet = v_dot_n < 0.0
        zero = v_dot_n.dtype.type(0.0)
        correction = xp.where(inlet[:, None], v_dot_n[:, None] * n_unit, zero)
        v_outlet -= correction
        v[self.outlet_node_ids] = v_outlet

        # Set velocity to zero at nodes with zero normal (i.e., treat them as no-slip)
        v[self.outlet_zero_normal_indices,:] = 0.0

    def ComputeUnitNormalsFromGlobal(self, global_normals, node_ids):
        """Restrict a global nodal normals array to 'node_ids' and normalize once.

        Returns (unit_normals, zero_normal_indices), with the normals in boundary
        node order and the zero-normal node ids in global numbering (for use as
        no-slip nodes). The clipped division 'raw / max(||raw||, 1e-15)' leaves
        zero-normal rows untouched, so downstream code may rely on them staying zero.
        """
        raw = global_normals[node_ids]
        norms = xp.linalg.norm(raw, axis=1)
        zero_normal_indices = node_ids[xp.where(norms < 1e-15)[0]]
        unit_normals = raw / xp.maximum(norms, 1e-15)[:, None]
        return unit_normals, zero_normal_indices

    def ComputeH(self,DN):
        return xp.mean(1.0 / xp.linalg.norm(DN, axis=2), axis=1)

    def ComputeTau(self, h, rho_conv , viscosity, rho, dt):
        """
        Computes the VMS stabilization constants

        Parameters
        ----------
        h : average element size used in the diffusion characteristic time calculation.

        rho_conv : convective operator spectral radius used in the advection characteristic time calculation.

        viscosity : fluid dynamic viscosity

        rho : fluid density

        dt : time step
        """

        c_1 = 4.0
        c_2 = 2.0

        tau_1 = self.tau_1
        tau_2 = self.tau_2

        denom_max = 1.0e-3*rho/dt
        denom = xp.maximum(denom_max, c_2*rho*rho_conv + c_1*viscosity/h**2) #TODO: check if we can reuse Fourier and CFL numbers here
        xp.reciprocal(denom, out=tau_1)
        # NOTE: tau_2 is intentionally disabled: the div-div subscale term is switched off below
        # (see ComputeVelocityResidual) and tau_2 is defined as identically zero by the fill() call.
        # The original definition is kept here, commented, for when the term is re-enabled:
        #   tau_2 = h**2 / (c_1 * tau_1)   (note: with tau_1 = 1/denom this is h**2 * denom / c_1)
        # tau_2[:] = h**2/(c_1 * tau_1)
        tau_2.fill(0.0) ##TODO: if we keep this we shall better remove the related parts

        return tau_1, tau_2

    def ComputeElementalConvectiveOperatorSpectralRadius(self, v, out=None):
        nelem, nnode = self.DN.shape[0], self.DN.shape[1]
        if out is None:
            out = xp.empty(nelem, dtype=cfd_utils.PRECISION)

        if cfd_utils.USE_CUPY:
            cfd_utils._compute_spectral_radius_gpu(v, self.connectivity, self.DN, out)
        else:
            # Get the average velocity at each element
            v_elemental = self.ElemData(v, self.connectivity, out=self.v_el) # shape (num_elements, num_nodes_per_element, dim)
            # The mean is accumulated directly into a persistent scratch, avoiding the
            # (nelem, dim) temporary that the original one-liner allocated on every call.
            v_el_mean = self.v_el_mean_scratch
            self.cfd_utils.ComputeElementalMean(v_elemental, out=v_el_mean)

            advective_proj = self.pool.Get(0,(nelem, nnode)) #self.tmp_n_in_el

            # Calculate the advective projection v · ∇N_i for each node in each element representing the discrete convective operator
            # For linear (P1) elements, shape function gradients are constant inside the element and scale like 1/h (i.e., |∇N_i| ~ 1/h_i)
            # In consequence, this term scales like |v|/h_i
            # Replace einsum('ek, enk -> en') with matmul: (nelem, 1, dim) @ (nelem, dim, nnode) -> (nelem, 1, nnode)
            xp.matmul(self.DN, v_el_mean[:, :, xp.newaxis], out=advective_proj[:, :, xp.newaxis])

            # # Get the convective spectral radius (inverse time scale) as the average of the values in each direction
            # # Note that this is an approximation of the elemental convective operator spectral radius
            # return xp.sum(xp.abs(out), axis=1) / self.n_in_el

            # # Get the convective operator row-sum as an upper bound of its spectral radius (inverse time scale)
            # # Note that using this as an approximation of the spectral radius results in a conservative estimation of the time increment when computing the CFL
            # # On the contrary, when using it in the subscale stabilization factor calculation (tau_1) results in a smaller contribution of the subscales
            # return xp.sum(xp.abs(out), axis=1)

            # Get the convective spectral radius (inverse time scale) as the maximum value in each nodal direction
            # This is equivalent to get the maximum eigenvalue of the elemental convective operator
            # In-place absolute value (No allocation)
            xp.abs(advective_proj, out=advective_proj)

            # Max reduction into a pre-allocated result array
            # result_max = xp.empty(out.shape[0])
            xp.max(advective_proj, axis=1, out=out)
            self.pool.Release(advective_proj)
        return out

    def _PrepareModelPart(self):
        super()._PrepareModelPart()

        # Get fluid properties from materials .json file
        materials_filename = self.material_import_settings["materials_filename"].GetString()
        if materials_filename != "":
            material_settings = KM.Parameters("""{"Parameters": {"materials_filename": ""}} """)
            material_settings["Parameters"]["materials_filename"].SetString(materials_filename)
            KM.ReadMaterialsUtility(material_settings, self.model)
        else:
            raise ValueError('Please provide the name of the .json file containing the materials data as the "materials_filename" (string) parameter within the "material_import_settings" block!')

        # Save material properties from model part property container
        # Note that we are assuming that they are defined in the first property of the model part
        if not self.GetComputingModelPart().HasProperties(1):
            raise Exception("Fluid material properties must be provided in property with Id 1!")
        else:
            # Get DENSITY
            if self.GetComputingModelPart().GetProperties(1).Has(KM.DENSITY):
                self.rho = self.GetComputingModelPart().GetProperties(1).GetValue(KM.DENSITY)
            else:
                raise Exception("DENSITY is not found in fluid properties.")
            
            # Get DYNAMIC_VISCOSITY
            if self.GetComputingModelPart().GetProperties(1).Has(KM.DYNAMIC_VISCOSITY):
                self.dyn_visc = self.GetComputingModelPart().GetProperties(1).GetValue(KM.DYNAMIC_VISCOSITY)
            else:
                raise Exception("DYNAMIC_VISCOSITY is not found in fluid properties.")
            
            # If weak compressibility is considered, get SOUND_VELOCITY
            if self.compressibility is not None:
                if self.GetComputingModelPart().GetProperties(1).Has(KM.SOUND_VELOCITY):
                    sound_velocity = self.GetComputingModelPart().GetProperties(1).GetValue(KM.SOUND_VELOCITY)
                else:
                    raise Exception("Weak compressibility is active but SOUND_VELOCITY is not found in fluid properties.")
                self.bulk_modulus = self.rho * sound_velocity**2

    def _AddVariables(self):
        self.model_part.AddNodalSolutionStepVariable(KM.VELOCITY)
        self.model_part.AddNodalSolutionStepVariable(KM.PRESSURE)
        self.model_part.AddNodalSolutionStepVariable(KM.REACTION)
        self.model_part.AddNodalSolutionStepVariable(KM.REACTION_WATER_PRESSURE)
        self.model_part.AddNodalSolutionStepVariable(KM.NORMAL)
        self.model_part.AddNodalSolutionStepVariable(KM.BODY_FORCE)
        self.model_part.AddNodalSolutionStepVariable(KM.EXTERNAL_PRESSURE)

        self.model_part.SetBufferSize(2)

    def _AddDofs(self):
        dofs_and_reactions_to_add = []
        dofs_and_reactions_to_add.append(["VELOCITY_X", "REACTION_X"])
        dofs_and_reactions_to_add.append(["VELOCITY_Y", "REACTION_Y"])
        dofs_and_reactions_to_add.append(["VELOCITY_Z", "REACTION_Z"])
        dofs_and_reactions_to_add.append(["PRESSURE", "REACTION_WATER_PRESSURE"])
        KM.VariableUtils.AddDofsList(dofs_and_reactions_to_add, self.model_part)

        KM.Logger.PrintInfo(self.__class__.__name__, "Fluid solver DOFs added correctly.")

    def _CreateProcesses(self, parameter_name, initialization_order):
        """Create a list of Processes
        This method is TEMPORARY to not break existing code
        It will be removed in the future
        """
        list_of_processes = super()._CreateProcesses(parameter_name, initialization_order)

        if parameter_name == "processes":
            processes_block_names = ["gravity", "initial_conditions_process_list", "boundary_conditions_process_list", "auxiliar_process_list"]
            if len(list_of_processes) == 0: # Processes are given in the old format (or no processes are specified)
                for process_name in processes_block_names:
                    if self.project_parameters.Has(process_name):
                        info_msg  = "Using the old way to create the processes, this was removed!\n"
                        info_msg += "Refer to \"https://github.com/KratosMultiphysics/Kratos/wiki/Common-"
                        info_msg += "Python-Interface-of-Applications-for-Users#analysisstage-usage\" "
                        info_msg += "for a description of the new format"
                        raise Exception("FluidDynamicsAnalysis: " + info_msg)
            else: # Processes are given in the new format
                for process_name in processes_block_names:
                    if (self.project_parameters.Has(process_name) is True):
                        raise Exception("Mixing of process initialization is not allowed!")
        elif parameter_name == "output_processes":
            if self.project_parameters.Has("output_configuration"):
                info_msg  = "Using the old way to create the gid-output, this was removed!\n"
                info_msg += "Refer to \"https://github.com/KratosMultiphysics/Kratos/wiki/Common-"
                info_msg += "Python-Interface-of-Applications-for-Users#analysisstage-usage\" "
                info_msg += "for a description of the new format"
                raise Exception("FluidDynamicsAnalysis: " + info_msg)
        else:
            raise NameError("wrong parameter name")

        return list_of_processes

    def _GetOrderOfProcessesInitialization(self):
        # The list of processes will contain a list with each individual process already constructed (boundary conditions, initial conditions and gravity)
        # Note 1: gravity is constructed first. Outlet process might need its information.
        # Note 2: initial conditions are constructed before BCs. Otherwise, they may overwrite the BCs information.
        return ["gravity",
                "initial_conditions_process_list",
                "boundary_conditions_process_list",
                "auxiliar_process_list"]

    def _GetSimulationName(self):
        return "Fluid Dynamics Analysis"

    def ElemData(self, v, connectivities, out=None):
        if out is None:
            return xp.take(v, connectivities, axis=0, out=out)
        else:
            if(len(v.shape) == 1): ##getting a scalar
                if out.shape != (connectivities.shape[0], connectivities.shape[1]):
                    raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(connectivities.shape[0], connectivities.shape[1])}")
            else:
                if out.shape != (connectivities.shape[0], connectivities.shape[1], self.dim):
                    raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(connectivities.shape[0], connectivities.shape[1], self.dim)}")
            xp.take(v, connectivities, axis=0, out=out)
            return out

    def _AdvanceTime(self):
        # Get time step and advance in time
        self.time += self.dt # Note that this is the user defined time
        self.model_part.CloneTimeStep(self.time)
        self.model_part.ProcessInfo[KM.STEP] += 1

        return self.time

    def AllocateWorkArrays(self):
        ##arrays to store elemental values
        self.v_el = xp.empty(self.DN.shape, dtype=cfd_utils.PRECISION)
        self.p_el = xp.empty((self.DN.shape[0], self.n_in_el), dtype=cfd_utils.PRECISION)
        self.b_el = xp.empty(self.DN.shape, dtype=cfd_utils.PRECISION)
        self.div_proj_el = xp.empty(self.p_el.shape, dtype=cfd_utils.PRECISION)
        self.conv_proj_el = xp.empty(self.DN.shape, dtype=cfd_utils.PRECISION)
        self.pi_conv = xp.empty((self.nnodes,self.dim), dtype=cfd_utils.PRECISION)
        self.tau_1 = xp.empty(self.DN.shape[0], dtype=cfd_utils.PRECISION)
        self.tau_2 = xp.empty(self.DN.shape[0], dtype=cfd_utils.PRECISION)

        # Persistent scratch for the allocation-free spectral radius and pressure-correction lines
        self.v_el_mean_scratch = xp.empty((self.DN.shape[0], self.dim), dtype=cfd_utils.PRECISION)
        self.corr_scale_n = xp.empty(self.nnodes, dtype=cfd_utils.PRECISION)
        self.corr_scratch = xp.empty((self.nnodes, self.dim), dtype=cfd_utils.PRECISION)

        ## arrays to store boundary values
        # self.v_el_wall = xp.empty((self.connectivity_wall.shape[0], self.n_in_cond, self.dim), dtype=cfd_utils.PRECISION)

        # Arrays for time integration to be allocated according to the current time scheme
        # Note that their size may depend on the time scheme, which might change among time steps
        self.k = None
        self.v_stage = xp.empty((len(self.model_part.Nodes), self.dim), dtype=cfd_utils.PRECISION)
        # Fractional velocity returned by SolveStep1. It must persist beyond the call (SolveStep2 and SolveStep3
        # use it while they hold pool slots), so it cannot live in the pool; it is reused across substeps instead.
        self.vfrac_buf = xp.empty((len(self.model_part.Nodes), self.dim), dtype=cfd_utils.PRECISION)
        # Output of SolveStep3 inside SolveSolutionStep (the substep's new velocity), reused across substeps and steps.
        self.vnew_buf = xp.empty((len(self.model_part.Nodes), self.dim), dtype=cfd_utils.PRECISION)

        #work arrays for intermediate computations
        self.pool = python_pool.BufferPool(
            sizes=[self.DN.shape[0]*self.n_in_el*self.n_in_el, #0 -note that the first one is larger
                   self.DN.shape[0]*self.n_in_el*self.dim, #1
                   self.DN.shape[0]*self.n_in_el*self.dim, #2
            ],
            xp=xp,
            dtype=cfd_utils.PRECISION
        )


        if USE_CUPY:
            ##CLEAN FREE GPU MEMORY POOL just in case

            # 1. Clear the main device memory pool
            xp.get_default_memory_pool().free_all_blocks()

            # 2. Clear the pinned memory pool (CPU memory used for fast transfers)
            xp.get_default_pinned_memory_pool().free_all_blocks()


    def Initialize(self):
        super().Initialize()

        self.model_part.ProcessInfo[KM.STEP] = 0

        vol_geometries = []
        wall_nodes = []
        wall_geometries = []
        outlet_nodes = []
        outlet_geometries = []
        for g in self.model_part.Geometries:
            if (len(g) == self.dim + 1):
                vol_geometries.append(g.Id)
            elif (len(g) == self.dim):
                n_wall_nodes = 0
                n_outlet_nodes = 0
                for node in g:
                    if node.Is(KM.WALL):
                        n_wall_nodes += 1
                        wall_nodes.append(node.Id)
                    elif node.Is(KM.OUTLET):
                        n_outlet_nodes += 1
                        outlet_nodes.append(node.Id)
                if n_wall_nodes == len(g):
                    wall_geometries.append(g.Id)
                elif n_outlet_nodes == len(g):
                    outlet_geometries.append(g.Id)
            else:
                raise Exception (f"Only linear simplicial elements are supported! Geometry with Id {g.Id} has {len(g)} nodes, expected {self.dim} (skin) or {self.dim+1} (volume).")

        self.vol_mp = self.model_part.CreateSubModelPart("fluid_computational_model_part") #TODO: I think we don't really need this. We can simply take the one defined in the json.
        self.vol_mp.AddGeometries(vol_geometries)

        self.wall_mp = self.model_part.CreateSubModelPart("fluid_wall_model_part")
        self.wall_mp.AddNodes(wall_nodes)
        self.wall_mp.AddGeometries(wall_geometries)

        self.outlet_mp = self.model_part.CreateSubModelPart("fluid_outlet_model_part")
        self.outlet_mp.AddNodes(outlet_nodes)
        self.outlet_mp.AddGeometries(outlet_geometries)

        self.nnodes = len(self.model_part.Nodes)

        self.v_adaptor_n = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes,KM.VELOCITY,data_shape=[self.dim],step_index=1)
        self.v_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes,KM.VELOCITY,data_shape=[self.dim],step_index=0)
        self.p_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes,KM.PRESSURE,0)
        self.p_adaptor_n = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.PRESSURE, 1)
        self.b_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.BODY_FORCE, data_shape=[self.dim], step_index=0)
        self.b_adaptor_n = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.BODY_FORCE, data_shape=[self.dim], step_index=1)
        self.normals_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.NORMAL, data_shape=[self.dim], step_index=0)

        self.v_adaptor.CollectData()
        v = self.v_adaptor.data.reshape((len(self.model_part.Nodes),self.dim))
        v = xp.asarray(v, dtype=cfd_utils.PRECISION)

        self.p_adaptor.CollectData()
        p = self.p_adaptor.data
        p = xp.asarray(p, dtype=cfd_utils.PRECISION)

        self.connectivity_adaptor = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(self.vol_mp.Geometries)
        self.connectivity_adaptor.CollectData()
        self.connectivity = self.connectivity_adaptor.data
        self.connectivity -= 1 #have indices to start in 0
        self.connectivity = self.connectivity.astype(np.int64) #############OUCH!!! TODO: this by defaults should be probably int64

        # self.connectivity_adaptor_wall = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(self.wall_mp.Geometries)
        # self.connectivity_adaptor_wall.CollectData()
        # self.connectivity_wall = self.connectivity_adaptor_wall.data
        # self.connectivity_wall -= 1 #have indices to start in 0
        # self.connectivity_wall = self.connectivity_wall.astype(np.int64) #############OUCH!!! TODO: this by defaults should be probably int64

        self.connectivity_adaptor_outlet = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(self.outlet_mp.Geometries)
        self.connectivity_adaptor_outlet.CollectData()
        self.connectivity_outlet = self.connectivity_adaptor_outlet.data
        self.connectivity_outlet -= 1 #have indices to start in 0
        self.connectivity_outlet = self.connectivity_outlet.astype(np.int64) #############OUCH!!! TODO: this by defaults should be probably int64

        # Preallocation of elemental arrays of velocities, pressures and body force
        # self.vec_elemental_data = np.empty((*self.connectivity.shape, v.shape[1]))
        # self.vec_elemental_data_b = np.empty((*self.connectivity.shape, v.shape[1]))
        # self.scalar_elemental_data = np.empty(self.connectivity.shape)

        # Preallocation of local array of shape functions
        self.N = np.ones(self.dim+1)/(self.dim+1)

        # Obtain the shape function derivatives
        geometry_adaptor_DN = KM.TensorAdaptors.GeometriesTensorAdaptor(
            self.vol_mp.Geometries,
            KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.ShapeFunctionDerivatives,
            KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        geometry_adaptor_DN.CollectData()
        self.DN = xp.squeeze(geometry_adaptor_DN.data).copy() #this has shape nel*1*nnodes_in_el*dim - the copy is important as we need to own the data

        # Obtain elemental volumes #TODO: an adaptor should be available for these
        vols = []
        for geom in self.vol_mp.Geometries:
            vols.append(geom.DomainSize())
        self.elemental_volumes = xp.array(vols)

        wall_areas = []
        for geom in self.wall_mp.Geometries:
            wall_areas.append(geom.DomainSize())
        self.wall_areas = xp.array(wall_areas)

        # Compute lumped mass matrix and its inverse
        # Both are stored in nodal scalar form (nnodes,); all uses broadcast over the dim axis.
        self.M=self.ComputeLumpedMass() #TODO: decide if we need to store M
        self.Minv = 1./self.M
        # Constant factor used by the RK stage scaling (ComputeVelocityResidualStep). Pre-eliminating
        # 1/rho here saves a field-sized temporary per stage; values equal the inline product.
        self.Minv_rho = (1.0/self.rho) * self.Minv

        # Allocate the graph of the Laplacian matrix
        self.L, self.L_assembly_indices = self.cfd_utils.AllocateScalarMatrix(self.connectivity)

        # Move stuff to the GPU
        self.DN = xp.asarray(self.DN, dtype=cfd_utils.PRECISION)
        self.N = xp.asarray(self.N, dtype=cfd_utils.PRECISION)
        max_idx = self.connectivity.max()
        if max_idx >= np.iinfo(np.int32).max: #use 32 bit integers for connectivities
            KM.Logger.PrintWarning(self.__class__.__name__, f"Warning: Max index {max_idx} is too large for int32.")

        self.connectivity = xp.asarray(self.connectivity, dtype=xp.int32)
        # self.connectivity_wall = xp.asarray(self.connectivity_wall, dtype=xp.int32)

        # Compute h per every element
        self.h = self.ComputeH(self.DN)

        # Get nodal normals for the slip condition
        # Note that the normals are already computed by the corresponding process Initialize() method (see base class)
        #FIXME: This assumes that the slip wall normals have been already computed elsewhere and stored in NORMAL nodal variable
        self.normals_adaptor.CollectData()
        self.normals = self.normals_adaptor.data.reshape((len(self.model_part.Nodes),self.dim))
        self.normals = xp.asarray(self.normals, dtype=cfd_utils.PRECISION)

        # # Get wall normals for the wall condition
        # # Note that constant normals are assumed within the wall geometries by using a single integration point quadrature (no curved boundaries are considered)
        # self.normals_wall_adaptor = KM.TensorAdaptors.GeometriesTensorAdaptor(
        #     self.wall_mp.Geometries,
        #     KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.Normals,
        #     KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        # self.normals_wall_adaptor.CollectData()
        # n_wall_geom = self.normals_wall_adaptor.data.shape[0]
        # n_wall_int_pts = self.normals_wall_adaptor.data.shape[1]
        # self.normals_wall = self.normals_wall_adaptor.data.reshape((n_wall_geom, n_wall_int_pts, 3))
        # self.normals_wall = xp.asarray(self.normals_wall[:,:,:self.dim], dtype=cfd_utils.PRECISION) # Drop third component in 2D
        # if(self.normals_wall_adaptor.data.shape[1]!=0):
        #     self.normals_wall = xp.squeeze(self.normals_wall, axis=1) # Drop integration point dimension (note that we are using a single integration point, so this is safe)

        # normals_wall_norms = xp.linalg.norm(self.normals_wall, axis=1, keepdims=True)
        # self.unit_normals_wall = self.normals_wall / (normals_wall_norms + 1.0e-12) # avoid division by zero
        
        # Get wall normals for the outlet inflow correction
        # Note that constant normals are assumed within the outlet geometries by using a single integration point quadrature (no curved boundaries are considered)
        self.normals_outlet_adaptor = KM.TensorAdaptors.GeometriesTensorAdaptor(
            self.outlet_mp.Geometries,
            KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.Normals,
            KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        self.normals_outlet_adaptor.CollectData()
        n_outlet_geom = self.normals_outlet_adaptor.data.shape[0]
        n_outlet_int_pts = self.normals_outlet_adaptor.data.shape[1]
        normals_outlet = self.normals_outlet_adaptor.data.reshape((n_outlet_geom, n_outlet_int_pts, 3))
        normals_outlet = xp.asarray(normals_outlet[:,:,:self.dim], dtype=cfd_utils.PRECISION) # Drop third component in 2D

        # Outlet normals stored in GLOBAL node numbering: (nnodes, dim), one row per model-part node,
        # zero on non-outlet nodes, same index convention as self.connectivity_outlet and self.normals.
        # This is a setup-time array only: GetOutletIndices restricts it to self.outlet_normals_onlyoutlet
        # (one row per outlet node, ordered exactly as self.outlet_node_ids) and then releases it.
        self.outlet_normals_global_numbering = xp.zeros((len(self.model_part.Nodes), self.dim), dtype=cfd_utils.PRECISION) # Assembled in global node indices (same convention as self.connectivity_outlet and self.normals)
        # Note that when the model part has no outlet geometries the adaptor data is empty (shape (0,0,0))
        # and the squeeze of the integration point dimension below would not apply, leading to shape errors.
        # In that case the outlet normals are simply left at zero and the assembly is skipped.
        if self.normals_outlet_adaptor.data.shape[0] != 0:
            if self.normals_outlet_adaptor.data.shape[1] != 0:
                normals_outlet = xp.squeeze(normals_outlet, axis=1) # Drop integration point dimension (note that we are using a single integration point, so this is safe)
            outlet_elem_normals = xp.repeat(normals_outlet[:, None, :], self.connectivity_outlet.shape[1], axis=1) # Replicate elemental normal to every local node
            self.cfd_utils.AssembleVector(self.connectivity_outlet, outlet_elem_normals, self.outlet_normals_global_numbering) # Assemble the geometry normals to the nodes
        self.outlet_normals_global_numbering /= (xp.linalg.norm(self.outlet_normals_global_numbering, axis=1, keepdims=True) + 1.0e-12) # Normalize avoiding division by zero

        # Calculate the wall tangential projector (I - n⊗n) to be used in the wall condition
        #I = xp.eye(self.dim, dtype=cfd_utils.PRECISION)
        #self.wall_tangential_projector = I[None, :, :] - (self.unit_normals_wall[:, :, None] * self.unit_normals_wall[:, None, :])

        # Declare boundary condition arrays
        self.fix_vel_indices = None
        self.slip_node_ids = None
        self.slip_unit_normals = None            # normalized slip normals (boundary node order)
        self.slip_zero_normal_indices = None
        self.outlet_node_ids = None
        self.outlet_normals_onlyoutlet = None          # unit outlet normals restricted to the outlet nodes ONLY: (n_outlet_nodes, dim), ordered exactly as self.outlet_node_ids; built once by GetOutletIndices from self.outlet_normals_global_numbering
        self.outlet_zero_normal_indices = None
        self.fix_pres_indices = None

        # Declare boundary conditions masks
        self.csr_data_indices = None
        self.csr_diag_indices = None

        # Compute the Fourier number time step restriction (constant as h, rho and mu are constant in time)
        aux = self.max_fourier * self.rho / self.dyn_visc
        self.dt_fourier = np.min(aux * self.h**2)

        # Declare auxiliary flags for solution loop handling
        self.is_startup = None # Indicates if current substep is startup
        self.is_startup_old = True # Indicates if previous substep was startup (assume previous step is always startup for the restart case)

        # Pressure preconditioner variables
        self.preconditioner = None # Pressure problem preconditioner
        self.update_precond = None # Flag to indicate if the preconditioner needs to be updated
        self.construct_precond = None # Flag to indicate if the preconditioner needs to be constructed

        #FIXME: remove after developing
        self.step_1_total_time = 0.0
        self.step_2_total_time = 0.0
        self.step_3_total_time = 0.0
        self.init_time = time.perf_counter()

        self.AllocateWorkArrays()

        #self.outfile = open("refres.res", "w") #please do not remove this, it is used for testing purposes



    def Finalize(self):
        super().Finalize()

        self._FinalizePressureLinearSolver()

        total_time = time.perf_counter()-self.init_time
        print(f"\n\nSimulation total time: {total_time}")
        print(f"Step 1 total time: {self.step_1_total_time} ({round(100.0 * self.step_1_total_time / total_time)}%)")
        print(f"Step 2 total time: {self.step_2_total_time} ({round(100.0 * self.step_2_total_time / total_time)}%)")
        print(f"Step 3 total time: {self.step_3_total_time} ({round(100.0 * self.step_3_total_time / total_time)}%)")

    def GetComputingModelPart(self):
        """This function provides a unified way to access the computing model part from outside the stage.
        It can be overriden in derived classes. By default, it returns the solver computing model part.
        """
        return self.model_part

    def ComputeVelocityProjection(self, v_elemental, out=None):
        if out is None:
            raise ValueError("Output array must be provided to store the pressure projection values!")
        if out.shape != (self.nnodes,self.dim):
            raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,)}")
        pi_conv = out

        if cfd_utils.USE_CUPY:
            a_grad = self.pool.Get(1, v_elemental.shape)
            cfd_utils._apply_velocity_gradient_and_convective_operator_gpu(
                self.DN, v_elemental, a_grad)
            pi_conv.fill(0.0)
            cfd_utils._apply_velocity_projection_gpu(
                a_grad, self.cfd_utils.GetElementalMassMatrix(self.dim),
                self.elemental_volumes, self.connectivity, pi_conv)
            self.pool.Release(a_grad)
            pi_conv *= self.Minv[:, None]
        else:
            # Solve (w,pi) = (w,a·∇u)
            # Compute convective contribution at integration points (w,a·∇u)

            grad_v_elemental = self.cfd_utils.ComputeElementalGradient(self.DN, v_elemental, out=self.pool.Get(0,(self.DN.shape[0], self.dim, self.dim))) # Calculate the velocity gradient at each element (assumed constant within the element)
            a_grad_elemental = self.cfd_utils.ComputeElementalConvectiveOperator(v_elemental, grad_v_elemental, out=self.pool.Get(1,self.DN.shape)) # Calculate the convective operator at each node
            self.pool.Release(grad_v_elemental)

            convective = self.cfd_utils.ComputeConvectiveContribution(a_grad_elemental, out=self.pool.Get(2,self.DN.shape)) # Calculate the elemental convective contributions (note that density should be applied outside)
            self.pool.Release(a_grad_elemental)

            convective *= self.elemental_volumes[:, None, None] # Apply Jacobian determinant to the entire residual

            # Do the nodal assembly of the projection elemental contributions
            pi_conv.fill(0.0)
            self.cfd_utils.AssembleVector(self.connectivity, convective, pi_conv)
            self.pool.Release(convective)

            # Solve with the lumped mass matrix to get the nodal values of the projection
            pi_conv *= self.Minv[:, None]   # broadcast over the dim axis (same values as the tiled Minv)

        # Return the projection as a nodal data array (nnodes*dim)
        return pi_conv.reshape((self.nnodes, self.dim))

    def ComputeDivergenceProjection(self, v_elemental, out=None):
        if out is None:
            raise ValueError("Output array must be provided to store the pressure projection values!")
        if out.shape != (self.nnodes,):
            raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,)}")
        pi_div = out

        if cfd_utils.USE_CUPY:
            pi_div.fill(0.0)
            cfd_utils._apply_divergence_projection_gpu(
                self.DN, v_elemental, self.N, self.elemental_volumes,
                self.connectivity, pi_div)
            pi_div *= self.Minv
        else:
            # Solve (q,pi) = (q,∇·v)
            # Calculate the divergence term at the elemental level
            aux_scalar = self.cfd_utils.ComputeElementwiseNodalDivergence(self.N, self.DN, v_elemental, out=self.pool.Get(1,self.p_el.shape)) # shape (num_elements, num_nodes_per_element)
            aux_scalar *= self.elemental_volumes[:,xp.newaxis]

            # Do the nodal assembly of the projection elemental contributions
            pi_div.fill(0.0) # = xp.zeros((self.nnodes), dtype=cfd_utils.PRECISION) #TODO: can we allocate this once and reuse it?
            self.cfd_utils.AssembleVector(self.connectivity, aux_scalar, pi_div)
            self.pool.Release(aux_scalar)

            # Solve with the lumped mass matrix to get the nodal values of the projection
            pi_div *= self.Minv               # Minv is nodal now, no strided extraction needed
        return pi_div

    def ComputePressureProjection(self, p_elemental, out=None):
        if out is None:
            raise ValueError("Output array must be provided to store the pressure projection values!")
        if out.shape != (self.nnodes,self.dim):
            raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,self.dim)}")
        pi_press = out

        if cfd_utils.USE_CUPY:
            # Fused NDN + volume scaling + assembly writes directly into pi_press
            # without allocating/acquiring the pi_press_el element tensor.
            pi_press.fill(0.0)
            cfd_utils._apply_pressure_projection_gpu(
                self.N, self.DN, p_elemental, self.elemental_volumes,
                self.connectivity, pi_press)
        else:
            # Solve (w,pi) = (w,∇p)
            # Calculate the elemental pressure gradient projection contributions
            pi_press_el = self.cfd_utils.ComputeNDN(self.N, self.DN, p_elemental, out=self.pool.Get(0,self.DN.shape)) # shape (num_elements, num_nodes_per_element, dim)
            pi_press_el *= self.elemental_volumes[:,xp.newaxis,xp.newaxis]

            # Do the nodal assembly of the projection elemental contributions
            pi_press.fill(0.0)
            self.cfd_utils.AssembleVector(self.connectivity, pi_press_el, pi_press)
            self.pool.Release(pi_press_el)

        # Solve with the lumped mass matrix to get the nodal values of the projection
        pi_press *= self.Minv[:, None]    # broadcast over the dim axis (same values as the tiled Minv)

        # Return the projection values as a nodal data array (nnodes*dim)
        return pi_press.reshape((self.nnodes, self.dim))

    def GetFixityIndices(self):
        # Obtain fixity
        # Note that we only compute this once assuming the fixity to not change in time
        if self.fix_vel_indices is None or self.fix_pres_indices is None:
            # Get fixity nodal data
            dofs_list = [KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z, KM.PRESSURE] if self.dim == 3 else [KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE]
            fixity_adaptor = KM.TensorAdaptors.FixityTensorAdaptor(self.model_part.Nodes, dofs_list)
            fixity_adaptor.CollectData()

            # Create a flat array with the DOFs indices from the fixity data
            n_nodes = fixity_adaptor.data.shape[0]
            p_eq_indices = xp.arange(n_nodes)
            v_eq_indices = xp.arange(n_nodes)[:, xp.newaxis] * self.dim + xp.arange(self.dim)

            # Mask where the pressure and velocity is fixed
            p_fixity_mask = fixity_adaptor.data[:,-1].ravel() == True
            v_fixity_mask = fixity_adaptor.data[:,:-1].ravel() == True

            # Apply the fixity masks to the DOF equation indices
            self.fix_pres_indices = xp.asarray(p_eq_indices[p_fixity_mask], dtype=np.int32)
            self.fix_vel_indices = xp.asarray(v_eq_indices.ravel()[v_fixity_mask], dtype=np.int32)

    def GetSlipIndices(self):
        # Check if slip indices have been computed
        # Note that we only compute this once assuming the slip to not change in time
        if self.slip_node_ids is None:
            self.slip_node_ids = self.GetNodeIndicesFromFlag(KM.SLIP)
            # Normalize the slip normals once (geometry is constant in time). The values match the
            # previous per-step renormalization of raw normals copies exactly. The full-size raw
            # nodal normals are not used anywhere else, so they are released here.
            self.slip_unit_normals, self.slip_zero_normal_indices = self.ComputeUnitNormalsFromGlobal(self.normals, self.slip_node_ids)
            self.normals = None
            self.normals_adaptor = None

    def GetOutletIndices(self):
        # Check if outlet indices have been computed
        # Note that we only compute this once assuming the outlet to not change in time
        if self.outlet_node_ids is None:
            self.outlet_node_ids = self.GetNodeIndicesFromFlag(KM.OUTLET)
            # Restrict the assembled outlet normals to the boundary nodes and renormalize once
            # (matching the previous per-step renormalization exactly). The full-size global
            # array is not used anywhere else, so it is released here.
            self.outlet_normals_onlyoutlet, self.outlet_zero_normal_indices = self.ComputeUnitNormalsFromGlobal(self.outlet_normals_global_numbering, self.outlet_node_ids)
            self.outlet_normals_global_numbering = None

    def GetNodeIndicesFromFlag(self, flag):
        # Get flag nodal data
        flag_adaptor = KM.TensorAdaptors.FlagsTensorAdaptor(self.model_part.Nodes, flag)
        flag_adaptor.CollectData()
        flag_adaptor_data = xp.asarray(flag_adaptor.data, dtype=np.int32)

        # Compute flag nodes component indices
        return xp.where(flag_adaptor_data > 0)[0] # Get the ids of the nodes with flag value True

    @classmethod
    def GetButcherTableau(self, time_scheme):
        if time_scheme == "FE": # Forward-Euler
            A = (
                (),
            )
            b = (1.0,)
            c = (0.0,)
        elif time_scheme == "RK2": # 2nd order Heun Runge-Kutta
            A = (
                (),
                (1.0),
            )
            b = (0.5, 0.5)
            c = (0.0, 1.0)
        elif time_scheme == "SSPRK3": # 3rd order Strong Stability Preserving Runge-Kutta
            A = (
                (),
                (1.0,),
                (0.25, 0.25),
            )
            b = (1.0/6.0, 1.0/6.0, 2.0/3.0)
            c = (0.0, 1.0, 0.5)
        elif time_scheme == "RK4": # 4th order Runge-Kutta
            A = (
                (),
                (0.5,),
                (0.0, 0.5),
                (0.0, 0.0, 1.0),
            )
            b = (1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0)
            c = (0.0, 0.5, 0.5, 1.0)
        else:
            available_time_schemes = ["FE", "RK2", "SSPRK3", "RK4"]
            raise ValueError(f"Provided time scheme '{time_scheme}' is not available. Available options are: {available_time_schemes}.")

        return A, b, c

    @classmethod
    def GetPressureFactor(self, time_scheme):
        """
        Pressure factor coming from the intermediate RK evaluation of the pressure term
        """
        if time_scheme == "FE": # Forward-Euler
            return 1.0
        elif time_scheme == "RK2": # 2nd order Heun Runge-Kutta
            return 0.5
        elif time_scheme == "SSPRK3": # 3rd order Strong Stability Preserving Runge-Kutta
            return 0.5
        elif time_scheme == "RK4": # 4th order Runge-Kutta
            return 0.5
        else:
            available_time_schemes = ["FE", "RK2", "SSPRK3", "RK4"]
            raise ValueError(f"Provided time scheme '{time_scheme}' is not available. Available options are: {available_time_schemes}.")

    def SolveStep1(self, vold, v_dirichlet, p, b, dt, gamma = 1.0):

        #xp.cuda.Stream.null.synchronize() #FIXME: remove after debugging, just to be sure we are not measuring asynchronously some previous step computations

        # Gather elemental data from the database
        pel = self.ElemData(p, self.connectivity, out=self.p_el)
        vel = self.ElemData(vold, self.connectivity, out=self.v_el)
        b_el = self.ElemData(b, self.connectivity, out=self.b_el)
        #v_el_wall = self.ElemData(vold, self.connectivity_wall, out=self.v_el_wall)

        # Compute convective projection
        t0 = time.perf_counter()
        conv_proj = self.ComputeVelocityProjection(vel, self.pi_conv)
        conv_proj_el = self.ElemData(conv_proj, self.connectivity, out=self.conv_proj_el)

        # Compute divergence projection
        t0 = time.perf_counter()
        div_proj = self.ComputeDivergenceProjection(vel, out=self.pool.Get(0,(self.nnodes,))) # compute the divergence projection at the nodes, reusing pool array for output
        div_proj_el = self.ElemData(div_proj, self.connectivity, out=self.div_proj_el)
        self.pool.Release(div_proj)

        # Get current time scheme data
        time_scheme = self.time_scheme if not self.is_startup else self.startup_time_scheme
        A, b, c = self.GetButcherTableau(time_scheme)
        n_stages = len(b)
        if (self.k == None or len(self.k) != n_stages):
            self.k = [xp.empty((self.nnodes, self.dim), dtype=cfd_utils.PRECISION) for _ in range(n_stages)]

        for i in range(n_stages):
            # Calculate current stage velocity
            self.v_stage[:] = vold
            for j, a_ij in enumerate(A[i]):
                if a_ij != 0.0:
                    aux = dt * a_ij
                    # The product goes into a pool scratch buffer (pool is free at this point) instead of a new temporary.
                    stage_scratch = self.pool.Get(1, self.v_stage.shape)
                    xp.multiply(aux, self.k[j], out=stage_scratch)
                    self.v_stage += stage_scratch
                    self.pool.Release(stage_scratch)
            self.ApplyVelocitySlipConditions(self.v_stage)
            self.ApplyOutletBackflowCorrection(self.v_stage)
            self.ApplyVelocityDirichletConditions(vold, v_dirichlet, c[i], self.v_stage)

            # Calculate current stage residual
            v_stage_el = self.ElemData(self.v_stage, self.connectivity, self.v_el)
            #v_stage_el_wall = self.ElemData(self.v_stage, self.connectivity_wall, out=self.v_el_wall)
            self.ComputeVelocityResidual(v_stage_el, pel, b_el, conv_proj_el, div_proj_el, self.DN, gamma=gamma, out=self.k[i])
            #self.ComputeVelocityResidualWall(v_stage_el_wall, out=self.k[i])
            self.k[i] *= self.Minv_rho[:, None]

        # RK final update
        vnew = self.vfrac_buf
        vnew[:] = vold
        for i in range(n_stages):
            aux = dt * b[i]
            stage_scratch = self.pool.Get(1, vnew.shape)
            xp.multiply(aux, self.k[i], out=stage_scratch)
            vnew += stage_scratch
            self.pool.Release(stage_scratch)
        self.ApplyVelocitySlipConditions(vnew)
        self.ApplyOutletBackflowCorrection(vnew)
        self.ApplyVelocityDirichletConditions(vold, v_dirichlet, 1.0, vnew)

        return vnew

    def SolveStep2(self, vfrac, p, dt, add_compressibility=False, gamma=1.0):

        nelem = self.DN.shape[0]

        # Get factor coming from the RK substep approximation of the pressure term
        time_scheme = self.time_scheme if not self.is_startup else self.startup_time_scheme
        p_factor = self.GetPressureFactor(time_scheme)

        # Gather data from the database
        pel = self.ElemData(p, self.connectivity , self.p_el)
        vel_frac = self.ElemData(vfrac, self.connectivity, self.v_el)

        # Compute pressure projection
        pres_proj = self.ComputePressureProjection(pel, out=self.pool.Get(1,(self.nnodes,self.dim))) # compute the pressure projection at the nodes, reusing pool array for output
        pres_proj_el = self.ElemData(pres_proj, self.connectivity, out=self.conv_proj_el) # reuse conv_proj_el as temporary for the elemental pressure projection
        self.pool.Release(pres_proj)

        # Calculate the Laplacian elemental contributions (including stabilization Laplacian) of the pressure LHS
        L_el = self.cfd_utils.ComputeLaplacianMatrix(self.DN, out=self.pool.Get(0,(nelem,self.n_in_el, self.n_in_el))) # elemental laplacian contributions as L_IJ := (∇N_I,∇N_J)
        if self.deactivate_pressure_stabilization:
            coef = (p_factor * dt / self.rho) * self.elemental_volumes
        else:
            coef = (p_factor * dt / self.rho + self.tau_1) * self.elemental_volumes
        L_el *= coef[:, None, None] # scale LHS elemental contributions

        # Account for compressibility in the pressure LHS: (1/kappa*dt) * M, where M is the mass matrix and kappa is the bulk modulus
        if add_compressibility:
            compressibility_const = self.elemental_volumes / (self.bulk_modulus * dt)
            if self.compressibility == "lumped": # Lumped mass matrix approximation for compressibility term
                for idx in range(self.n_in_el):
                    L_el[:, idx, idx] += compressibility_const * self.N[idx]
            elif self.compressibility == "consistent": # Consistent mass matrix approximation for compressibility term
                M_e = self.cfd_utils.GetElementalMassMatrix(self.dim)
                L_el += compressibility_const[:, None, None] * M_e
            else:
                raise ValueError(f"Weak compressibility value '{self.compressibility}' is not valid.")

        # Assemble pressure LHS (set to zero is done internally)
        self.cfd_utils.AssembleScalarMatrixByCSRIndices(L_el, self.L_assembly_indices, self.L) # assemble the scaled elemental contributions
        self.pool.Release(L_el)

        # -(q,∇·ufrac)
        rhs_el = self.cfd_utils.ComputeElementwiseNodalDivergence(self.N, self.DN, vel_frac, out=self.pool.Get(1,(nelem,self.n_in_el)))
        xp.negative(rhs_el, out=rhs_el) # in-place negation to avoid allocation

        # (coef·dt/rho)*(∇q,gamma·∇pold) = (coef·dt/rho)·Lij·gamma·pj
        # Note that gamma = 1 turns true, switching on 2nd order projection and thus adds this term
        if bool(gamma): 
            aux_scalar = self.cfd_utils.ApplyLaplacian(self.DN, pel, out=self.pool.Get(0,(nelem,self.n_in_el)))
            aux_scalar *= (p_factor * dt / self.rho)
            rhs_el += aux_scalar
            self.pool.Release(aux_scalar)

        # (1/kappa*dt) * M * p_old
        if add_compressibility:
            compressibility_const = self.elemental_volumes /(self.bulk_modulus * dt)
            if self.compressibility == "lumped": # Lumped mass matrix approximation for compressibility term
                rhs_el += compressibility_const[:, None] * pel * self.N[None, :] # Equivalent to: for e: for i: rhs_el[e,i] += compressibility_const[e] * pel[e,i] * self.N[i]
            elif self.compressibility == "consistent": # Consistent mass matrix approximation for compressibility term
                M_e = self.cfd_utils.GetElementalMassMatrix(self.dim)
                rhs_el += compressibility_const[:, None] * xp.einsum("IJ,eJ->eI", M_e, pel, optimize=True)
            else:
                raise ValueError(f"Weak compressibility value '{self.compressibility}' is not valid.")

        # -tau*(∇q,Pi_pressure)
        if not self.deactivate_pressure_stabilization:
            aux_scalar = self.cfd_utils.ComputePressureStabilizationProjectionTerm(self.N, self.DN, pres_proj_el,out=self.pool.Get(0,(nelem,self.n_in_el)))
            aux_scalar *= self.tau_1[:,xp.newaxis]
            rhs_el -= aux_scalar
            self.pool.Release(aux_scalar)

        # scale RHS elemental contributions by elemental volumes (integration)
        rhs_el *= self.elemental_volumes[:,xp.newaxis]

        # Assemble RHS
        rhs_p = self.pool.Get(2,(p.shape[0],)).ravel() #self.res_p
        rhs_p.fill(0.0)
        self.cfd_utils.AssembleVector(self.connectivity, rhs_el, rhs_p)
        self.pool.Release(rhs_el)

        # Apply pressure BCs
        t0 = time.perf_counter()
        fix_diag_values = self.L.diagonal()[self.fix_pres_indices]
        self.cfd_utils.ApplyHomogeneousDirichlet(self.fix_pres_indices, self.csr_data_indices, self.csr_diag_indices, self.L, rhs_p, diag_value=fix_diag_values)

        # Check if preconditioner has to be constructed (or reset)
        if self.preconditioner == None: # Preconditioner is not constructed yet
            self.construct_precond = True
        else: # Preconditioner already exists
            first_non_startup_substep = bool(self.is_startup_old) and not self.is_startup # Check if we are in the first non startup step
            self.construct_precond = True if first_non_startup_substep else False # Delete existing preconditioner and construct a new one

        # Preconditioner flags
        self.update_precond = True # Always update the preconditioner

        t0 = time.perf_counter()
        # Construct the preconditioner (if needed) and solve the system
        p, is_converged = self._SolvePressure(rhs_p,p)
        self.pool.Release(rhs_p)

        # Convert p back to xp for next steps
        # If USE_CUPY, p is already on GPU (cupy array). If numpy, it is numpy array.
        # Ensure it is wrapped as xp array just in case
        p = xp.asarray(p, dtype=cfd_utils.PRECISION)

        return p, is_converged

    def SolveStep3(self, vfrac, v_dirichlet, delta_p, dt, out=None):
        if out is None:
            raise ValueError("Output array must be provided to store the pressure projection values!")
        if out.shape != vfrac.shape:
            raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,self.dim)}")
        v = out

        #allocation of temporaries
        #tmp = self.tmp_elem #reusing
        nelem = self.DN.shape[0]

        # Get factor coming from the RK substep approximation of the pressure term
        time_scheme = self.time_scheme if not self.is_startup else self.startup_time_scheme
        p_factor = self.GetPressureFactor(time_scheme)

        # Gather elemental pressure increments from the nodal values
        delta_p_el = self.ElemData(delta_p, self.connectivity, out=self.pool.Get(0,(nelem, self.n_in_el)))

        # Calculate the gradient of the pressure increment at the elemental level
        grad_dp_el = self.cfd_utils.ComputeDNN(self.N, self.DN, delta_p_el, out=self.pool.Get(1,self.DN.shape))
        grad_dp_el *= self.elemental_volumes[:,xp.newaxis,xp.newaxis]
        self.pool.Release(delta_p_el)

        # Assemble the gradient contributions at the nodes
        grad_dp_nodal = self.pool.Get(2,(delta_p.shape[0], self.dim))
        grad_dp_nodal.fill(0.0)
        self.cfd_utils.AssembleVector(self.connectivity, grad_dp_el, grad_dp_nodal)
        self.pool.Release(grad_dp_el)

        # Update the fractional velocity with the pressure gradient contribution
        ##v = xp.empty(vfrac.shape, dtype=cfd_utils.PRECISION) #TODO: can we allocate this once and reuse it?
        # ORIGINAL (kept for clarity; performed the same arithmetic but materialized three
        # field-sized temporaries + one full copy on every call:
        #   T1 = (p_factor*dt/rho) * Minv            (nnodes*dim)
        #   T2 = T1 * grad_dp_nodal                  (nnodes*dim)
        #   T3 = vfrac + T2                          (nnodes*dim)
        #   v.ravel()[:] = T3                        (full copy)
        # v.ravel()[:] = vfrac.ravel() + (p_factor * dt / self.rho) * self.Minv * grad_dp_nodal.ravel()
        # )
        # Same operations and same per-element rounding (coefficient × inverse mass × gradient,
        # then add vfrac), but written into two persistent scratch buffers (AllocateWorkArrays)
        # and added directly into v: no per-substep allocation, no copy. Minv is nodal and
        # broadcasts over dim with the same values the old tiled array stored dim times.
        coef = p_factor * dt / self.rho
        xp.multiply(coef, self.Minv, out=self.corr_scale_n)                     # (nnodes,)
        xp.multiply(self.corr_scale_n[:, None], grad_dp_nodal, out=self.corr_scratch)  # (nnodes, dim)
        xp.add(vfrac, self.corr_scratch, out=v)
        self.pool.Release(grad_dp_nodal)

        self.ApplyVelocitySlipConditions(v)
        self.ApplyOutletBackflowCorrection(v)
        self.ApplyVelocityDirichletConditions(vfrac, v_dirichlet, 1.0, v)

        return v

    def _CheckRejectionLimit(self, n_rejections, where):
        """Raise if the current substep has been rejected more than max_consecutive_rejections times in a row."""
        if n_rejections > self.max_consecutive_rejections:
            raise RuntimeError(
                f"{self.__class__.__name__}: substep rejected {n_rejections} consecutive times ({where}). "
                f"Current CFL: {self.cfl:.3e}. The solution does not recover by reducing the time step; aborting."
            )

    def SolveSolutionStep(self):

        # Get boundary condition data
        self.GetSlipIndices()
        self.GetOutletIndices()
        self.GetFixityIndices()

        nelem = self.DN.shape[0]

        # Get boundary condition masks
        if (self.csr_data_indices is None or self.csr_diag_indices is None):
            self.csr_data_indices, self.csr_diag_indices = self.cfd_utils.GetScalarMatrixDirichletIndices(self.fix_pres_indices, self.L)

        # Obtain nodal data from Kratos
        self.v_adaptor.CollectData() #new vel
        v = xp.asarray(self.v_adaptor.data.reshape((len(self.model_part.Nodes),self.dim)), dtype=cfd_utils.PRECISION)

        self.v_adaptor_n.CollectData() #old vel
        vold = xp.asarray(self.v_adaptor_n.data.reshape((len(self.model_part.Nodes),self.dim)), dtype=cfd_utils.PRECISION)

        self.p_adaptor_n.CollectData() #old pressure
        pold = xp.asarray(self.p_adaptor_n.data, dtype=cfd_utils.PRECISION)

        self.b_adaptor.CollectData() #current body force
        b_new = xp.asarray(self.b_adaptor.data.reshape((len(self.model_part.Nodes),self.dim)), dtype=cfd_utils.PRECISION)

        self.b_adaptor_n.CollectData() #old body force
        b_old = xp.asarray(self.b_adaptor_n.data.reshape((len(self.model_part.Nodes),self.dim)), dtype=cfd_utils.PRECISION)

        # Get Dirichlet velocity values to be enforced
        v_new_dirichlet = (v.ravel()[self.fix_vel_indices]).copy()
        v_old_dirichlet = (vold.ravel()[self.fix_vel_indices]).copy()

        vnew = self.vnew_buf

        # Perform substepping
        current_time = self.time - self.dt
        n_rejections = 0 # consecutive rejected attempts of the current substep (reset on acceptance)
        while (self.time - current_time > 1.0e-12):
            # Check if current step is within the startup phase
            self.is_startup = current_time < self.startup_time
            if self.echo_level > 1:
                KM.Logger.PrintInfo(self.__class__.__name__, f"\tStartup: {self.is_startup}.")
            check_vmax_step_1 = True if not self.is_startup else False
            check_vmax_step_3 = True if not self.is_startup else False

            # If startup_first_order_splitting is True, we reset the old pressure to zero (note that this does not apply to compressibility terms)
            # Note that this essentially turns the scheme into first order as the pressure does not appear in the fractional step calculation
            # This is useful if we want to ensure that the pressure correction is computed from scratch at each step
            self.first_order_splitting = False
            if (self.startup_first_order_splitting and self.is_startup):
                self.first_order_splitting = True
                if(self.echo_level > 1):
                    KM.Logger.PrintInfo(self.__class__.__name__, f"\tStartup first order splitting is enabled.")

            # If first order projection is active, deactivate the pressure stabilization in the pressure solution step
            gamma = 0.0 if self.first_order_splitting else 1.0
            self.deactivate_pressure_stabilization = True if self.is_startup else False

            if(self.echo_level > 1):
                KM.Logger.PrintInfo(self.__class__.__name__, f"\tFirst order splitting: {self.first_order_splitting}. Splitting gamma factor set to: {gamma}. Deactivate pressure stabilization: {self.deactivate_pressure_stabilization}.")

            # Explicitly backup the state once per substep
            backup_current_time = current_time

            # Get maximum velocity magnitude from previous and current step
            # Note that we consider current substep as old one might be zero (e.g., starting from rest) or BCs might change the velocity significantly
            vmax = max(xp.max(xp.linalg.norm(vold, axis=1)), xp.max(xp.linalg.norm(v, axis=1)))

            # Guard maximum velocity against NaN and zero velocity (e.g., starting from rest)
            # NaN comparisons silently fail, and vmax=0 causes all velocities to trigger retry
            if not xp.isfinite(vmax) or vmax < 1e-15:
                vmax = 1e-15  # Set minimum threshold to avoid division by zero and false triggers

            # STEP 1: Solve for fractional velocity
            t1 = time.perf_counter()

            repeat_step1 = True
            while(repeat_step1):
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__,f"\tNext Kratos time: {self.time:.3e}. Current substep time: {current_time:.3e}. vmax = {vmax:.3f}. CFL = {self.cfl:.2f}.")
                # Compute convective operator spectral radius
                rho_conv = self.ComputeElementalConvectiveOperatorSpectralRadius(vold, out=self.pool.Get(2, (nelem,))) #self.tmp_n_elem)

                # Get maximum allowed time step with previous substep velocity
                max_cfl_el_id, max_dt = self._ComputeDeltaTime(rho_conv)
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__, f"\tMaximum CFL found at element: {max_cfl_el_id}. Maximum dt: {max_dt:.3e}.")

                # Compute current substep time step
                n_substeps = math.ceil((self.time - current_time) / max_dt)
                substep_dt = (self.time - current_time) / n_substeps
                current_time += substep_dt

                if self.echo_level > 0:
                    KM.Logger.PrintInfo(self.__class__.__name__,f"\tSubstep dt: {substep_dt:.3e} - n_substeps left: {n_substeps} - % of step completion: {((current_time-self.time+self.dt)/self.dt*100.0):.1f}%")

                # Compute current substep Dirichlet velocity and body force values
                # Note that we assume a linear interpolation within the step
                substep_dt_factor = 1.0 - (self.time - current_time) / self.dt

                b = (1.0 - substep_dt_factor) * b_old + substep_dt_factor * b_new
                v_dirichlet = (1.0 - substep_dt_factor) * v_old_dirichlet + substep_dt_factor * v_new_dirichlet

                # Compute stabilization constants
                self.tau_1, self.tau_2 = self.ComputeTau(self.h, rho_conv, self.dyn_visc, self.rho, substep_dt)

                # rho_conv lives in pool buffer 2 and is fully consumed by _ComputeDeltaTime and
                # ComputeTau above. Release it here (after its last read) and NOT earlier: the pool
                # returns aliased memory on Get, so releasing before ComputeTau would let SolveStep1
                # re-Get buffer 2 and overwrite rho_conv while it is still being read.
                self.pool.Release(rho_conv)

                # Perform fractional step
                vfrac = self.SolveStep1(vold, v_dirichlet, pold, b, substep_dt, gamma=gamma)

                # Check fractional velocity
                vfrac_norm = xp.linalg.norm(vfrac, axis=1)
                vfrac_max_idx = xp.argmax(vfrac_norm)
                vmax_after_step1 = vfrac_norm[vfrac_max_idx]
                if not xp.isfinite(vmax_after_step1): # Guard against NaN: NaN comparisons silently return False, bypassing the retry logic
                    KM.Logger.PrintWarning(self.__class__.__name__,f"NaN detected in velocity after step 1.")
                    repeat_step1 = True
                elif check_vmax_step_1: # Skip the check during startup as velocity is expected to suddenly increase
                    if vmax_after_step1 > self.velocity_safety_factor * vmax: # Check maximum fractional velocity against velocity safety factor
                        KM.Logger.PrintWarning(self.__class__.__name__,f"Local max velocity increased significantly after step 1: {vmax_after_step1:.3e} (node {vfrac_max_idx+1}) vs {vmax:.3e}.")
                        repeat_step1 = True
                    else: # Maximum velocity is valid, move to step 2
                        repeat_step1 = False
                else: # Solution is assumed to be valid, move to step 2
                    repeat_step1 = False

                # Prepare step 1 repetition
                if repeat_step1:
                    n_rejections += 1
                    self._CheckRejectionLimit(n_rejections, "step 1")
                    KM.Logger.PrintInfo(self.__class__.__name__,f"Current CFL: {self.cfl:.3e}. Repeating step 1 with reduced CFL: {self.cfl * self.cfl_number_decrease_factor:.3e}.")
                    self.cfl *= self.cfl_number_decrease_factor # Calculate reduced CFL for step repetition
                    current_time = backup_current_time # Reset current time to that before step 1 to repeat it with the new CFL
                # else: #TODO: discuss about this (RZ: I think it is more robust to only increase the CFL after vnew is OK)
                #     self.cfl = min(self.cfl*self.cfl_number_increase_factor, self.max_cfl) # Increase CFL for next step if we are well below the limit

            self.step_1_total_time += time.perf_counter() - t1

            # STEP 2: Solve for pressure
            # Note that weak compressibility is only added after the startup time and only if the user has specified it
            t2 = time.perf_counter()
            compressibility_switch = bool(self.compressibility) if self.compressibility != None else False # True for both "lumped" and "consistent" compressibility values. False if None.
            add_compressibility = compressibility_switch if not self.is_startup else False # Deavtivate weak compressibility during startup
            if self.compressibility:
                if(self.echo_level > 1):
                    KM.Logger.PrintInfo(self.__class__.__name__,f"\tAdding compressibility to pressure solve: {add_compressibility}.")
            p, is_converged = self.SolveStep2(vfrac, pold, substep_dt, add_compressibility=add_compressibility, gamma=gamma)
            if is_converged:
                delta_p = p - pold if not self.first_order_splitting else p.copy()
            else:
                KM.Logger.PrintWarning(self.__class__.__name__,f"Pressure solve failed to converge. Current CFL: {self.cfl:.3e}. Repeating full step with reduced CFL: {self.cfl * self.cfl_number_decrease_factor:.3e}.")
                n_rejections += 1
                self._CheckRejectionLimit(n_rejections, "step 2")
                current_time = backup_current_time # reset current time to before step 3 to repeat it with the new CFL
                self.cfl *= self.cfl_number_decrease_factor # reduce CFL and redo the step
                continue

            self.step_2_total_time += time.perf_counter() - t2

            # STEP 3: Calculate the new velocity
            t3 = time.perf_counter()
            vnew = self.SolveStep3(vfrac, v_dirichlet, delta_p, substep_dt, out=vnew)
            vnew_norm = xp.linalg.norm(vnew, axis=1)
            vnew_max_idx = xp.argmax(vnew_norm)
            vmax_after_step3 = vnew_norm[vnew_max_idx]
            self.step_3_total_time += time.perf_counter() - t3

            # Check substep velocity solution
            repeat = False
            if not xp.isfinite(vmax_after_step3): # Guard against NaN: NaN comparisons silently return False, bypassing the retry logic
                KM.Logger.PrintWarning(self.__class__.__name__,f"NaN detected in velocity after step 3.")
                repeat = True
            elif check_vmax_step_3: # Skip the check during startup as velocity is expected to suddenly increase
                if vmax_after_step3 > self.velocity_safety_factor * vmax: # Check if we need to redo the substep due to velocity explosion
                    KM.Logger.PrintWarning(self.__class__.__name__,f"Local max velocity increased significantly after step 3: {vmax_after_step3:.3e} (node {vnew_max_idx+1}) vs {vmax:.3e}.")
                    repeat = True
                else: # Solution is valid, update the state for the next substep
                    repeat = False

            # Perform the current substep solution update
            if repeat: # Solution is not valid, reset current status and skip update
                KM.Logger.PrintInfo(self.__class__.__name__,f"Current CFL: {self.cfl:.3e}. Repeating substep with reduced CFL: {self.cfl * self.cfl_number_decrease_factor:.3e}.")
                n_rejections += 1
                self._CheckRejectionLimit(n_rejections, "step 3")
                current_time = backup_current_time
                self.cfl *= self.cfl_number_decrease_factor
            else: # Solution is valid, update the state for the next substep
                n_rejections = 0
                pold[:] = p
                vold[:] = vnew
                self.is_startup_old = self.is_startup
                self.cfl = min(self.cfl*self.cfl_number_increase_factor, self.max_cfl) # Increase CFL for next step if we are well below the limit

        # Update Kratos database once the substep loop is finished
        # Note that we do not update the Kratos database until the substep loop is finished, to avoid unnecessary data transfer between CPU and GPU
        self.v_adaptor.data = cfd_utils.asnumpy(vold) # Note that vold is actually the vnew obtained in the last substep
        self.v_adaptor.StoreData()
        self.p_adaptor.data = cfd_utils.asnumpy(p)
        self.p_adaptor.StoreData()

    def ComputeVelocityResidual(self, v_elemental, p_elemental, b_elemental, proj_elemental, proj_div_el, DN, gamma=1.0, out=None):
        if out is None:
            raise ValueError("Output array must be provided to store the assembled residual values!")
        if out.shape != (self.nnodes,self.dim):
            raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,self.dim)}")
        res_assembled = out

        if gamma not in (0,1):
            raise ValueError(f"Provided 'gamma' is {gamma}. Accepted values are either 0 or 1.")
        ttot = time.perf_counter()

        if cfd_utils.USE_CUPY:
            mass_matrix = self.cfd_utils.GetElementalMassMatrix(self.dim)
            res = self.pool.Get(0, v_elemental.shape)
            cfd_utils._apply_body_force_contribution_scaled_gpu(
                b_elemental, mass_matrix, self.rho, res)

            a_grad = self.pool.Get(2, v_elemental.shape)
            cfd_utils._apply_velocity_gradient_and_convective_operator_gpu(
                DN, v_elemental, a_grad)
            cfd_utils._apply_convective_contribution_scaled_acc_gpu(
                a_grad, mass_matrix, self.rho, res)
            cfd_utils._apply_momentum_stabilization_scaled_acc_gpu(
                DN, v_elemental, a_grad, proj_elemental, mass_matrix,
                self.tau_1, self.rho * self.rho, res)
            self.pool.Release(a_grad)

            cfd_utils._apply_laplacian_scaled_acc_gpu(
                DN, v_elemental, self.dyn_visc, res)
            if gamma == 1:
                cfd_utils._apply_dnn_acc_gpu(self.N, DN, p_elemental, res)

            res_assembled.fill(0.0)
            cfd_utils._assemble_vector_scaled_gpu(
                self.connectivity, res, self.elemental_volumes, res_assembled)
            self.pool.Release(res)
        else:
            #(w,b)
            t0 = time.perf_counter()
            res = self.cfd_utils.ComputeBodyForceContribution(b_elemental, out=self.pool.Get(0,v_elemental.shape))
            res *= self.rho

            t0 = time.perf_counter()
            grad_v = self.cfd_utils.ComputeElementalGradient(DN, v_elemental, out=self.pool.Get(1,(v_elemental.shape[0], self.dim, self.dim)))
            a_grad_elemental = self.cfd_utils.ComputeElementalConvectiveOperator(v_elemental, grad_v, out=self.pool.Get(2,v_elemental.shape))
            self.pool.Release(grad_v)

            t0 = time.perf_counter()
            # -(w,rho·a·∇u)
            convective = self.cfd_utils.ComputeConvectiveContribution(a_grad_elemental, out=self.pool.Get(1,v_elemental.shape)) #a_grad_elemental is actually still tmp_elem here
            convective *= self.rho
            res -= convective #assemble convective contribution
            self.pool.Release(convective)

            # -(rho·a·∇w,tau_1·rho·a·∇u) + (rho·a·∇w,tau_1·rho·Pi_conv)
            convective_stab = self.cfd_utils.ComputeMomentumStabilization(DN, v_elemental, a_grad_elemental, proj_elemental, out=self.pool.Get(1,v_elemental.shape)) #a_grad_elemental is actually still tmp_elem here
            convective_stab *= self.rho * self.rho
            convective_stab *= self.tau_1[:, None, None]
            res -= convective_stab #assemble convective stabilization contribution
            self.pool.Release(convective_stab)
            self.pool.Release(a_grad_elemental)

            #-(∇w,∇u)
            t0 = time.perf_counter()
            visc_lap = self.cfd_utils.ApplyLaplacian(DN, v_elemental, out=self.pool.Get(1,v_elemental.shape))
            visc_lap *= self.dyn_visc
            res -= visc_lap
            self.pool.ReleaseByIndex(1)

            #+(∇·w,gamma·p_gauss)
            if gamma == 1:
                t0 = time.perf_counter()
                res += self.cfd_utils.ComputeDNN(self.N, DN, p_elemental, out=self.pool.Get(1,v_elemental.shape))
                self.pool.ReleaseByIndex(1)

            #-(∇·w,tau_2·∇·v) + (∇·w,tau_2·Pi_div)
            # NOTE: commented out (NOT deleted) because tau_2 is identically zero (see ComputeTau):
            # the whole div-div stabilization contribution vanishes, so evaluating and assembling
            # it here only burns a kernel chain plus a pool buffer per residual evaluation. Keep the
            # pool Get/Release pair commented together with the kernels so the pool protocol and the
            # exact results are unchanged. To re-enable: uncomment these three lines and the
            # tau_2 definition in ComputeTau (and re-enable 'div_proj_el' preparation upstream).
            # t0 = time.perf_counter()
            # div_div_stab = self.cfd_utils.ComputeDivDivStabilization(self.N, DN, v_elemental, proj_div_el, out=self.pool.Get(1,v_elemental.shape))
            # res -= div_div_stab * self.tau_2[:,np.newaxis,np.newaxis]
            # self.pool.Release(div_div_stab)

            # Multiply by volume
            t0 = time.perf_counter()
            res *= self.elemental_volumes[:,xp.newaxis,xp.newaxis]

            # Vectorized assembly of the elemental contributions into the nodal residual
            t0 = time.perf_counter()
            res_assembled.fill(0.0)
            self.cfd_utils.AssembleVector(self.connectivity, res, res_assembled)
            self.pool.Release(res)


    # def ComputeVelocityResidualWall(self, v_elemental_wall, out=None):
    #     if out is None:
    #         raise ValueError("Output array must be provided to store the assembled residual values!")
    #     if out.shape != (self.nnodes,self.dim):
    #         raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,self.dim)}")
    #     res_assembled = out

    #     # Compute the viscous wall law contribution
    #     # We use the 0 position of the pool as it is ensured to be sufficient as the number of wall elements is always less than the number of volume elements
    #     slip_length = self.wall_mp.ProcessInfo[KratosFluid.SLIP_LENGTH] #TODO: think on how to handle this properly
    #     res_wall_shape = v_elemental_wall.shape
    #     res_wall = self.cfd_utils.ComputeNavierSlipWallContribution(v_elemental_wall, self.wall_tangential_projector, self.dyn_visc, slip_length, out=self.pool.Get(0,res_wall_shape))
    #     res_wall *= self.wall_areas[:, None, None]

    #     # Vectorized assembly of the wall contributions into the nodal residual
    #     # Note that this is assumed to be done on top of the volume residual (no innitialization of the assembled residual is done)
    #     self.cfd_utils.AssembleVector(self.connectivity_wall, res_wall, res_assembled)
    #     self.pool.Release(res_wall)

    # def ComputeVelocityResidualOutlet(self, v_elemental_outlet, out=None):
    #     if out is None:
    #         raise ValueError("Output array must be provided to store the assembled residual values!")
    #     if out.shape != (self.nnodes,self.dim):
    #         raise ValueError(f"Output array has incompatible shape {out.shape}, expected {(self.nnodes,self.dim)}")
    #     res_assembled = out

    #     # Compute the outlet inflow prevention contribution
    #     # We use the 0 position of the pool as it is ensured to be sufficient as the number of wall elements is always less than the number of volume elements
    #     beta = 0.0 #TODO: think on how to handle this properly
    #     res_outlet_shape = v_elemental_outlet.shape
    #     res_outlet = self.cfd_utils.ComputeOutletBackflowContribution(self.N_boundary, v_elemental_outlet, self.outlet_normals_global_numbering, self.rho, beta, out=self.pool.Get(0,res_outlet_shape))
    #     res_outlet *= self.outlet_areas[:, None, None]

    #     # Vectorized assembly of the outlet contributions into the nodal residual
    #     # Note that this is assumed to be done on top of the volume residual (no innitialization of the assembled residual is done)
    #     self.cfd_utils.AssembleVector(self.connectivity_outlet, res_outlet, res_assembled)
    #     self.pool.Release(res_outlet)

    def GetStep(self):
        return self.model_part.ProcessInfo[KM.STEP]

    @classmethod
    def _GetDefaultSolvingSettings(self):

        default_settings = KM.Parameters("""{
            "solver_type": "none",
            "model_part_name": "",
            "domain_size": -1,
            "material_import_settings": {
                "materials_filename": ""
            },
            "compute_reactions": false,
            "linear_solver_settings": {
                "max_iteration" : 200,
                "tolerance" : 1e-6
            },
            "velocity_safety_factor" : 1.25,
            "time_stepping" : {
                "time_step" : 0.1,
                "max_cfl_number" : 0.5,
                "max_fourier_number" : 0.5,
                "cfl_number_increase_factor" : 1.05,
                "cfl_number_decrease_factor" : 0.7
            },
            "time_scheme" : "RK4",
            "startup_time" : 0.0,
            "startup_time_scheme" : "FE",
            "startup_first_order_splitting" : true,
            "weak_compressibility" : true,
            "weak_compressibility_matrix" : "lumped"
        }""")
        return default_settings

    def _ComputeFourier(self, dt):
        return xp.max(dt * self.dyn_visc / self.rho / self.h**2)

    def _ComputeDeltaTime(self, rho_conv):
        """Compute the time step restricted by CFL, Fourier, and user-defined limits.

        This method calculates the maximum allowable time step based on:
        1. CFL condition from the convective operator spectral radius
        2. Fourier condition from viscous diffusion (precomputed)
        3. User-defined maximum time step

        Parameters
        ----------
        rho_conv : ndarray
            Elemental convective operator spectral radius array (shape: nelem).

        Returns
        -------
        int
            The id of the element with maximum CFL
        float
            The most restrictive (minimum) time step from all conditions.

        Raises
        ------
        ValueError
            If rho_conv contains negative values or is empty.
        """
        # Validate input
        if rho_conv.size == 0:
            raise ValueError("rho_conv array is empty; cannot compute CFL time step.")

        if cfd_utils.USE_CUPY:
            # Single custom reduction returns max, first argmax and min with one D2H copy.
            max_val, max_idx_value, min_val = cfd_utils._reduce_max_argmax_min_gpu(rho_conv)
            if min_val < 0:
                raise ValueError("rho_conv contains negative values; spectral radius must be non-negative.")
            max_idx = int(max_idx_value)

            # Reproduce the scalar arithmetic in the stored precision bit-for-bit.
            if rho_conv.dtype.itemsize == 4:
                eps = np.float32(np.finfo(np.float32).eps)
                val = np.float32(max_val)
                dt_cfl = np.float32(self.cfl) / np.float32(val + eps)
                if self.is_startup:
                    dt_cfl = np.float32(dt_cfl * np.float32(0.5))
            else:
                eps = np.finfo(np.float64).eps
                val = np.float64(max_val)
                dt_cfl = self.cfl / (val + eps)
                if self.is_startup:
                    dt_cfl *= 0.5

            dt = float(min(min(float(dt_cfl), self.dt_fourier), self.dt))
        else:
            if xp.any(rho_conv < 0):
                raise ValueError("rho_conv contains negative values; spectral radius must be non-negative.")

            # Compute CFL-limited time step with numerical safeguard against division by zero
            # Use machine epsilon relative to the data type for robustness
            eps = xp.finfo(rho_conv.dtype).eps

            # Reuse preallocated scratch array (self.tmp_n_elem) to avoid temporary allocation
            # This 1D array has shape (nelem,) matching rho_conv, eliminating the intermediate array
            # that would otherwise be created by self.max_cfl / (rho_conv + eps)
            # xp.divide(self.max_cfl, (rho_conv + eps), out=self.tmp_n_elem)
            # dt_cfl = xp.min(self.tmp_n_elem)

            #much better version avoiding vector divisions and mostly working with scalars
            max_idx = xp.argmax(rho_conv)
            dt_cfl = self.cfl / (rho_conv[max_idx] + eps)

            if self.is_startup:
                dt_cfl *= 0.5 #much larger safety factor during the startup phase

            dt = float(min(min(dt_cfl, self.dt_fourier), self.dt))

        # Return the id of the element with maximum CFL and the most restrictive time step from all conditions
        return max_idx + 1, dt

    def _SolvePressure(self, rhs, previous_p):
        if USE_CUPY:

            # Check if preconditioner needs to be constructed again
            # Note that this is relevant when the matrix contributions change (e.g., after startup, compressibility switch on, etc.) 
            if self.construct_precond:
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__, f"Setting graph for AMG with {self.L.nnz} nonzeros and {self.L.shape[0]} rows")
                t0 = time.perf_counter()
                self.preconditioner = self.cfd_utils.ConstructPreconditioner(self.L)
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__, f"AMG graph setup time: {time.perf_counter()-t0}.")

            # Update preconditioner matrix values (note that this must be always done)
            if self.update_precond:
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__, f"Updating graph for AMG with {self.L.nnz} nonzeros and {self.L.shape[0]} rows")
                t0 = time.perf_counter()
                self.preconditioner.update_matrix_values(self.L)
                if self.echo_level > 1:
                    KM.Logger.PrintInfo(self.__class__.__name__, f"AMG graph update time: {time.perf_counter() - t0:.4f} seconds")

            t0 = time.perf_counter()
            precond = self.preconditioner.aspreconditioner()
            #sol, status = cfd_utils.sparse_linalg.cg(self.L, rhs, x0=previous_p, rtol=self.pressure_tolerance, M=precond,maxiter=self.pressure_max_iteration)
            sol, info = self.cfd_utils.robust_cg(self.L, rhs, x0=previous_p, rtol=self.pressure_tolerance, atol=0.0, M=precond, maxiter=self.pressure_max_iteration, xp=xp, return_info_dict=True)

            if info["converged"] == False:
                # spio.mmwrite("ProblematicA.mm", self.L.get())
                # err
                KM.Logger.PrintWarning("******************************************************")
                KM.Logger.PrintWarning(self.__class__.__name__, f"CG failed to converge in {info['iterations']} iterations. Residual norm: {info['residual_norm']}. Reason: {info['reason']}.")
                KM.Logger.PrintWarning("**** reconstructing graph of preconditioner and solving again with different settings and starting with a value of 0***")
                KM.Logger.PrintWarning("******************************************************")
                KM.Logger.PrintWarning(self.__class__.__name__, "Pressure matrix is being symmetrized, L <- (L + L^T)/2, for the fallback solve. This modifies the system used in this substep.")
                self.L = (self.L + self.L.T)/2 #enforce the symmetry harder to see if there is anything wrong
                #self.preconditioner = self.cfd_utils.ConstructPreconditioner(self.L)
                self.preconditioner.update_matrix_values(self.L,lambda_estima_safety_factor=1.5, lambda_estimate_iterations=10)
                precond = self.preconditioner.aspreconditioner()
                sol, info = self.cfd_utils.robust_cg(self.L, rhs, x0=previous_p, rtol=self.pressure_tolerance, atol=0.0, M=precond, maxiter=self.pressure_max_iteration, xp=xp, return_info_dict=True, use_mixed_reductions=False)

            if info["converged"] == False:
                KM.Logger.PrintWarning("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
                KM.Logger.PrintWarning(self.__class__.__name__, f"CG failed AGAIN to converge in {info['iterations']} iterations. Residual norm: {info['residual_norm']}. Reason: {info['reason']}.")
                KM.Logger.PrintWarning("**** trying again to see if the non-robust version of the cg delivers a solution that is not too bad ***")
                KM.Logger.PrintWarning("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
    
                sol, status = cfd_utils.sparse_linalg.cg(self.L, rhs, x0=previous_p, rtol=self.pressure_tolerance, M=precond,maxiter=self.pressure_max_iteration)
                true_residual_norm = float(xp.linalg.norm(rhs - self.L @ sol))
                info["residual_norm"] = true_residual_norm
                if status == 0 and true_residual_norm <= self.pressure_tolerance * float(xp.linalg.norm(rhs)):
                    info["converged"] = True

            if info["converged"] == False:
                KM.Logger.PrintWarning(self.__class__.__name__, f"CG failed to converge in {info['iterations']} iterations. Residual norm: {info['residual_norm']}. Reason: {info['reason']}.")



            else:
                if (self.echo_level > 1):
                    KM.Logger.PrintInfo(self.__class__.__name__, f"CG converged in {info['iterations']} iterations. CG solve time: {time.perf_counter() - t0:.4f} seconds")

            return sol, info["converged"]
        else:
            #FIXME: USE AMGCL FROM FUTURE NAMESPACE HERE!
            A_np = cfd_utils.sparse.csr_matrix((
                xp.asarray(self.L.value_data(), dtype=cfd_utils.PRECISION),
                xp.asarray(self.L.index2_data()),
                xp.asarray(self.L.index1_data())),
                shape=(self.L.Size1(), self.L.Size2()))

            sol, status = self.cfd_utils.robust_cg(A_np, rhs, rtol=self.pressure_tolerance, xp=xp)
            is_converged = status == 0 # Note that the status is 0 if the solver converged

            return sol, is_converged

            # pass #FIXME: we need the future linear solvers here
            # x = KM.SystemVector(self.L.Size1()) #FIXME: fake arrays to match the interface
            # x.SetValue(0.0)
            # self.linear_solver.Solve(self.L, rhs, x)
            # return x, self.linear_solver.IsConverged()

    def _FinalizePressureLinearSolver(self):
        pass

if __name__ == "__main__":

    with open("ProjectParameters.json",'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())

    model = KM.Model()
    simulation = VectorizedCFDStage(model,parameters)
    simulation.Run()
