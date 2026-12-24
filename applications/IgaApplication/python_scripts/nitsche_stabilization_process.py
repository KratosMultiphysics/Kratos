# Importing the Kratos Library
import KratosMultiphysics
from KratosMultiphysics import eigen_solver_factory

import KratosMultiphysics.IgaApplication as IGA
import math
import os


# element-wise stabilization: shell knot spans and their stiffness matrices, shared by all boundary parts
_CELL_CACHE = {}


def Factory(settings, model):
    if not isinstance(settings, KratosMultiphysics.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return NitscheStabilizationProcess(model, settings["Parameters"])

class NitscheStabilizationProcess(KratosMultiphysics.Process):
    """This class is used in order to compute automatically the Nitsche stabilization factor.

    Only the member variables listed below should be accessed directly.

    Public member variables:
    model -- the container of the different model parts.
    params -- Kratos parameters containing the settings.
    """
    def __init__(self, model, params):
        """ The default constructor of the class

        Keyword arguments:
        self -- It signifies an instance of a class.
        model -- the container of the different model parts.
        params -- Kratos parameters containing solver settings.
        """
        KratosMultiphysics.Process.__init__(self)

        ## Settings string in json format
        default_parameters = KratosMultiphysics.Parameters("""{
            "model_part_condition_name" : "",
            "eigen_system_settings" : {
                "solver_type"           : "feast"
            },
            "compute_stabilization_factor" : false,
            "stabilization_method" : 1,
            "number_of_conditions" : 1,
            "element_wise" : false
        }""")

        # Setting solver settings
        solver_type = params["eigen_system_settings"]["solver_type"].GetString()
        eigen_system_settings = self._auxiliar_eigen_settings(solver_type)
        default_parameters["eigen_system_settings"] = eigen_system_settings["eigen_system_settings"]

        ## Overwrite the default settings with user-provided parameters
        self.params = params
        self.params.RecursivelyValidateAndAssignDefaults(default_parameters)

        self.model = model
        self.model_part_condition = self.model[self.params["model_part_condition_name"].GetString()]

        # Call the Nitsche stabilization model Part process
        KratosMultiphysics.Process.__init__(self)
        self.process = IGA.NitscheStabilizationModelPartProcess(self.model_part_condition)
        self.process.ExecuteInitialize()

        self.model_part = self.model.GetModelPart("IgaModelPart").GetSubModelPart("Nitsche_Stabilization_" + self.params["model_part_condition_name"].GetString()[13:])

        # Define the eigenvalue size for FEAST solver
        eigenvalue_nitsche_stabilization_size = self.model_part.ProcessInfo.GetValue(IGA.EIGENVALUE_NITSCHE_STABILIZATION_SIZE)

        if solver_type == "feast":
            self.params["eigen_system_settings"]["subspace_size"].SetInt(eigenvalue_nitsche_stabilization_size)
        elif solver_type == "eigen_eigensystem":
            self.params["eigen_system_settings"]["number_of_eigenvalues"].SetInt(15)
        elif solver_type == "spectra_sym_g_eigs_shift":
            self.params["eigen_system_settings"]["number_of_eigenvalues"].SetInt(math.ceil(eigenvalue_nitsche_stabilization_size-1))

        stabilization_method = params["stabilization_method"].GetInt()
        self.model_part_condition.ProcessInfo.SetValue(IGA.STABILIZATION_METHOD, stabilization_method)

    def _ComputeElementWiseFactors(self):
        """Stabilization parameters per knot span of the boundary (Embar et al. 2010, Guo et al. 2018).

        alpha_e = 4 * number_of_conditions * lambda_max(Q_e, K_e), stored on each condition. Q_e is the stabilization matrix of
        the conditions of one knot span (BUILD_LEVEL 2: displacement, 3: rotation, 4: out-of-plane displacement, support only),
        K_e the stiffness matrix of the adjacent shell knot spans (coupling: of both patches).
        The conditions of one knot span are found by their common set of dofs.
        """
        import numpy as np
        import scipy.linalg

        root = self.model_part_condition.GetRootModelPart()
        pi = self.model_part_condition.ProcessInfo
        scale = 4.0 * self.params["number_of_conditions"].GetDouble()

        def own_matrix(entity, build_level):
            pi.SetValue(IGA.BUILD_LEVEL, build_level)
            lhs = KratosMultiphysics.Matrix()
            rhs = KratosMultiphysics.Vector()
            entity.CalculateLocalSystem(lhs, rhs, pi)
            return lhs

        conditions = list(self.model_part_condition.Conditions)
        is_coupling = len(conditions) > 0 and "Coupling" in conditions[0].Info()
        build_levels = (2, 3) if is_coupling else (2, 3, 4)

        # dofs (node Id, direction) of an entity in its own order, equation ids are not available yet
        def own_ids(entity, n=None):
            geom = entity.GetGeometry()
            parts = [geom.GetGeometryPart(0), geom.GetGeometryPart(1)] if (is_coupling and entity in coupling_set) else [geom]
            ids = [(node.Id, d) for part in parts for node in part for d in range(3)]
            return ids if n is None else ids[:n]

        coupling_set = set(conditions) if is_coupling else set()

        # stabilization matrix of a condition
        cond_mat = {}
        def cond_matrix(cond, build_level):
            k = (cond.Id, build_level)
            if k not in cond_mat:
                cond_mat[k] = np.array(own_matrix(cond, build_level))
            return cond_mat[k]

        # groups of conditions, one per knot span
        groups = {}
        cond_ids = {}
        for cond in conditions:
            n_own = cond_matrix(cond, 2).shape[0]  # corner conditions also have the equation ids of the neighbour
            cond_ids[cond.Id] = own_ids(cond, n_own)
            groups.setdefault(frozenset(cond_ids[cond.Id]), []).append(cond)

        # shell knot spans (cells): elements with the same dofs, computed once per solution step for all boundary parts
        rpi = root.ProcessInfo
        coord_sum = sum(1.0 * node.X + 1.3 * node.Y + 1.7 * node.Z + 0.1 * node.Id for node in root.Nodes)
        cache_key = (id(root), rpi[KratosMultiphysics.STEP], rpi[KratosMultiphysics.TIME], root.NumberOfElements(),
                     root.NumberOfNodes(), coord_sum)
        global _CELL_CACHE
        # the model is stored as well, so that the id of root cannot be reused by a later model
        if _CELL_CACHE.get("key") != cache_key or _CELL_CACHE.get("model") is not self.model:
            cells, node_cells, cell_order, key_of_nodes = {}, {}, {}, {}
            for elem in root.Elements:
                nids = tuple(node.Id for node in elem.GetGeometry())
                ck = key_of_nodes.get(nids)
                if ck is None:
                    ck = frozenset((i, d) for i in nids for d in range(3))
                    key_of_nodes[nids] = ck
                if ck not in cells:
                    cells[ck] = []
                    cell_order[ck] = len(cell_order)
                    for i in nids:
                        node_cells.setdefault(i, []).append(ck)
                cells[ck].append(elem)
            del key_of_nodes
            _CELL_CACHE = {"key": cache_key, "model": self.model, "cells": cells, "node_cells": node_cells,
                           "cell_order": cell_order, "K": {}}
        cells = _CELL_CACHE["cells"]
        node_cells = _CELL_CACHE["node_cells"]
        cell_order = _CELL_CACHE["cell_order"]
        cell_K = _CELL_CACHE["K"]

        def cells_touching(dofs):   # cells that share a node with the given dofs
            found = {ck for i in {eq[0] for eq in dofs} for ck in node_cells.get(i, ())}
            return sorted(found, key=cell_order.__getitem__)

        def cell_stiffness(ck):   # stiffness matrix of a cell, sorted dofs
            if ck not in cell_K:
                c_index = {eq: i for i, eq in enumerate(sorted(ck))}
                Kc = np.zeros((len(c_index), len(c_index)))
                for e in cells[ck]:
                    lhs = np.array(own_matrix(e, 0))
                    loc = np.fromiter((c_index[i] for i in own_ids(e)), dtype=np.intp, count=lhs.shape[0])
                    Kc[np.ix_(loc, loc)] += lhs
                cell_K[ck] = Kc
            return cell_K[ck]

        def assemble(entities, build_level, index):
            n = len(index)
            out = np.zeros((n, n))
            for e in entities:
                if build_level != 0:   # conditions
                    lhs = cond_matrix(e, build_level)
                    ids = own_ids(e, lhs.shape[0])
                else:   # shell cells
                    lhs = cell_stiffness(e)
                    ids = sorted(e)
                loc = np.fromiter((index[i] for i in ids), dtype=np.intp, count=len(ids))
                out[np.ix_(loc, loc)] += lhs
            return out

        def lambda_max(Q, K):   # on the range of K, the rigid body modes are in the null space of both matrices
            w, V = scipy.linalg.eigh(0.5 * (K + K.T))
            keep = w > 1e-10 * w.max()
            T = V[:, keep] / np.sqrt(w[keep])
            return float(scipy.linalg.eigvalsh(T.T @ (0.5 * (Q + Q.T)) @ T).max())

        computed, group_keys = [], []
        def part_ids(cond):   # dofs of each patch
            geom = cond.GetGeometry()
            parts = [geom.GetGeometryPart(0), geom.GetGeometryPart(1)] if (is_coupling and cond in coupling_set) else [geom]
            return [frozenset((node.Id, d) for node in part for d in range(3)) for part in parts]

        def knot_line_cells(key, Q_key, key_index, conds):
            """Shell cells for conditions on a knot line, if the trimming curve removes the knot span they belong to.

            Q_e is zero on the basis functions that differ between the two sides of the knot line. Only the dofs with nonzero
            entries in Q_e are kept, and the cell on the other side of the knot line, which contains them, is used.
            """
            row = sum(np.abs(Q).max(axis=1) for Q in Q_key.values())
            active = frozenset(eq for eq, i in key_index.items() if row[i] > 1e-10 * row.max())
            chosen = []
            for part in part_ids(conds[0]):
                a_part = active & part
                if not a_part:
                    continue
                candidates = [ck for ck in cells_touching(a_part) if a_part <= ck]
                if not candidates:
                    raise RuntimeError("element-wise Nitsche stabilization: no shell knot span contains the dofs of a boundary knot span")
                best = max(len(ck & key) for ck in candidates)
                chosen += [ck for ck in candidates if len(ck & key) == best and ck not in chosen]
            new_key = frozenset().union(*chosen)
            index = {eq: i for i, eq in enumerate(sorted(new_key))}
            loc_new = [index[eq] for eq in sorted(active)]
            loc_old = [key_index[eq] for eq in sorted(active)]
            Qs = {}
            for bl, Q in Q_key.items():
                Qs[bl] = np.zeros((len(index), len(index)))
                Qs[bl][np.ix_(loc_new, loc_new)] = Q[np.ix_(loc_old, loc_old)]
            return chosen, new_key, index, Qs

        # corner conditions (weight zero) in a knot span without other conditions
        orphans = []
        for key, conds in groups.items():
            elems = [ck for ck in cells_touching(key) if ck <= key]   # adjacent shell knot spans
            covered = set().union(*elems) if elems else set()
            if covered != set(key):
                key_index = {eq: i for i, eq in enumerate(sorted(key))}
                Q_key = {bl: assemble(conds, bl, key_index) for bl in build_levels}
                if max(np.abs(Q).max() for Q in Q_key.values()) == 0.0:
                    orphans.append((key, conds))
                    continue
                elems, key, index, Qs = knot_line_cells(key, Q_key, key_index, conds)
            else:
                index = {eq: i for i, eq in enumerate(sorted(key))}
                Qs = {build_level: assemble(conds, build_level, index) for build_level in build_levels}
            K = assemble(elems, 0, index)
            factors = {}
            for build_level in build_levels:
                factors[build_level] = scale * lambda_max(Qs[build_level], K) if np.abs(Qs[build_level]).max() > 0.0 else 0.0
            computed.append((conds, factors))
            group_keys.append(key)

        for key, conds in orphans:
            # corner conditions take the parameters of the knot span with the most common dofs
            i_best = max(range(len(group_keys)), key=lambda i: len(group_keys[i] & key))
            computed.append((conds, computed[i_best][1]))

        for conds, factors in computed:
            for c in conds:
                c.SetValue(IGA.NITSCHE_STABILIZATION_FACTOR, factors[2])
                c.SetValue(IGA.NITSCHE_STABILIZATION_ROTATION_FACTOR, factors[3])
                if 4 in factors:
                    c.SetValue(IGA.NITSCHE_STABILIZATION_FACTOR_T3, factors[4])
        pi.SetValue(IGA.BUILD_LEVEL, 0)

    def ExecuteInitializeSolutionStep(self):
        # Get the model parts which divide the problem
        current_process_info = self.model_part.ProcessInfo

        if self.params["compute_stabilization_factor"].GetBool() and self.params["element_wise"].GetBool():
            # computed once in the undeformed state, both matrices can become indefinite in a deformed state
            if getattr(self, "_factors_computed", False):
                return
            self._ComputeElementWiseFactors()
            self._factors_computed = True
            return

        if(self.params["compute_stabilization_factor"].GetBool()):
            # Compute the eigen values
            eigen_linear_solver = eigen_solver_factory.ConstructSolver(self.params["eigen_system_settings"])
            builder_and_solver = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(eigen_linear_solver)
            eigen_scheme = IGA.EigensolverNitscheStabilizationScheme()
            eigen_solver = IGA.EigensolverNitscheStabilizationStrategy(self.model_part, eigen_scheme, builder_and_solver)
            eigen_solver.Solve()

            # Compute the Nitsche stabilization factor
            eigenvalue_nitsche_stabilization_vector = current_process_info.GetValue(IGA.EIGENVALUE_NITSCHE_STABILIZATION_VECTOR)
            nitsche_stabilization_factor= eigenvalue_nitsche_stabilization_vector[eigenvalue_nitsche_stabilization_vector.Size()-1]*4*self.params["number_of_conditions"].GetDouble()

            eigenvalue_nitsche_stabilization_rotation_vector = current_process_info.GetValue(IGA.EIGENVALUE_NITSCHE_STABILIZATION_ROTATION_VECTOR)
            # the power iteration finds the eigenvalue with the largest magnitude, which can be negative
            nitsche_stabilization_rotation_factor= abs(eigenvalue_nitsche_stabilization_rotation_vector[eigenvalue_nitsche_stabilization_rotation_vector.Size()-1])*4*self.params["number_of_conditions"].GetDouble()

            # out-of-plane displacement, only used by the support condition
            eigenvalue_nitsche_stabilization_t3_vector = current_process_info.GetValue(IGA.EIGENVALUE_NITSCHE_STABILIZATION_T3_VECTOR)
            nitsche_stabilization_factor_t3 = abs(eigenvalue_nitsche_stabilization_t3_vector[eigenvalue_nitsche_stabilization_t3_vector.Size()-1])*4*self.params["number_of_conditions"].GetDouble()
        else:
            prop = next(iter(self.model_part_condition.Properties))
            nitsche_stabilization_factor = prop.GetValue(IGA.PENALTY_FACTOR)
            nitsche_stabilization_rotation_factor = prop.GetValue(IGA.PENALTY_ROTATION_FACTOR)
            nitsche_stabilization_factor_t3 = nitsche_stabilization_factor

        # Set the Nitsche stabilization factor
        for prop in self.model_part_condition.Properties:
            prop.SetValue(IGA.NITSCHE_STABILIZATION_FACTOR, nitsche_stabilization_factor)
            prop.SetValue(IGA.NITSCHE_STABILIZATION_ROTATION_FACTOR, nitsche_stabilization_rotation_factor)
            prop.SetValue(IGA.NITSCHE_STABILIZATION_FACTOR_T3, nitsche_stabilization_factor_t3)

        # Reset BUILD_LEVEL to calculate the continuity enforcement matrix in coupling Nitsche condition
        self.model_part_condition.ProcessInfo.SetValue(IGA.BUILD_LEVEL,0)

    def _auxiliar_eigen_settings(self, solver_type):
        """ This method returns the settings for the eigenvalues computations

        Keyword arguments:
        self -- It signifies an instance of a class.
        """
        if solver_type == "feast":
            eigen_system_settings = KratosMultiphysics.Parameters("""
            {
                "eigen_system_settings" : {
                    "solver_type"           : "feast",
                    "echo_level"            : 0,
                    "tolerance"             : 1e-10,
                    "symmetric"             : true,
                    "e_min"                 : 0.0,
                    "e_max"                 : 1.0e20,
                    "number_of_eigenvalues" : 1,
                    "subspace_size"         : 1
                }
            }
            """)
        elif solver_type == "eigen_eigensystem":
            eigen_system_settings = KratosMultiphysics.Parameters("""
            {
                "eigen_system_settings" : {
                    "solver_type"       : "eigen_eigensystem",
                    "max_iteration"         : 1000,
                    "tolerance"             : 1e-9,
                    "number_of_eigenvalues" : 2,
                    "echo_level"            : 4
                }
            }
            """)
            # eigen_system_settings["eigen_system_settings"]["solver_type"].SetString(solver_type)
        elif solver_type == "spectra_sym_g_eigs_shift":
            eigen_system_settings = KratosMultiphysics.Parameters("""
            {
                "eigen_system_settings" : {
                    "solver_type"       : "spectra_sym_g_eigs_shift",
                    "number_of_eigenvalues": 3,
                    "max_iteration": 1000,
                    "echo_level": 4
                }
            }
            """)
        return eigen_system_settings