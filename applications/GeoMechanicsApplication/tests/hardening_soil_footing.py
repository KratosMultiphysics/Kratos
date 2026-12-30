"""Drained quarter model of the Texas A&M North footing (m, kN, s)."""

import argparse
import csv
import json
import math
import tempfile
from contextlib import nullcontext
from pathlib import Path
from time import perf_counter

import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as Structural
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_U_Pw_solver import UPwSolver
from KratosMultiphysics.GeoMechanicsApplication import ProcessUtilities

from hardening_soil_lab import INPUTS


HALF_WIDTH = 3.004 / 2
EMBEDMENT = 0.762
WATER_TABLE = 4.9
SAND_DEPTH = 11.0
GRAVITY = 9.81
SAND_UNIT_WEIGHT = 15.65
SATURATED_UNIT_WEIGHT = GRAVITY * (2.66 + 0.75) / (1.0 + 0.75)
CLAY_UNIT_WEIGHT = 20.0
OVERBURDEN = EMBEDMENT * SAND_UNIT_WEIGHT
FOOTING_PRESSURE = 24.0 * 1.219


def graded_coordinates(start, end, spacing):
    # Grow by 60% away from the foundation, merging a short last interval.
    coordinates = []
    while start + 1.5 * spacing < end:
        start += spacing
        coordinates.append(start)
        spacing *= 1.6
    return coordinates + [end]


def generate_mesh(domain, divisions, extent, bottom, refine_depth):
    """Use uniform cells under the plate and grade towards the far boundaries."""
    xy = [HALF_WIDTH * (i / divisions) for i in range(divisions + 1)]
    edge_size = HALF_WIDTH / divisions
    xy += graded_coordinates(HALF_WIDTH, extent, edge_size)
    levels = [EMBEDMENT] + graded_coordinates(EMBEDMENT, WATER_TABLE, edge_size)
    # Keep horizontal interfaces at nodes. Check deep layers separately by bisection.
    for boundary, spacing in ((SAND_DEPTH, 1.9), (bottom, 3.5)):
        for depth in graded_coordinates(levels[-1], boundary, spacing):
            if refine_depth:
                levels.append((levels[-1] + depth) / 2)
            levels.append(depth)
    sand = domain.CreateSubModelPart("Sand")
    clay = domain.CreateSubModelPart("Clay")
    footing = domain.CreateSubModelPart("Footing")
    exterior = domain.CreateSubModelPart("Surcharge")
    props = domain.CreateNewProperties(0)
    nodes = {}
    for k, depth in enumerate(levels):
        for j, y in enumerate(xy):
            for i, x in enumerate(xy):
                node = domain.CreateNewNode(len(nodes) + 1, x, y, -depth)
                nodes[i, j, k] = node.Id

    for k, depth in enumerate(levels[:-1]):
        soil = sand if depth < SAND_DEPTH else clay
        for i in range(len(xy) - 1):
            for j in range(len(xy) - 1):
                corners = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
                ids = [nodes[a, b, c] for c in (k + 1, k) for a, b in corners]
                soil.AddNodes(ids)
                soil.CreateNewElement("UPwSmallStrainElement3D8N",
                                      domain.NumberOfElements() + 1, ids, props)
                # Use distinct nodal variables for the pressure jump at the common edge.
                if depth == EMBEDMENT and max(i, j) < divisions:
                    footing.AddNodes(ids[4:])
                    footing.CreateNewCondition("UPwNormalFaceLoadCondition3D4N",
                                               domain.NumberOfConditions() + 1, ids[4:], props)
                elif depth == EMBEDMENT:
                    exterior.AddNodes(ids[4:])
                    exterior.CreateNewCondition("UPwFaceLoadCondition3D4N",
                                                domain.NumberOfConditions() + 1, ids[4:], props)


def material_parameters(stage, floor, grading_depth):
    """Establish gravity elastically, then change only the sand law."""
    if stage in ("Place", "Load") or (stage == "Excavate" and grading_depth > 0.0):
        return {"properties": []}

    card = json.loads((INPUTS / "MaterialParametersTexas.json").read_text(encoding="utf-8"))
    sand = card["properties"][0]["Material"]["Variables"]
    porosity = sand["POROSITY"]
    common = {
        "GEO_DRAINAGE_TYPE": "CONSTANT_PW_FIELD", "K0_MAIN_DIRECTION": 2,
        "DENSITY_WATER": 1.0, "BULK_MODULUS_SOLID": 3.6e7, "BIOT_COEFFICIENT": 1.0,
        "RETENTION_LAW": "SaturatedBelowPhreaticLevelLaw", "SATURATED_SATURATION": 1.0,
        "MINIMUM_RELATIVE_PERMEABILITY": 1.e-4,
    }
    solid = sand["DENSITY_SOLID"]
    sand.update(common)
    sand["RESIDUAL_SATURATION"] = (SAND_UNIT_WEIGHT / GRAVITY - solid * (1 - porosity)) / porosity
    clay = {
        **common, "POROSITY": 0.38, "DENSITY_SOLID": (CLAY_UNIT_WEIGHT / GRAVITY - 0.38) / 0.62,
        "RESIDUAL_SATURATION": 0.0, "K0_NC": 0.5, "YOUNG_MODULUS": 100000.0, "POISSON_RATIO": 0.3,
    }
    linear_law = "GeoIncrementalLinearElastic3DLaw"
    if stage == "K0":
        sand["YOUNG_MODULUS"] = sand["GEO_HS_EUR_REF"]
        sand["POISSON_RATIO"] = sand["POISSON_UNLOADING_RELOADING"]
        return {"properties": [
            {"model_part_name": "Domain.Sand", "properties_id": 1,
             "Material": {"constitutive_law": {"name": linear_law}, "Variables": sand}},
            {"model_part_name": "Domain.Clay", "properties_id": 2,
             "Material": {"constitutive_law": {"name": linear_law}, "Variables": clay}},
        ]}

    if floor is not None:
        sand["GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS"] = -floor
    return {"properties": [
        {"model_part_name": "Domain.Sand", "properties_id": 3,
         "Material": {"constitutive_law": {"name": "GeoHardeningSoilLaw3D"}, "Variables": sand}},
    ]}


def contact_pressure(stage, fraction):
    if stage == "Excavate":
        return OVERBURDEN * (1.0 - fraction)
    if stage == "Place":
        return FOOTING_PRESSURE * fraction
    return FOOTING_PRESSURE if stage == "Load" else OVERBURDEN


def project_parameters(stage, material_path, steps, threads):
    path = Path(__file__).with_name("test_hardening_soil_footing") / "ProjectParameters.json"
    project = json.loads(path.read_text(encoding="utf-8"))
    project["problem_data"].update(problem_name=stage, end_time=float(steps),
                                   number_of_threads=threads)
    material = project["solver_settings"]["material_import_settings"]
    material["materials_filename"] = str(material_path)
    processes = project["processes"]
    if stage != "K0":
        processes["auxiliary_process_list"].clear()
    cover, bed = processes["loads_process_list"]
    cover["Parameters"]["value"][2] = -OVERBURDEN
    bed["Parameters"]["value"][0] = contact_pressure(stage, 0.0)
    return Kratos.Parameters(json.dumps(project))


class FootingSolver(UPwSolver):
    """Request the standard step reduction when a trial leaves compression."""

    @staticmethod
    def _check_return_error(error):
        if "No admissible compressive shear/peak/cap return" not in str(error):
            raise error
        Kratos.Logger.PrintWarning("Footing", "Inadmissible trial stress. Reducing step.")

    def InitializeSolutionStep(self):
        # The residual criterion assembles the initial RHS before solving.
        self.rejected_predictor = False
        try:
            super().InitializeSolutionStep()
        except RuntimeError as error:
            self._check_return_error(error)
            self.rejected_predictor = True

    def SolveSolutionStep(self):
        if self.rejected_predictor:
            return False
        try:
            return super().SolveSolutionStep()
        except RuntimeError as error:
            self._check_return_error(error)
            return False


class FootingAnalysis(GeoMechanicsAnalysis):
    def _CreateSolver(self):
        settings = self.project_parameters["solver_settings"]
        ProcessUtilities.AddProcessesSubModelPartListToSolverSettings(
            self.project_parameters, settings)
        return FootingSolver(self.model, settings)

    def __init__(self, model, parameters, extent, bottom, step_mm, writer, grading_depth):
        super().__init__(model, parameters)
        self.stage = parameters["problem_data"]["problem_name"].GetString()
        self.extent = extent
        self.bottom = bottom
        self.step_mm = step_mm
        self.history = []
        self.grading_depth = grading_depth
        self.writer = writer
        self.datum = None

    def ModifyInitialGeometry(self):
        domain = self.model["Domain"]
        self.footing = domain.GetSubModelPart("Footing")
        self.base = []
        self.weights = []
        self.previous_increment = []
        for node in domain.Nodes:
            node.Fix(Kratos.WATER_PRESSURE)
            water_pressure = GRAVITY * min(0.0, node.Z + WATER_TABLE)
            node.SetSolutionStepValue(Kratos.WATER_PRESSURE, water_pressure)
            node.SetSolutionStepValue(Kratos.VOLUME_ACCELERATION_Z, -GRAVITY)
            if self.stage == "Load" and node.Z != -self.bottom:
                depth = -node.Z - EMBEDMENT
                distance = max(node.X - HALF_WIDTH, 0.)**2 + max(node.Y - HALF_WIDTH, 0.)**2
                weight = (1 - depth / (self.bottom - EMBEDMENT)) / (
                    1 + (distance + depth**2) / HALF_WIDTH**2)
                self.weights.append((node, weight))
            if node.Z == -self.bottom:
                node.Fix(Kratos.DISPLACEMENT_Z)
                self.base.append(node)
            if node.Z == -self.bottom or node.X in (0.0, self.extent):
                node.Fix(Kratos.DISPLACEMENT_X)
            if node.Z == -self.bottom or node.Y in (0.0, self.extent):
                node.Fix(Kratos.DISPLACEMENT_Y)
        if self.stage == "Load":
            for node in self.footing.Nodes:
                node.Fix(Kratos.DISPLACEMENT_Z)

    def _predict_displacement(self):
        # Smooth the first imposed increment into the free interior, then
        # extrapolate the last converged displacement increment. Only the
        # platen and support displacements are constrained in the solve.
        step = self.settlement - self.history[-1][0]
        if self.previous_increment:
            factor = step / (self.history[-1][0] - self.history[-2][0])
            for node, increment in self.previous_increment:
                base = node.GetSolutionStepValue(Kratos.DISPLACEMENT, 1)
                node.SetSolutionStepValue(Kratos.DISPLACEMENT, base + factor * increment)
        else:
            for node, weight in self.weights:
                base = node.GetSolutionStepValue(Kratos.DISPLACEMENT_Z, 1)
                node.SetSolutionStepValue(Kratos.DISPLACEMENT_Z, base - weight * 0.001 * step)

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        time = self.GetComputingModelPart().ProcessInfo[Kratos.TIME]
        fraction = time / self.end_time
        self.pressure = contact_pressure(self.stage, fraction)
        self.exterior_pressure = OVERBURDEN
        if self.grading_depth > 0.0 and self.stage in ("K0", "Grade"):
            # Establish the original cover, then lower the ground to the test elevation.
            remaining = 1.0 if self.stage == "K0" else 1.0 - fraction
            self.exterior_pressure += remaining * self.grading_depth * SAND_UNIT_WEIGHT
            self.pressure = self.exterior_pressure
            for node in self.model["Domain.Surcharge"].Nodes:
                node.SetSolutionStepValue(Structural.SURFACE_LOAD_Z, -self.exterior_pressure)

        # The first constrained step holds the post-placement displacement datum.
        self.settlement = self.step_mm * max(0.0, time - 1.0) if self.stage == "Load" else 0.0
        if self.stage == "Load" and self.history:
            self._predict_displacement()
        for node in self.footing.Nodes:
            node.SetSolutionStepValue(Kratos.NORMAL_CONTACT_STRESS, self.pressure)
            if self.stage == "Load":
                node.SetSolutionStepValue(Kratos.DISPLACEMENT_Z, -0.001 * self.settlement)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        if self.stage == "Load":
            # Cutbacks elsewhere in a step must not skip the regular reporting grid.
            time = self.GetComputingModelPart().ProcessInfo[Kratos.TIME]
            self.delta_time = min(self.delta_time, math.floor(time) + 1.0 - time)
        support = sum(node.GetSolutionStepValue(Kratos.REACTION_Z) for node in self.base)
        reaction = 0.0
        if self.stage == "Load":
            reaction = -sum(n.GetSolutionStepValue(Kratos.REACTION_Z) for n in self.footing.Nodes)
        # Include the cover represented by a surcharge and replace it below the footing.
        body = self.extent**2 * (
            WATER_TABLE * SAND_UNIT_WEIGHT
            + (SAND_DEPTH - WATER_TABLE) * SATURATED_UNIT_WEIGHT
            + (self.bottom - SAND_DEPTH) * CLAY_UNIT_WEIGHT
        )
        expected = body + self.extent**2 * (self.exterior_pressure - OVERBURDEN)
        expected += HALF_WIDTH**2 * (self.pressure - self.exterior_pressure)
        imbalance = 4 * (support - expected - reaction)
        if self.stage == "Load":
            if self.datum is None:
                self.datum = reaction
            row = (self.settlement, 4 * (reaction - self.datum), imbalance)
            if self.history and self.settlement > self.history[-1][0]:
                self.previous_increment = [
                    (node, node.GetSolutionStepValue(Kratos.DISPLACEMENT)
                     - node.GetSolutionStepValue(Kratos.DISPLACEMENT, 1))
                    for node, _ in self.weights]
            self.history.append(row)
            if self.writer is not None:
                self.writer.writerow(row)
        Kratos.Logger.PrintInfo(self.stage, f"Full reaction {4 * reaction} kN, "
                                           f"vertical residual {imbalance} kN")


def run_footing(divisions, extent, bottom, step_mm, settlement_mm,
                threads=1, floor=None, grading_depth=1.0, refine_depth=False, output=None):
    """Return settlement, incremental load and vertical residual in mm and kN."""
    lengths = (extent, bottom, step_mm, settlement_mm, grading_depth)
    if not all(map(math.isfinite, lengths)) or (floor is not None and not math.isfinite(floor)):
        raise ValueError("Mesh dimensions, displacements and stiffness floor must be finite.")
    if divisions < 1 or extent <= HALF_WIDTH or bottom <= SAND_DEPTH:
        raise ValueError("The mesh must contain the footing, surrounding sand and clay.")
    if grading_depth < 0.0:
        raise ValueError("Prior grading depth must be nonnegative.")
    if min(step_mm, settlement_mm, threads) <= 0 or (floor is not None and floor <= 0):
        raise ValueError("Step, settlement, thread count and stiffness floor must be positive.")

    model = Kratos.Model()
    domain = model.CreateModelPart("Domain")
    domain.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
    destination = output.open("w", encoding="utf-8", newline="") if output else nullcontext()
    with tempfile.TemporaryDirectory() as directory, destination as stream:
        writer = None
        if stream is not None:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("settlement_mm", "load_kN", "imbalance_kN"))
        path = Path(directory) / "MaterialParameters.json"
        # Keep the zero-motion datum separate even for sub-increment targets.
        step_mm = min(step_mm, settlement_mm)
        loading_steps = 1.0 + settlement_mm / step_mm
        stages = [("K0", 1)]
        if grading_depth > 0.0:
            stages.append(("Grade", 4))
        stages.extend([("Excavate", 8), ("Place", 16), ("Load", loading_steps)])
        for stage, steps in stages:
            materials = material_parameters(stage, floor, grading_depth)
            path.write_text(json.dumps(materials), encoding="utf-8")
            parameters = project_parameters(stage, path, steps, threads)
            analysis = FootingAnalysis(model, parameters, extent, bottom, step_mm, writer,
                                       grading_depth)
            if stage == "K0":
                generate_mesh(domain, divisions, extent, bottom, refine_depth)
                Kratos.Logger.PrintInfo(stage, f"{domain.NumberOfElements()} soil elements "
                                               f"and {domain.NumberOfNodes()} nodes")
            analysis.Run()
    return analysis.history


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=9, help="Cells per half-width")
    parser.add_argument("--extent", type=float, default=24.0, help="Model half-width (m)")
    parser.add_argument("--bottom", type=float, default=24.0, help="Base depth (m)")
    parser.add_argument("--step-mm", type=float, default=0.5)
    parser.add_argument("--settlement-mm", type=float, default=25.0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--floor", type=float, help="Override stiffness floor (kPa)")
    parser.add_argument("--refine-depth", action="store_true",
                        help="Bisect layers below the water table")
    parser.add_argument("--grading-depth", type=float, default=1.0,
                        help="Overburden removed prior to footing excavation (m)")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    rows = run_footing(**vars(args))
    settlement, force, imbalance = rows[-1]
    Kratos.Logger.PrintInfo("North", f"{force:.4f} kN at {settlement:.3f} mm, "
                                    f"imbalance {imbalance:.5g} kN "
                                    f"in {perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
