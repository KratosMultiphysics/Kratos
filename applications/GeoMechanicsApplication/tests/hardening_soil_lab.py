"""Homogeneous mixed-order triaxial and oedometer analyses in kPa and m."""

import json
import tempfile
from math import floor, isfinite, pi
from pathlib import Path
from statistics import fmean

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.StructuralMechanicsApplication as Structural
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis


INPUTS = Path(__file__).resolve().parent / "test_element_lab" / "hardening_soil" / "laboratory"


def _check_finite(vectors):
    if not all(isfinite(value) for vector in vectors for value in vector):
        raise ValueError("Nonfinite laboratory result")


def _average_and_spread(vectors):
    """Check uniformity, equality of radial components and absence of shear."""
    _check_finite(vectors)
    mean = [fmean(values) for values in zip(*vectors)]
    radial = 0.5 * (mean[0] + mean[2])
    expected = [radial, mean[1], radial] + [0.0] * (len(mean) - 3)
    spread = max(abs(a - b) for vector in vectors for a, b in zip(vector, expected))
    return -radial, -mean[1], spread


class LaboratoryStage(GeoMechanicsAnalysis):
    """Equilibrium or loading stage of a homogeneous unit specimen."""

    def __init__(self, model, parameters, controls, strain_control, oedometer):
        self.equilibrate = not model.HasModelPart("PorousDomain")
        super().__init__(model, parameters)
        self.controls = controls
        self.strain_control = strain_control
        self.oedometer = oedometer
        self.samples = []

    def ModifyInitialGeometry(self):
        soil = self.model["PorousDomain.Soil"]
        self.axisymmetric = soil.ProcessInfo[Kratos.DOMAIN_SIZE] == 2
        properties = soil.Elements[1].Properties
        get_variable = Kratos.KratosGlobals.GetVariable
        drainage = properties[get_variable("GEO_DRAINAGE_TYPE")]
        if drainage not in ("CONSTANT_PW_FIELD", "FULLY_COUPLED"):
            raise ValueError("Use CONSTANT_PW_FIELD or FULLY_COUPLED")
        self.coupled = drainage == "FULLY_COUPLED"
        if self.coupled:
            n = properties[Kratos.POROSITY]
            biot = get_variable("BIOT_COEFFICIENT")
            if not properties.Has(biot) or properties[biot] != 1.0:
                raise ValueError("The sealed test requires a unit Biot coefficient")
            self.storage = ((1 - n) / properties[get_variable("BULK_MODULUS_SOLID")]
                            + n / properties[get_variable("BULK_MODULUS_FLUID")])

        cell_table = soil.GetTable(1)
        cell_table.Clear()
        self.axial_table = Kratos.PiecewiseLinearTable()
        for i, (cell, axial) in enumerate(self.controls):
            cell_table.AddRow(self.start_time + i, 0.0 if self.oedometer else cell)
            self.axial_table.AddRow(self.start_time + i, axial)

        for node in soil.Nodes:
            if node.X0 == 0 or self.oedometer:
                node.Fix(Kratos.DISPLACEMENT_X)
            if not self.axisymmetric and (node.Z0 == 0 or self.oedometer):
                node.Fix(Kratos.DISPLACEMENT_Z)
            if node.Y0 == 0 or self.strain_control:
                node.Fix(Kratos.DISPLACEMENT_Y)
            if self.coupled and not self.equilibrate:
                node.Free(Kratos.WATER_PRESSURE)
            else:
                node.Fix(Kratos.WATER_PRESSURE)

        if self.oedometer:
            # A rigid loading plate transmits a prescribed resultant. At
            # complete unloading the released surface has no shear stiffness
            # to restrain differential vertical motion of its nodes.
            part = self.GetComputingModelPart()
            top = [node for node in part.Nodes if node.Y0 == 1.0]
            for index, node in enumerate(top[1:], 1):
                part.CreateNewMasterSlaveConstraint(
                    "LinearMasterSlaveConstraint", index, top[0], Kratos.DISPLACEMENT_Y,
                    node, Kratos.DISPLACEMENT_Y, 1.0, 0.0)

        if not self.equilibrate and not self.axisymmetric and not self.oedometer:
            # A tied plastic edge allows stress-neutral transverse distortion.
            # In the homogeneous test use a single unknown radial displacement.
            part = self.GetComputingModelPart()
            master = part.Nodes[2]
            index = 1
            for node in part.Nodes:
                components = ((Kratos.DISPLACEMENT_X, node.X0), (Kratos.DISPLACEMENT_Z, node.Z0))
                for component, weight in components:
                    if weight == 0 or (node.Id == master.Id and component == Kratos.DISPLACEMENT_X):
                        continue
                    part.CreateNewMasterSlaveConstraint(
                        "LinearMasterSlaveConstraint", index, master, Kratos.DISPLACEMENT_X,
                        node, component, weight, 0.0)
                    index += 1

        if self.equilibrate:
            radial, vertical = self.controls[0]
            stress = [-radial, -vertical, -radial] + [0.0] * (1 if self.axisymmetric else 3)
            settings = Kratos.Parameters()
            settings.AddEmptyValue("value").SetVector(Kratos.Vector(stress))
            Geo.ApplyInitialUniformStressField(soil, settings).ExecuteInitialize()

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        part = self.GetComputingModelPart()
        axial = self.axial_table.GetValue(part.ProcessInfo[Kratos.TIME])
        for node in part.Nodes:
            if self.strain_control:
                # Enforce homogeneous axial strain even at the strength plateau.
                node.SetSolutionStepValue(Kratos.DISPLACEMENT_Y, -axial * node.Y0)
            if node.Y0 != 1:
                continue
            # Use a different load variable on the platen and the sides. The top
            # line load includes the circumference of each axisymmetric ring.
            if self.axisymmetric:
                variable, factor = Structural.LINE_LOAD_Y, 2 * pi * node.X0
            else:
                variable, factor = Structural.SURFACE_LOAD_Y, 1.0
            node.SetSolutionStepValue(variable, 0.0 if self.strain_control else -factor * axial)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        part = self.GetComputingModelPart()
        info = part.ProcessInfo
        time = info[Kratos.TIME]
        # Land exactly on each prescribed state after an adaptive cutback.
        self.delta_time = min(self.delta_time, floor(time) + 1 - time)
        if time != floor(time):
            return

        values = part.Elements[1].CalculateOnIntegrationPoints
        stresses = values(Kratos.CAUCHY_STRESS_VECTOR, info)
        radial, vertical, stress_spread = _average_and_spread(stresses)
        strain = Kratos.KratosGlobals.GetVariable("ENGINEERING_STRAIN_VECTOR")
        lateral, axial, strain_spread = _average_and_spread(values(strain, info))
        volume = axial + 2 * lateral
        pressures = [-node.GetSolutionStepValue(Kratos.WATER_PRESSURE) for node in part.Nodes]
        excess = fmean(pressures)
        totals = values(Kratos.KratosGlobals.GetVariable("TOTAL_STRESS_VECTOR"), info)
        if len(totals) != len(stresses):
            raise ValueError("Inconsistent total and effective stress counts")
        _check_finite(totals)
        pressure_error = max(abs(total[i] - effective[i] + (excess if i < 3 else 0))
                             for total, effective in zip(totals, stresses)
                             for i in range(len(effective)))
        history = values(Geo.STATE_VARIABLES, info)
        _check_finite(history)
        gamma = fmean(state[0] for state in history)
        cap = fmean(state[1] for state in history)
        reaction = sum(node.GetSolutionStepValue(Kratos.REACTION_Y)
                       for node in part.Nodes if node.Y0 == 0)
        stress = reaction / (pi if self.axisymmetric else 1.0)
        _check_finite((pressures, [stress]))
        cell, target = self.controls[int(time - self.start_time)]
        self.samples.append({
            "axial_pct": 100 * axial, "volume_pct": 100 * volume,
            "radial_kpa": radial, "vertical_kpa": vertical, "excess_kpa": excess,
            "gamma": gamma, "pc_kpa": cap, "pressure_error_kpa": pressure_error,
            "stress_spread_kpa": stress_spread, "strain_spread": strain_spread,
            "pressure_spread_kpa": max(pressures) - min(pressures),
            "cell_error_kpa": 0.0 if self.oedometer else radial + excess - cell,
            "vertical_error_kpa": vertical + excess - stress,
            "load_error_kpa": 0.0 if self.strain_control else stress - target,
            "water_error": volume - self.storage * excess if self.coupled else 0.0,
            "iterations": info[Kratos.NL_ITERATION_NUMBER]
        })


def _run_stages(material_file, dimension, initial_stress, controls, oedometer):
    """Equilibrate effective stress, then apply (total cell, axial) controls.

    Compression is positive. Each axial target is a cumulative strain fraction
    or a total stress in kPa. The oedometer restrains lateral motion instead of
    applying a cell pressure. The first returned sample is the equilibrium datum.
    """
    if dimension not in (2, 3) or not controls:
        raise ValueError("Supply dimension 2 or 3 and at least one control point")
    folder = INPUTS
    parameters = Kratos.Parameters((folder / "ProjectParameters.json").read_text(encoding="utf-8"))
    solver = parameters["solver_settings"]
    solver["domain_size"].SetInt(dimension)
    mesh = {2: "axisymmetric", 3: "three_dimensional"}[dimension]
    solver["model_import_settings"]["input_filename"].SetString(str(folder / mesh))
    solver["material_import_settings"]["materials_filename"].SetString(str(material_file))
    model = Kratos.Model()
    problem = parameters["problem_data"]
    problem["start_time"].SetDouble(-1.0)
    problem["end_time"].SetDouble(0.0)
    initial = LaboratoryStage(model, parameters.Clone(), [initial_stress] * 2, False, False)
    initial.Run()

    problem["start_time"].SetDouble(0.0)
    problem["end_time"].SetDouble(len(controls))
    datum = initial_stress[0], initial_stress[1] if oedometer else 0.0
    # The staged analysis reuses all properties at the second stage.
    material_file.write_text('{"properties": []}', encoding="utf-8")
    loading = LaboratoryStage(model, parameters, [datum, *controls], not oedometer, oedometer)
    loading.Run()
    if len(loading.samples) != len(controls):
        raise RuntimeError("A prescribed loading state was skipped")
    return initial.samples + loading.samples


def _material(name, dimension, sealed=False, bulk_factor=1.0, floor_kpa=None):
    inputs = INPUTS / f"MaterialParameters{name}.json"
    data = json.loads(inputs.read_text(encoding="utf-8"))
    material = data["properties"][0]["Material"]
    if dimension == 3:
        law = material["constitutive_law"]
        law["name"] = law["name"].replace("PlaneStrain", "3D")
    variables = material["Variables"]
    if sealed:
        for phase in ("FLUID", "SOLID"):
            variables[f"BULK_MODULUS_{phase}"] *= bulk_factor
    else:
        variables["GEO_DRAINAGE_TYPE"] = "CONSTANT_PW_FIELD"
    if floor_kpa is not None:
        variables["GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS"] = -floor_kpa
    return data


def _run(data, dimension, initial, controls, oedometer):
    with tempfile.TemporaryDirectory() as directory:
        filename = Path(directory) / "MaterialParameters.json"
        filename.write_text(json.dumps(data), encoding="utf-8")
        return _run_stages(filename, dimension, initial, controls, oedometer)


def run_triaxial(name, cell, controls, *, dimension=2, initial_q=0.0, sealed=False,
                 bulk_factor=1.0, floor_kpa=None):
    """Start at effective confinement cell, then impose (total cell, axial strain)."""
    material = _material(name, dimension, sealed, bulk_factor, floor_kpa)
    return _run(material, dimension, (cell, cell + initial_q), controls, False)


def run_oedometer(name, levels, *, initial=0.0, dimension=2):
    """Start on the virgin K0 ray and impose vertical stress with fixed lateral strain."""
    material = _material(name, dimension)
    k0 = material["properties"][0]["Material"]["Variables"]["K0_NC"]
    controls = [(0.0, level) for level in levels]
    return _run(material, dimension, (k0 * initial, initial), controls, True)
