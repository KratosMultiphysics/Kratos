"""Explicit adapters for Kratos ModelPart geometry and a single assembled tangent."""

import json
import math
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import KratosMultiphysics as KM

_CORNER_COUNTS = {
    "Triangle2D6": 3,
    "Quadrilateral2D8": 4,
    "Quadrilateral2D9": 4,
    "Tetrahedra3D10": 4,
    "Hexahedra3D20": 8,
    "Hexahedra3D27": 8,
}


def _check(part):
    if part.NumberOfMasterSlaveConstraints():
        raise ValueError("Eliminate master-slave constraints before export")
    if part.GetCommunicator().GetDataCommunicator().IsDistributed():
        raise ValueError("Gather the complete mesh before export")
    dim = part.ProcessInfo[KM.DOMAIN_SIZE]
    if dim not in (2, 3):
        raise ValueError("Set DOMAIN_SIZE to 2 or 3 before export")
    return dim


def _nodes(part, dim):
    return [[p.Id, *[p.X0, p.Y0, p.Z0][:dim]] for p in part.Nodes]


def quadrature(geometry, weights):
    """Per-geometry basis for dynamic shapes, using unscaled integration weights."""
    if len(weights) != geometry.IntegrationPointsNumber():
        raise ValueError("Expected one weight for each integration point")
    local = geometry.LocalSpaceDimension()
    values = geometry.ShapeFunctionsValues()
    points = []
    for q, weight in enumerate(weights):
        gradients = geometry.ShapeFunctionDerivatives(1, q) if local else None
        row = [weight]
        for i in range(len(geometry)):
            row.append(values[q, i])
            row.extend(gradients[i, j] for j in range(local))
        points.append(row)
    return {
        "geometry": "Custom",
        "nodes": len(geometry),
        "local": local,
        "points": points,
    }


def from_model_part(
    part,
    properties,
    stages,
    *,
    fixed=(),
    weights=None,
    conditions_as_loads=False,
    block_options=None,
    axisymmetric=False,
    pressure_scale=1.0,
    vertical_axis=None,
):
    """Build a GPU-native model. Explicitly map property IDs, stages, loads and fixes."""
    dim = _check(part)
    if part.NumberOfConditions() and not conditions_as_loads:
        raise ValueError("Supply equivalent loads and set conditions_as_loads=True")
    groups = defaultdict(list)
    dynamic = []
    for entity in part.Elements:
        if not entity.IsActive():
            continue
        geometry = entity.GetGeometry()
        prop = entity.Properties.Id
        key = geometry.GetGeometryType().name.removeprefix("Kratos_")
        nodes = [node.Id for node in geometry]
        mixed = entity.Info().startswith("U-Pw small strain different order Element")
        if weights is not None and entity.Id in weights:
            if mixed:
                raise ValueError(
                    "Provide both shape tables for custom mixed-order quadrature"
                )
            dynamic.append(
                {
                    **quadrature(geometry, weights[entity.Id]),
                    "material": str(prop),
                    "connectivity": [nodes],
                }
            )
        else:
            groups[prop, key, mixed].append(nodes)
    blocks = [
        {
            "material": str(prop),
            "geometry": key,
            "connectivity": nodes,
            **({"pressure_interpolation": "corners"} if mixed else {}),
        }
        for (prop, key, mixed), nodes in groups.items()
    ]
    blocks = blocks + dynamic
    enabled = defaultdict(set)
    for block in blocks:
        prop = int(block["material"])
        card = properties[prop]
        if block_options and prop in block_options:
            if any(
                k in block and v != block[k] for k, v in block_options[prop].items()
            ):
                raise ValueError(
                    "Block options cannot replace geometry, material, interpolation or connectivity"
                )
            block.update(block_options[prop])
        if card["law"] == "operator":
            raise ValueError("Use linearized_system for arbitrary local operators")
        nodal = (
            [card["field"]]
            if card["law"] == "diffusion"
            else ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z")[:dim]
        )
        corners = block.get("pressure_interpolation") == "corners"
        if corners and (
            "hydraulics" not in card or block["geometry"] not in _CORNER_COUNTS
        ):
            raise ValueError(
                "A mixed-order element needs a supported corner basis and hydraulics"
            )
        for cell in block["connectivity"]:
            for node_id in cell:
                enabled[node_id].update(nodal)
            if "hydraulics" in card:
                count = _CORNER_COUNTS[block["geometry"]] if corners else len(cell)
                for node_id in cell[:count]:
                    enabled[node_id].add("WATER_PRESSURE")
    if not enabled:
        raise ValueError("No active elements")
    fields = (
        set.intersection(*enabled.values())
        if len(enabled) == part.NumberOfNodes()
        else set()
    )
    extras = [[i, k] for i, dofs in enabled.items() for k in dofs - fields]
    constraints = {tuple(item) for item in fixed}
    for i, dofs in enabled.items():
        node = part.GetNode(i)
        for field in dofs:
            variable = KM.KratosGlobals.GetVariable(field)
            if node.HasDofFor(variable) and node.IsFixed(variable):
                if node.GetSolutionStepValue(variable) != 0:
                    raise ValueError(
                        "Start at zero and pass nonzero prescribed values in stages"
                    )
                constraints.add((node.Id, field))
    beam_nodes = {
        node
        for block in blocks
        if properties[int(block["material"])]["law"] == "beam"
        for cell in block["connectivity"]
        for node in cell
    }
    return {
        "dimension": dim,
        "vertical_axis": dim - 1 if vertical_axis is None else vertical_axis,
        "axisymmetric": axisymmetric,
        "pressure_scale": pressure_scale,
        "nodes": _nodes(part, dim),
        "fields": sorted(fields),
        "extra_dofs": sorted(extras + [[i, "BENDING_MOMENT"] for i in beam_nodes]),
        "materials": {str(k): v for k, v in properties.items()},
        "blocks": blocks,
        "fixed": sorted(constraints),
        "stages": stages,
    }


def linearized_system(part):
    """Export one static correction. Kratos evaluates local systems on the CPU once.

    The caller initializes the elements and conditions beforehand. Nonlinear updates
    and time-integration scheme contributions are outside this adapter.
    """
    dim = _check(part)
    rhs = defaultdict(float)
    fixed = set()
    blocks, materials = [], {}
    for entities in (part.Elements, part.Conditions):
        for entity in entities:
            if not entity.IsActive():
                continue
            dofs = entity.GetDofList(part.ProcessInfo)
            if not dofs:
                raise ValueError(f"Missing DOF list for entity {entity.Id}")
            lhs, force = KM.Matrix(), KM.Vector()
            entity.CalculateLocalSystem(lhs, force, part.ProcessInfo)
            n = len(dofs)
            if (lhs.Size1(), lhs.Size2(), len(force)) != (n, n, n):
                raise ValueError(f"Local system size mismatch for entity {entity.Id}")
            keys = [(dof.Id(), dof.GetVariable().Name()) for dof in dofs]
            nodes = list(dict.fromkeys(key[0] for key in keys))
            for i, dof in enumerate(dofs):
                rhs[keys[i]] += force[i]
                if dof.IsFixed():
                    fixed.add(keys[i])
            tag = str(len(materials))
            materials[tag] = {
                "law": "operator",
                "matrix": [[lhs[i, j] for j in range(n)] for i in range(n)],
            }
            blocks.append(
                {
                    "geometry": "Custom",
                    "nodes": len(nodes),
                    "connectivity": [nodes],
                    "material": tag,
                    "local_dofs": [
                        [nodes.index(node), variable] for node, variable in keys
                    ],
                }
            )
    return {
        "dimension": dim,
        "nodes": _nodes(part, dim),
        "fields": [],
        "extra_dofs": sorted(rhs),
        "fixed": sorted(fixed),
        "blocks": blocks,
        "materials": materials,
        "stages": [
            {
                "name": "Linearized equilibrium",
                "loads": [[*key, val] for key, val in rhs.items() if val],
                "relative_tolerance": 1.0e-5,
                "absolute_tolerance": 0.0,
            }
        ],
    }


def solve_model_part(
    part,
    executable,
    properties,
    stages,
    *,
    bits=32,
    batch=8,
    refinements=2,
    linear_solver="direct",
    backend="vulkan",
    **options,
):
    """Run a fresh analysis and write back converged primary nodal fields.

    This is a terminal result import. Restart state remains under the ownership
    of the material implementation that produced it. No Kratos time-integration history is synthesized.
    """
    if backend not in ("vulkan", "cuda", "metal", "cpu") or bits not in (32, 64):
        raise ValueError("Choose CPU, Metal, CUDA or Vulkan with 32 or 64 bits")
    if backend == "metal" and bits != 32:
        raise ValueError("Metal on Apple Silicon requires FP32")
    if linear_solver not in ("direct", "bicgstab"):
        raise ValueError("Choose direct or bicgstab")
    case = from_model_part(part, properties, stages, **options)
    case["linear_solver"] = linear_solver
    active_nodes = {
        n for block in case["blocks"] for cell in block["connectivity"] for n in cell
    }
    targets = {}
    dofs = defaultdict(set)
    for i in active_nodes:
        dofs[i].update(case["fields"])
    for i, field in case["extra_dofs"]:
        if field != "BENDING_MOMENT":
            dofs[i].add(field)
    for i, names in dofs.items():
        node = part.GetNode(i)
        for field in names:
            variable = KM.KratosGlobals.GetVariable(field)
            if not node.HasSolutionStepValue(variable):
                raise ValueError(f"Node {i} missing solution step variable {field}")
            if node.GetSolutionStepValue(variable) != 0:
                raise ValueError("A fresh run requires zero initial primary fields")
            targets[i, field] = (node, variable)
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "model.json"
        output = Path(directory) / "result.json"
        source.write_text(json.dumps(case, allow_nan=False, separators=(",", ":")))
        command = [str(executable), str(source), str(output)]
        if backend != "cpu":
            command.extend([str(bits), str(batch)])
        command.append(str(refinements))
        run = subprocess.run(command, text=True, capture_output=True, check=False)
        if run.returncode:
            raise RuntimeError(run.stdout + run.stderr)
        result = json.loads(output.read_text())
    if (
        not result["success"]
        or result["completed"] != len(stages)
        or result["precision"] != bits
        or result["linear_solver"] != linear_solver
        or (backend == "cpu" and result["device"] != "OpenMP CPU")
        or (backend != "cpu" and result.get("backend", "vulkan") != backend)
    ):
        raise RuntimeError(
            "Incomplete analysis or inconsistent backend, precision or linear solver"
        )
    values = {(i, k): x for i, k, x, _ in result["fields"] if (i, k) in targets}
    if values.keys() != targets.keys() or not all(
        math.isfinite(x) for x in values.values()
    ):
        raise RuntimeError("Invalid nodal result")
    for key, (node, variable) in targets.items():
        node.SetSolutionStepValue(variable, values[key])
    result["log"] = run.stdout + run.stderr
    return result
