# Annex A: Practical Guide for Reproducing and Generating Two-Phase Flow (H2 / H2M) Benchmarks in Kratos Multiphysics

This annex provides a self-contained, reproducible workflow enabling any researcher or engineer—starting strictly from this thesis—to:

1. Build Kratos Multiphysics with the two-phase `PoromechanicsApplication` from source and execute the validated verification benchmarks.
2. Understand the exact anatomy of a two-phase hydraulic (`H2`) or coupled hydromechanical (`H2M`) simulation case.
3. Generate arbitrary new two-phase benchmarks from scratch, both manually and via an AI coding agent (e.g., Antigravity) using a standardized Master Prompt template and verification checklist.
4. Export and visualize field results (saturations, pore pressures, fluxes, and displacements) in **GiD** and **ParaView**.

All filenames, C++ classes, JSON keys, constitutive law names, and terminal commands documented herein have been directly verified against the Kratos Multiphysics repository on branch `poro/feature-two-phase-flow`.

---

## A.1 Environment Setup and Execution from Scratch

### A.1.1 Prerequisites

To compile and run the two-phase poromechanics solver, the following dependencies are required:

- **Git** (version control)
- **CMake** ($\ge 3.16$)
- **C++ Compiler** with C++17 and OpenMP support (e.g., Clang via Homebrew LLVM on macOS, or GCC $\ge 9$ on Linux)
- **Boost** C++ libraries (header-only/compiled, e.g., Boost 1.89.0)
- **Python 3** ($\ge 3.8$) with `numpy`, `pandas`, and `matplotlib` for pre- and post-processing scripts

### A.1.2 Cloning the Repository and Checking Out the Two-Phase Branch

Clone the official Kratos Multiphysics repository and switch to the development branch containing the two-phase flow implementation:

```bash
git clone https://github.com/KratosMultiphysics/Kratos.git
cd Kratos
git fetch origin
git checkout poro/feature-two-phase-flow
```

### A.1.3 Compiling `PoromechanicsApplication`

The two-phase flow solver requires compiling the Kratos core together with four applications:

1. `LinearSolversApplication` (provides `sparse_lu` and iterative linear solvers)
2. `StructuralMechanicsApplication` (solid mechanics base utilities)
3. `FluidDynamicsApplication` (fluid dynamics base utilities)
4. `PoromechanicsApplication` (contains the `U-Pl-Pg` elements, conditions, and saturation laws)

Compilation is managed through the repository's configuration script `scripts/configure.sh`. On macOS (Apple Silicon) or Linux, adapt the compiler, `BOOST_ROOT`, and `PYTHON_EXECUTABLE` variables in `scripts/configure.sh` to match your local installation:

```bash
#!/bin/bash
add_app () {
    export KRATOS_APPLICATIONS="${KRATOS_APPLICATIONS}$1;"
}

export CC=/path/to/clang       # or gcc on Linux
export CXX=/path/to/clang++    # or g++ on Linux

export KRATOS_SOURCE="$(pwd)"
export KRATOS_BUILD="${KRATOS_SOURCE}/build"
export KRATOS_APP_DIR="${KRATOS_SOURCE}/applications"
export KRATOS_BUILD_TYPE="Release"
export KRATOS_INSTALL_PYTHON_USING_LINKS=ON

export BOOST_ROOT="/path/to/boost"
export PYTHON_EXECUTABLE="$(which python3)"

# Required applications for two-phase Poromechanics
export KRATOS_APPLICATIONS=
add_app ${KRATOS_APP_DIR}/LinearSolversApplication
add_app ${KRATOS_APP_DIR}/StructuralMechanicsApplication
add_app ${KRATOS_APP_DIR}/FluidDynamicsApplication
add_app ${KRATOS_APP_DIR}/PoromechanicsApplication

# Configure with CMake
cmake -H"${KRATOS_SOURCE}" -B"${KRATOS_BUILD}/${KRATOS_BUILD_TYPE}" \
    -DUSE_EIGEN_MKL=OFF \
    -DKRATOS_GENERATE_PYTHON_STUBS=ON \
    -DKRATOS_BUILD_TESTING=OFF

# Build and install into bin/Release
cmake --build "${KRATOS_BUILD}/${KRATOS_BUILD_TYPE}" --target install -- -j$(nproc 2>/dev/null || sysctl -n hw.physicalcpu)
```

Execute the build from the root of the Kratos repository:

```bash
bash scripts/configure.sh
```

Upon completion, the compiled Python modules and shared libraries are installed in `bin/Release` and `bin/Release/libs`, respectively.

### A.1.4 Environment Variables and Verification Test Suite

Before running any Kratos Python script, expose the compiled libraries to your shell session:

```bash
# On macOS:
export PYTHONPATH="$(pwd)/bin/Release:$PYTHONPATH"
export DYLD_LIBRARY_PATH="$(pwd)/bin/Release/libs:$DYLD_LIBRARY_PATH"

# On Linux (replace DYLD_LIBRARY_PATH with LD_LIBRARY_PATH):
# export LD_LIBRARY_PATH="$(pwd)/bin/Release/libs:$LD_LIBRARY_PATH"
```

Verify the installation by running the full `PoromechanicsApplication` unit and regression test suite:

```bash
python3 applications/PoromechanicsApplication/tests/test_PoromechanicsApplication.py
```

A healthy installation executes all 8 tests defined in `applications/PoromechanicsApplication/tests/SmallTests.py`—including the two-phase benchmarks `McWhorter_test` and `two_phase_flow_porouslab_test`—and reports:

```text
----------------------------------------------------------------------
Ran 8 tests in 0.275s

OK
```

### A.1.5 Running a Validated Benchmark Step-by-Step

To reproduce one of the full-scale validation benchmarks (e.g., the coupled hydromechanical **Liakopoulos drainage test**), navigate to its example directory and run its driver script:

```bash
cd applications/PoromechanicsApplication/test_examples/Liakopoulos_Kratos
python3 run_liakopoulos.py
```

The simulation runs 283 adaptive time steps up to $t = 7200\text{ s}$ in approximately $2.6\text{ s}$ of CPU time and writes nodal snapshots (`kratos_snapshot_120s.csv`, `300s`, `4800s`, and `7200s`) directly into the working directory. Similarly, the other validated benchmarks in `applications/PoromechanicsApplication/test_examples/` can be executed directly:

- **Buckley–Leverett 1D (`H2`)**: `Buckley_Leverett_Kratos/run_buckley_leverett.py`
- **2D DNAPL Infiltration (`H2`)**: `DNAPL_Infiltration_2D_Kratos/run_dnapl.py`
- **Bjørnarå–Aker Benchmarks (`H2`)**: `Bjornara_Benchmarks_Kratos/run_bjornara.py`

---

## A.2 Anatomy of a Two-Phase Flow Case (H2 / H2M) in Kratos

Every two-phase simulation in `PoromechanicsApplication` consists of four coordinated files inside the case directory:

| File | Role |
| :--- | :--- |
| `MainKratos.py` (or `run_<case>.py`) | Python entry point that instantiates `KratosMultiphysics.Model` and runs `PoromechanicsAnalysis` (or a custom subclass with adaptive time stepping). |
| `<CaseName>.mdpa` | Kratos ModelPart ASCII file defining nodes, elements, boundary conditions, and `SubModelPart` groupings. |
| `PoroMaterials.json` | Material database assigning solid constitutive laws, fluid properties, and the two-phase saturation/relative permeability law to each `SubModelPart`. |
| `ProjectParameters.json` | Master simulation configuration: time stepping, solver (`poromechanics_U_Pl_Pg_solver`), nonlinear tolerances, boundary/initial conditions, and output processes. |

### A.2.1 Entry-Point Script (`MainKratos.py`)

For fixed time-step simulations, the minimal driver script is:

```python
import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.FluidDynamicsApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.PoromechanicsApplication

from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

if __name__ == "__main__":
    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = PoromechanicsAnalysis(model, parameters)
    simulation.Run()
```

For strongly nonlinear infiltration fronts requiring adaptive time stepping or custom initial profiles (such as hydrostatic pressure gradients), subclass `PoromechanicsAnalysis` and override `Initialize()` and `RunSolutionLoop()` (see `run_liakopoulos.py` or `run_dnapl.py`).

### A.2.2 Mesh and Topology File (`<CaseName>.mdpa`)

The `.mdpa` file defines the discrete geometry and assigns registered two-phase elements and conditions. Its canonical block structure is:

```text
Begin ModelPartData
End ModelPartData

Begin Properties 1
End Properties

Begin Nodes
  1  0.000000  0.000000  0.000000
  2  0.500000  0.000000  0.000000
  ...
End Nodes

Begin Elements UPlPgSmallStrainElement2D4N
  // Format: <ElementId> <PropertiesId> <Node1> <Node2> <Node3> <Node4> (CCW order)
  1  1  1  2  403  402
  ...
End Elements

Begin Conditions UPlPgNormalLiquidFluxCondition2D2N
  // Format: <ConditionId> <PropertiesId> <Node1> <Node2>
  1  1  402  1
End Conditions

Begin SubModelPart Body_Part
  Begin SubModelPartNodes
    1
    2
    ...
  End SubModelPartNodes
  Begin SubModelPartElements
    1
    ...
  End SubModelPartElements
  Begin SubModelPartConditions
  End SubModelPartConditions
End SubModelPart
```

#### Registered Two-Phase Elements and Conditions

The following two-phase C++ entities are registered in `applications/PoromechanicsApplication/poromechanics_application.cpp` and can be used directly in `.mdpa` files:

| Category | Registered `.mdpa` Name | Geometry | Primary Variable / Purpose |
| :--- | :--- | :--- | :--- |
| **Solid–Fluid Elements** | `UPlPgSmallStrainElement2D3N` | 2D 3-node Triangle | Coupled $\mathbf{u}$–$P_l$–$P_g$ small-strain element |
| | `UPlPgSmallStrainElement2D4N` | 2D 4-node Quad | Coupled $\mathbf{u}$–$P_l$–$P_g$ small-strain element |
| | `UPlPgSmallStrainElement3D4N` | 3D 4-node Tet | Coupled $\mathbf{u}$–$P_l$–$P_g$ small-strain element |
| | `UPlPgSmallStrainElement3D8N` | 3D 8-node Hex | Coupled $\mathbf{u}$–$P_l$–$P_g$ small-strain element |
| **Normal Liquid Flux** | `UPlPgNormalLiquidFluxCondition2D2N` | 2D 2-node Line | Distributed boundary flux (`NORMAL_LIQUID_FLUX`, $\text{m/s}$) |
| | `UPlPgNormalLiquidFluxCondition3D3N` / `3D4N` | 3D Tri / Quad | Distributed boundary flux (`NORMAL_LIQUID_FLUX`, $\text{m/s}$) |
| **Normal Gas Flux** | `UPlPgNormalGasFluxCondition2D2N` | 2D 2-node Line | Distributed boundary flux (`NORMAL_GAS_FLUX`, $\text{m/s}$) |
| | `UPlPgNormalGasFluxCondition3D3N` / `3D4N` | 3D Tri / Quad | Distributed boundary flux (`NORMAL_GAS_FLUX`, $\text{m/s}$) |
| **Point Discharge** | `UPlPgLiquidDischargeCondition2D1N` / `3D1N` | 2D / 3D Point | Concentrated nodal liquid source (`LIQUID_DISCHARGE`) |
| | `UPlPgGasDischargeCondition2D1N` / `3D1N` | 2D / 3D Point | Concentrated nodal gas source (`GAS_DISCHARGE`) |
| **Mechanical Loads** | `UPlPgForceCondition2D1N` / `3D1N` | 2D / 3D Point | Nodal point force |
| | `UPlPgFaceLoadCondition2D2N` / `3D3N` / `3D4N` | 2D Line / 3D Face | Vector traction load |
| | `UPlPgNormalFaceLoadCondition2D2N` / `3D3N` / `3D4N` | 2D Line / 3D Face | Normal surface pressure load |

### A.2.3 Material Configuration (`PoroMaterials.json`)

The `PoroMaterials.json` file maps material parameters to each `SubModelPart`. Note that for purely hydraulic (`H2`) benchmarks, mechanical displacements are fixed everywhere in `ProjectParameters.json` and solid/fluid bulk moduli are set to large values (e.g., `1.0e25` Pa) to enforce incompressibility.

```json
{
    "properties": [
        {
            "model_part_name": "PorousModelPart.Body_Part",  // Target SubModelPart
            "properties_id": 1,                              // Must match Properties ID in .mdpa
            "Material": {
                "constitutive_law": {
                    "name": "LinearElasticPlaneStrainSolid2DLaw" // 2D solid law (or 3D equivalent)
                },
                "Variables": {
                    "SATURATION_LAW_NAME": "VanGenuchtenLaw",    // Retention & kr law selector
                    "YOUNG_MODULUS": 3.0e7,                      // E [Pa]
                    "POISSON_RATIO": 0.2,                        // nu [-]
                    "DENSITY_SOLID": 2000.0,                     // rho_s [kg/m^3]
                    "DENSITY_LIQUID": 1000.0,                    // rho_l [kg/m^3]
                    "DENSITY_GAS": 832.0,                        // rho_g [kg/m^3]
                    "POROSITY": 0.2,                             // phi [-]
                    "BULK_MODULUS_SOLID": 1.0e25,                // K_s [Pa] (1e25 = incompressible)
                    "BULK_MODULUS_LIQUID": 1.0e25,               // K_l [Pa] (2.2e9 for compressible water)
                    "BULK_MODULUS_GAS": 1.0e25,                  // K_g [Pa]
                    "PERMEABILITY_XX": 1.0e-10,                  // Intrinsic permeability k_xx [m^2]
                    "PERMEABILITY_YY": 1.0e-10,                  // Intrinsic permeability k_yy [m^2]
                    "PERMEABILITY_ZZ": 1.0e-10,                  // Intrinsic permeability k_zz [m^2]
                    "PERMEABILITY_XY": 0.0,
                    "PERMEABILITY_YZ": 0.0,
                    "PERMEABILITY_ZX": 0.0,
                    "DYNAMIC_VISCOSITY_LIQUID": 1.0e-3,          // mu_l [Pa*s]
                    "DYNAMIC_VISCOSITY_GAS": 2.0e-2,             // mu_g [Pa*s]
                    "BIOT_COEFFICIENT": 1.0,                     // alpha [-]
                    "RESIDUAL_LIQUID_SATURATION": 0.0,           // S_lr [-]
                    "RESIDUAL_GAS_SATURATION": 0.0,              // S_gr [-]
                    "PORE_SIZE_FACTOR": 0.6666666666666666,      // m (VG) or lambda (BC) [-]
                    "GAS_ENTRY_PRESSURE": 1.0e4,                 // P_b [Pa]
                    "MINIMUM_RELATIVE_PERMEABILITY": 1.0e-6,     // k_r,min [-] (prevents singular matrix)
                    "GAS_HENRY_SOLUBILITY_COEFF": 0.0,
                    "GAS_MOLAR_WEIGHT": 0.0,
                    "TEMPERATURE": 0.0,
                    "TORTUOSITY_COEFF": 0.0,
                    "GAS_DIFFUSION_COEFF": 0.0,
                    "LIQUID_DENSITY_REF_PRESSURE": 0.0,
                    "THICKNESS": 1.0                             // Out-of-plane thickness (2D) [m]
                },
                "Tables": {}
            }
        }
    ]
}
```

#### Available Saturation and Relative Permeability Laws

All saturation laws are dispatched via `applications/PoromechanicsApplication/custom_saturation/saturation_law_wrapper.hpp` using the `SATURATION_LAW_NAME` key. Every law requires all five base variables (`RESIDUAL_LIQUID_SATURATION`, `RESIDUAL_GAS_SATURATION`, `PORE_SIZE_FACTOR`, `GAS_ENTRY_PRESSURE`, `MINIMUM_RELATIVE_PERMEABILITY`) to be defined in `PoroMaterials.json` to pass `SaturationLaw::Check()`.

| `SATURATION_LAW_NAME` | Retention Curve $S_l(p_c)$ | Relative Permeabilities $k_{rl}, k_{rg}$ | Exact `PoroMaterials.json` Parameters |
| :--- | :--- | :--- | :--- |
| `"BrooksAndCoreyLaw"` *(default)* | $S_l = 1 - S_{gr}$ if $p_c \le P_b$; else $S_{lr} + (1 - S_{lr} - S_{gr})(P_b/p_c)^{\lambda}$ | $k_{rl} = S_e^{(2+3\lambda)/\lambda}$; $k_{rg} = (1-S_e)^2\left(1 - S_e^{(2+\lambda)/\lambda}\right)$ | `GAS_ENTRY_PRESSURE` ($P_b > 0$), `PORE_SIZE_FACTOR` ($\lambda > 0$), `RESIDUAL_LIQUID_SATURATION` ($S_{lr}$), `RESIDUAL_GAS_SATURATION` ($S_{gr}$), `MINIMUM_RELATIVE_PERMEABILITY` ($k_{r,\min}$) |
| `"VanGenuchtenLaw"` | $S_l = 1 - S_{gr}$ if $p_c \le 0$; else $S_{lr} + (1 - S_{lr} - S_{gr})\left[1 + (p_c/P_b)^{1/(1-m)}\right]^{-m}$ | $k_{rl} = S_e^{1/2}\left[1-(1-S_e^{1/m})^m\right]^2$; $k_{rg} = (1-S_e)^{1/3}\left(1-S_e^{1/m}\right)^{2m}$ *(in `UPlPgSmallStrainElement`)* | `GAS_ENTRY_PRESSURE` ($P_b > 0$), `PORE_SIZE_FACTOR` ($m = 1 - 1/n \in (0,1)$), `RESIDUAL_LIQUID_SATURATION`, `RESIDUAL_GAS_SATURATION`, `MINIMUM_RELATIVE_PERMEABILITY` |
| `"LiakopoulosLaw"` | $S_l = 1$ if $p_c \le 0$; else $\max\left(S_{lr},\, 1 - 1.9722\times 10^{-11}\, p_c^{2.4279}\right)$ | $k_{rl} = \max\left(k_{r,\min},\, 1 - 2.207(1-S_l)^{1.0121}\right)$; $k_{rg}$ uses Brooks–Corey formula with $\lambda$ | `RESIDUAL_LIQUID_SATURATION` ($S_{lr}$, default `0.2`), `PORE_SIZE_FACTOR` ($\lambda$, default `3.0`), `MINIMUM_RELATIVE_PERMEABILITY` (default `1e-4`), `GAS_ENTRY_PRESSURE` (`0.0`), `RESIDUAL_GAS_SATURATION` (`0.0`) |
| `"PiecewiseLinearLaw"` | Linear transition from $S_{l,\max} = 1 - S_{gr}$ at $p_c = 0$ to $S_{l,\min} = S_{lr}$ at $p_c = P_{\max}$ | Brooks–Corey $k_{rl}, k_{rg}$ using $\lambda$ | `RESIDUAL_LIQUID_SATURATION` ($S_{lr}$, default `0.2`), `RESIDUAL_GAS_SATURATION` ($S_{gr}$, default `0.2`), `GAS_ENTRY_PRESSURE` ($P_{\max}$, defaults to `1.0` if $\le 0$), `PORE_SIZE_FACTOR` ($\lambda$, default `2.0`), `MINIMUM_RELATIVE_PERMEABILITY` (default `1e-4`) |

### A.2.4 Simulation Configuration (`ProjectParameters.json`)

The annotated excerpt below shows a complete `ProjectParameters.json` for a 2D two-phase simulation (always use relative filenames for portability):

```json
{
    "problem_data": {
        "problem_name": "TwoPhaseCase",
        "start_time": 0.0,
        "end_time": 300.0,
        "echo_level": 1,
        "parallel_type": "OpenMP"
    },
    "solver_settings": {
        "solver_type": "poromechanics_U_Pl_Pg_solver",     // Mandatory for two-phase U-Pl-Pg
        "model_part_name": "PorousModelPart",
        "domain_size": 2,                                  // 2 for 2D, 3 for 3D
        "start_time": 0.0,
        "time_step": 0.05,
        "model_import_settings": {
            "input_type": "mdpa",
            "input_filename": "TwoPhaseCase"               // Relative path without .mdpa
        },
        "material_import_settings": {
            "materials_filename": "PoroMaterials.json"     // Relative path
        },
        "buffer_size": 2,                                  // Stores steps n and n+1
        "echo_level": 1,
        "clear_storage": false,
        "compute_reactions": true,                         // Needed for mass balance audits
        "move_mesh_flag": false,
        "reform_dofs_at_each_step": false,
        "nodal_smoothing": false,
        "gp_to_nodal_variable_list": [                     // Extrapolates GP saturations to nodes
            "LIQUID_SATURATION_DEGREE",
            "GAS_SATURATION_DEGREE"
        ],
        "gp_to_nodal_variable_extrapolate_non_historical": true,
        "block_builder": false,
        "solution_type": "implicit_quasi_static",
        "scheme_type": "Newmark",
        "newmark_beta": 0.25,
        "newmark_gamma": 0.5,
        "newmark_theta_u": 1.0,                            // 1.0 = Backward Euler
        "newmark_theta_pl": 1.0,
        "newmark_theta_pg": 1.0,
        "strategy_type": "newton_raphson",
        "convergence_criterion": "And_criterion",          // Checks both residual & increment
        "displacement_relative_tolerance": 1.0e-6,
        "displacement_absolute_tolerance": 1.0e-8,
        "residual_relative_tolerance": 1.0e-6,             // Strict tolerance ensures mass balance
        "residual_absolute_tolerance": 1.0e-8,
        "max_iteration": 30,
        "linear_solver_settings": {
            "solver_type": "LinearSolversApplication.sparse_lu" // Direct solver (robust for H2/H2M)
        },
        "problem_domain_sub_model_part_list": ["Body_Part"],
        "processes_sub_model_part_list": ["NoDisp", "Outlet_BC", "Inlet_Flux"],
        "body_domain_sub_model_part_list": ["Body_Part"]
    },
    "processes": {
        "constraints_process_list": [
            {
                // Fix displacements for purely hydraulic (H2) problems
                "python_module": "apply_vector_constraint_table_process",
                "kratos_module": "KratosMultiphysics.PoromechanicsApplication",
                "Parameters": {
                    "model_part_name": "PorousModelPart.NoDisp",
                    "variable_name": "DISPLACEMENT",
                    "active": [true, true, false],
                    "is_fixed": [true, true, false],
                    "value": [0.0, 0.0, 0.0],
                    "table": [0, 0, 0]
                }
            },
            {
                // Dirichlet liquid pressure BC at outlet
                "python_module": "apply_scalar_constraint_table_process",
                "kratos_module": "KratosMultiphysics.PoromechanicsApplication",
                "Parameters": {
                    "model_part_name": "PorousModelPart.Outlet_BC",
                    "variable_name": "LIQUID_PRESSURE",
                    "is_fixed": true,
                    "value": 955445.93,
                    "table": 0
                }
            }
        ],
        "loads_process_list": [
            {
                // Neumann inflow flux (positive = inflow)
                "python_module": "apply_scalar_constraint_table_process",
                "kratos_module": "KratosMultiphysics.PoromechanicsApplication",
                "Parameters": {
                    "model_part_name": "PorousModelPart.Inlet_Flux",
                    "variable_name": "NORMAL_LIQUID_FLUX",
                    "value": 0.01,
                    "table": 0
                }
            }
        ],
        "auxiliar_process_list": []
    }
}
```

---

## A.3 Generating New Cases from Scratch (AI Agent Workflow & Troubleshooting)

### A.3.1 Reusable "Master Prompt" Template for AI Coding Agents

To create any new two-phase `H2` or `H2M` simulation using an AI coding agent (such as Antigravity) operating inside the Kratos repository, copy the following prompt template and replace the bracketed placeholders `[...]`:

```markdown
You are working inside the Kratos Multiphysics repository on branch `poro/feature-two-phase-flow`.
Create a new, self-contained two-phase flow benchmark inside:
`applications/PoromechanicsApplication/test_examples/[CASE_FOLDER_NAME]/`

### 1. Physical Model & Geometry
- Physics type: [H2 (rigid skeleton, fix all DISPLACEMENT DOFs) | H2M (deformable skeleton)]
- Geometry & Dimension: [e.g., 2D planar rectangle Lx = 10.0 m, Ly = 1.0 m, THICKNESS = 1.0 m]
- Mesh resolution: [e.g., structured quadrilateral mesh Nx = 200, Ny = 1 using UPlPgSmallStrainElement2D4N]
- Gravity: [None | VOLUME_ACCELERATION = [0.0, -9.81, 0.0] m/s^2]

### 2. Solid & Fluid Properties
- Solid: E = [YOUNG_MODULUS] Pa, nu = [POISSON_RATIO], rho_s = [DENSITY_SOLID] kg/m^3,
  phi = [POROSITY], K = [PERMEABILITY] m^2, alpha = [BIOT_COEFFICIENT], K_s = [BULK_MODULUS_SOLID] Pa
- Wetting phase (Liquid): rho_l = [DENSITY_LIQUID] kg/m^3, mu_l = [DYNAMIC_VISCOSITY_LIQUID] Pa*s,
  K_l = [BULK_MODULUS_LIQUID] Pa
- Non-wetting phase (Gas/DNAPL): rho_g = [DENSITY_GAS] kg/m^3, mu_g = [DYNAMIC_VISCOSITY_GAS] Pa*s,
  K_g = [BULK_MODULUS_GAS] Pa

### 3. Retention & Relative Permeability Law
- Law: [BrooksAndCoreyLaw | VanGenuchtenLaw | LiakopoulosLaw | PiecewiseLinearLaw]
- Parameters: S_lr = [SLR], S_gr = [SGR], P_b = [PB] Pa, PORE_SIZE_FACTOR = [LAMBDA_OR_M],
  k_r,min = [KR_MIN]

### 4. Initial Conditions (t = 0)
- Initial gas pressure P_g0: [e.g., 1.0e5 Pa uniform | hydrostatic expression]
- Initial saturation S_l0: [e.g., 0.05] -> compute consistent P_c0 = P_c(S_l0) from the exact
  retention law and initialize P_l0 = P_g0 - P_c0 on both buffer steps (0 and 1).

### 5. Boundary Conditions
- Mechanical BCs: [e.g., fix Ux, Uy everywhere | rollers on sides, fixed bottom]
- Hydraulic BCs:
  - Left boundary (x = 0): [e.g., UPlPgNormalLiquidFluxCondition2D2N with NORMAL_LIQUID_FLUX = +0.01 m/s]
  - Right boundary (x = Lx): [e.g., Dirichlet P_g = P_g0, P_l = P_l0 | impermeable (natural zero-flux)]
  - Top/Bottom boundaries: [e.g., impermeable (no condition needed)]

### 6. Time Stepping & Output Requirements
- Final time: [END_TIME] s
- Adaptive time stepping: start dt = [DT_INIT] s, max dt = [DT_MAX] s, reject non-converged steps
  and retry with dt / 2.
- Tolerances: `And_criterion`, `residual_relative_tolerance = 1e-6`, `residual_absolute_tolerance = 1e-8`,
  `linear_solver_settings = LinearSolversApplication.sparse_lu`.
- Output: enable [gid_output | vtk_output] in `ProjectParameters.json` with relative paths only,
  export final profiles to CSV, and verify discrete mass balance (stored vs injected volume).

### 7. Verification Deliverables
1. Generate `generate_mesh.py`, `<CaseName>.mdpa`, `PoroMaterials.json`, `ProjectParameters.json`,
   and `run_<case>.py`.
2. Run the simulation using `bin/Release` and verify that every time step converges.
3. Report CPU time, total time steps, mass balance ratio, and generate an English comparison plot
   (without summary text boxes).
```

### A.3.2 Verification Checklist and Troubleshooting Table

The table below compiles the most frequent failure modes encountered during the development and verification of the benchmarks in this thesis, together with their exact root causes and verified remedies:

| Symptom / Failure Mode | Root Cause (Verified in Codebase) | Corrective Action |
| :--- | :--- | :--- |
| **Singular matrix or immediate Newton divergence at Step 1** | Inconsistent initial capillary pressure $p_{c0} = P_{g0} - P_{l0}$: e.g., $p_{c0} \le P_b$ in `BrooksAndCoreyLaw` gives $\frac{dS_l}{dp_c} = 0$ and $k_{rg} = k_{r,\min}$, decoupling the gas equation when $K_g \to \infty$. Also occurs if step `1` (previous buffer) is not initialized alongside step `0`. | Compute $p_{c0}$ analytically from the desired $S_{l0} \in (S_{lr}, 1 - S_{gr})$, set $P_{l0} = P_{g0} - p_{c0}$ on **both** buffer steps (`SetSolutionStepValue(..., 0, val)` and `SetSolutionStepValue(..., 1, val)`), and ensure `MINIMUM_RELATIVE_PERMEABILITY` $\ge 10^{-9}$. |
| **Fluid flows out instead of into the domain (inverted flux)** | Misinterpreting the sign convention of Neumann flux conditions. In `U_Pl_Pg_normal_liquid_flux_condition.cpp` (line 79) and `U_Pl_Pg_normal_gas_flux_condition.cpp` (line 35), the nodal variable is multiplied by `-1.0` internally. | Always assign a **positive** value to `NORMAL_LIQUID_FLUX` or `NORMAL_GAS_FLUX` for **inflow** (injection), and a **negative** value for **outflow** (extraction). Ensure the boundary `SubModelPart` contains both the condition IDs and their nodes. |
| **Sawtooth oscillations in saturation profiles (advection-dominated cases)** | The element `UPlPgSmallStrainElement` uses the CODE_BRIGHT / PorousLab cell-wise storage with element-averaged mobilities and **no artificial upwinding**. When the grid Peclet number $\text{Pe} = v \Delta x / D_{\text{cap}} \gg 2$, coarse meshes exhibit spatial oscillations. | Refine the spatial mesh along the flow direction (e.g., $\Delta x \le 0.5\text{ m}$ in Bjørnarå) and scale $\Delta t_{\max}$ proportionally to $\Delta x$ to respect the CFL condition. |
| **Discrete mass balance error $> 1\%$ (e.g., ratio $1.074$)** | Loose Newton-Raphson tolerances (`1e-4` relative / `1e-5` absolute) or accepting non-converged steps in a custom Python loop allows nonzero mass residuals to accumulate over hundreds of steps. | Use `"convergence_criterion": "And_criterion"` with `residual_relative_tolerance` $\le 10^{-6}$ (or $10^{-9}$ for strict conservation audits), and always **reject and retry** non-converged steps with $\Delta t / 2$ rather than advancing. |
| **Artificial saturation dip at the outlet boundary** | Fixed Dirichlet pressures ($P_l, P_g$) at the outlet force $S_l = S_{l0}$ on the boundary. When an advancing wetting front reaches the outlet, a sharp boundary layer forms. | Extend the computational domain length $L$ so the wetting front does not reach the Dirichlet outlet before $t_{\text{end}}$ (as demonstrated in Bjørnarå Setup 4 by extending $L = 200\text{ m} \to 400\text{ m}$). |
| **`RuntimeError: GAS_ENTRY_PRESSURE not defined` (or similar)** | `SaturationLaw::Check()` in `saturation_law.cpp` validates all five retention keys even for laws that do not use all of them (e.g., `LiakopoulosLaw`). | Always include `RESIDUAL_LIQUID_SATURATION`, `RESIDUAL_GAS_SATURATION`, `PORE_SIZE_FACTOR`, `GAS_ENTRY_PRESSURE`, and `MINIMUM_RELATIVE_PERMEABILITY` in `PoroMaterials.json` (set unused ones to `0.0`, except `PORE_SIZE_FACTOR > 0` and `MINIMUM_RELATIVE_PERMEABILITY > 0`). |
| **`ImportError: libKratosCore.dylib` or `.mdpa` file not found** | Missing `DYLD_LIBRARY_PATH` / `LD_LIBRARY_PATH`, or running the script from a directory other than where the relative `.mdpa` path resides. | Export both `PYTHONPATH` and `DYLD_LIBRARY_PATH` (`LD_LIBRARY_PATH` on Linux) pointing to `bin/Release` and `bin/Release/libs`, and execute scripts from inside the case folder (or call `os.chdir(os.path.dirname(os.path.abspath(__file__)))`). |

---

## A.4 Visualization and Graphical User Interfaces (GiD and ParaView)

`PoromechanicsAnalysis` inherits directly from Kratos Core's `AnalysisStage`, meaning any standard Kratos output process declared under `"output_processes"` in `ProjectParameters.json` is automatically initialized and executed at the configured output interval.

### A.4.1 Enabling GiD Post-Processing (`gid_output`)

To generate native GiD post-processing files (`.post.msh`, `.post.res`, and `.post.lst`), add the `"gid_output"` block to `ProjectParameters.json` (verified from `McWhorter_Kratos/ProjectParameters.json`):

```json
    "output_processes": {
        "gid_output": [
            {
                "python_module": "gid_output_process",
                "kratos_module": "KratosMultiphysics",
                "process_name": "GiDOutputProcess",
                "Parameters": {
                    "model_part_name": "PorousModelPart.porous_computational_model_part",
                    "output_name": "TwoPhaseCase",
                    "postprocess_parameters": {
                        "result_file_configuration": {
                            "gidpost_flags": {
                                "WriteDeformedMeshFlag": "WriteUndeformed",
                                "WriteConditionsFlag": "WriteElementsOnly",
                                "GiDPostMode": "GiD_PostAscii",
                                "MultiFileFlag": "MultipleFiles"
                            },
                            "file_label": "step",
                            "output_control_type": "step",
                            "output_interval": 10,
                            "body_output": true,
                            "node_output": false,
                            "skin_output": false,
                            "plane_output": [],
                            "nodal_results": [
                                "DISPLACEMENT",
                                "LIQUID_PRESSURE",
                                "GAS_PRESSURE",
                                "CAPILLARY_PRESSURE",
                                "REACTION",
                                "REACTION_LIQUID_PRESSURE",
                                "REACTION_GAS_PRESSURE"
                            ],
                            "nodal_nonhistorical_results": [],
                            "gauss_point_results": [
                                "LIQUID_SATURATION_DEGREE",
                                "GAS_SATURATION_DEGREE",
                                "EFFECTIVE_STRESS_TENSOR",
                                "LIQUID_FLUX_VECTOR",
                                "GAS_FLUX_VECTOR"
                            ]
                        },
                        "point_data_configuration": []
                    }
                }
            }
        ]
    }
```

**Viewing in GiD:** Open GiD, switch to **Postprocess** mode, select **Files $\to$ Open**, and load `TwoPhaseCase.post.lst` (or any individual `.post.res` file). Contour fills of `LIQUID_SATURATION_DEGREE`, `LIQUID_PRESSURE`, `GAS_PRESSURE`, and `DISPLACEMENT` can then be animated across time steps.

### A.4.2 Enabling ParaView Post-Processing (`vtk_output`)

For open-source visualization in **ParaView**, add a `"vtk_output"` block inside `"output_processes"` (verified against `kratos/input_output/vtk_output.cpp`). Because `LIQUID_SATURATION_DEGREE` and `GAS_SATURATION_DEGREE` are computed at Gauss points, include them in `"gauss_point_variables_extrapolated_to_nodes"` (or enable `"gp_to_nodal_variable_list"` in `solver_settings`):

```json
    "output_processes": {
        "vtk_output": [
            {
                "python_module": "vtk_output_process",
                "kratos_module": "KratosMultiphysics",
                "process_name": "VtkOutputProcess",
                "Parameters": {
                    "model_part_name": "PorousModelPart.porous_computational_model_part",
                    "output_control_type": "step",
                    "output_interval": 10,
                    "file_format": "binary",
                    "output_precision": 7,
                    "output_sub_model_parts": false,
                    "output_path": "vtk_output",
                    "save_output_files_in_folder": true,
                    "write_deformed_configuration": false,
                    "nodal_solution_step_data_variables": [
                        "DISPLACEMENT",
                        "LIQUID_PRESSURE",
                        "GAS_PRESSURE",
                        "CAPILLARY_PRESSURE"
                    ],
                    "gauss_point_variables_extrapolated_to_nodes": [
                        "LIQUID_SATURATION_DEGREE",
                        "GAS_SATURATION_DEGREE",
                        "EFFECTIVE_STRESS_TENSOR",
                        "LIQUID_FLUX_VECTOR",
                        "GAS_FLUX_VECTOR"
                    ]
                }
            }
        ]
    }
```

> **Note on ParaView Time Series:** Always keep `"output_control_type": "step"` when using `vtk_output` so that ParaView automatically groups the generated `vtk_output/PorousModelPart_*.vtk` files into an animated time series.

**Viewing in ParaView:** Launch ParaView, open `vtk_output/PorousModelPart_..vtk`, click **Apply**, and select `LIQUID_SATURATION_DEGREE` or `LIQUID_PRESSURE` from the active field dropdown. Use the **Plot Over Line** filter to extract 1D cross-sectional profiles directly for comparison with analytical solutions.

### A.4.3 Current Status of GiD Pre-Processing and Complex Mesh Workflows

An inspection of the `poro/feature-two-phase-flow` branch confirms that `PoromechanicsApplication` does **not** currently ship a dedicated GiD `custom_problemtype` GUI module for the two-phase `U-Pl-Pg` solver. Consequently, complex 2D/3D geometries (such as heterogeneous reservoirs, inclined fault zones, or irregular lenses) are best handled through a hybrid **CAD/Mesher $\to$ `.mdpa` $\to$ JSON** workflow:

1. **Geometry & Meshing in GiD (or Gmsh):** Create the CAD geometry, assign distinct geometric groups (layers/surfaces for material domains and lines/surfaces for boundary conditions), and generate an unstructured or structured mesh (triangles/quads in 2D, tetrahedra/hexahedra in 3D).
2. **Export to `.mdpa`:** Export the mesh in ASCII format (`.msh`) and convert it to a Kratos `.mdpa` file—mapping element blocks to `UPlPgSmallStrainElement2D3N`/`2D4N`/`3D4N`/`3D8N`, flux edges/faces to `UPlPgNormalLiquidFluxCondition*` or `UPlPgNormalGasFluxCondition*`, and geometric groups to `SubModelPart` blocks. Kratos core provides a basic reference converter at `kratos/python_scripts/gid_mesh_to_mdpa.py`, and custom Python conversion scripts (or `meshio`) can be generated automatically using the Master Prompt in Section A.3.1.
3. **Solver & Visualization:** Link the generated `.mdpa` to `PoroMaterials.json` and `ProjectParameters.json` (with `gid_output` and/or `vtk_output` enabled), run `MainKratos.py`, and inspect the resulting fields back in GiD or ParaView.
