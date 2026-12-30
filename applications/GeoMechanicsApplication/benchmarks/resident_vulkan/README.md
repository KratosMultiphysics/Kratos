# Resident FEM for Kratos GeoMechanics

This opt-in solver accepts a mesh and loading history or a fresh Kratos ModelPart. The four executables share the input, element equations, small-strain constitutive updates, nonlinear controls and output format. The mesh can be 2D, axisymmetric or 3D. The directory retains its original `resident_vulkan` name. The standard Kratos solvers keep their existing defaults.

| Backend argument | Executable | Precision | Execution |
|---|---|---|---|
| `metal` | `fem_metal` | FP32 | Native Metal on Apple silicon with shared memory and indirect command buffers |
| `cuda` | `fem_cuda` | FP32 and FP64 | Native CUDA conditional graphs on NVIDIA |
| `vulkan` | `fem` | FP32, FP64 with shaderFloat64 | Vulkan compute on a physical GPU, including MoltenVK on Apple silicon |
| `cpu` | `cpu32/fem_cpu` or `cpu64/fem_cpu` | FP32 or FP64 | OpenMP with portable vector kernels, plus Accelerate on macOS |

The three GPU builds share shader source. Vulkan consumes SPIR-V. Metal uses SPIRV-Cross at build time to generate Metal Shading Language and loads the native Metal library at runtime. The CUDA build generates device functions from the same numerical source and uses nvcc. Neither native executable requires a Vulkan loader. An unsupported precision or device returns an error. The supported geometry and material scope is described below.

## Native GPU builds

In a Kratos checkout first export `geometry.json` with `bash export_geometry.sh build` on the configured Mac. For a separate NVIDIA machine copy that table into `build/`. The standalone source kit includes this table. Use the same model JSON on each device.

On an Apple silicon Mac with the Xcode command-line tools and a recent macOS SDK, run the following from this directory.

```bash
brew install glslang spirv-tools spirv-cross
bash configure_metal.sh build
./build/fem_metal inputs/sg1.json metal-result.json 32 8 2 Apple
```

On NVIDIA use an installed CUDA toolkit with conditional graphs, a compatible C++20 compiler, Python and GLM headers. The tested Colab T4 used CUDA 13.0, GCC 13 and GLM 1.0.3. Set `CUDA_ARCH=sm_75` for a T4 if the compiler cannot detect the local device. The default is `native`.

```bash
bash configure_cuda.sh build
./build/fem_cuda inputs/sg1.json cuda32-result.json 32 8 2
./build/fem_cuda inputs/sg1.json cuda64-result.json 64 8 2
```

## Vulkan build

The standalone archive already contains the geometry tables, the JSON header, 32 inputs, comparison targets and six diagnostic inputs. Run these commands from its extracted directory. A C++17 compiler, Vulkan 1.1 or newer headers and loader, the physical GPU's Vulkan driver, glslangValidator, spirv-val and Python 3.9 or later are needed.

On macOS with Homebrew and the Xcode command-line tools installed, the build dependencies are available through the following command.

```bash
brew install vulkan-loader vulkan-headers molten-vk glslang spirv-tools
```

A Debian or Ubuntu workstation with its NVIDIA driver already installed can use the following packages.

```bash
sudo apt install build-essential libvulkan-dev glslang-tools spirv-tools python3
```

Build, solve a unit traction patch and check a selection of the complete runs.

```bash
bash configure.sh build
./build/fem patch.json patch-result.json 32 8 2
python3 run_suite.py ./build/fem results32 --cases n9 sg1 P1-SSC HSS3-sealed
```

The patch has a horizontal displacement of −0.0003125 and vertical displacement of 0.0009375 at node 501. On an FP64-capable NVIDIA GPU, the following runs the complete suite at each precision. Choose an empty results directory. No network connection or Kratos installation is needed to run the extracted cases.

```bash
python3 run_suite.py ./build/fem results-both --bits 32 64
```

On a machine with several devices, supply a case-sensitive substring of the device name printed by vulkaninfo --summary, such as --device T4 for Tesla T4. The driver and device names can differ. On headless Linux the Vulkan loader needs NVIDIA graphics user-space libraries for the installed driver version. The Colab test used version 580.82.07 with libEGL_nvidia.so.0 for headless Vulkan. The solver excludes CPU-only Vulkan software devices. Check the device, precision and memory fields in the results.

The runner saves the raw solver outputs and logs along with verified.csv. Failed or incomplete runs are listed separately and return a nonzero exit code. It loads the FP64 targets only after each solver process exits. The numerical tolerances in checks.py are regression checks for these examples. They do not establish design acceptance or field calibration.

### Matched CPU benchmarks

The optional native CPU executables use the same inputs, element equations, nonlinear controller, sparse graph, nested dissection and refinement count. The build converts numeric GLSL functions into C++ using GLM. The CPU direct solver gives each thread whole subtrees of the elimination tree, then splits the team into crews for the large fronts above them, and applies updates in blocks of 128 pivots. Its dense kernel uses compiler vector types, which become NEON, AVX2 or AVX-512 instructions for the selected target. On macOS, larger blocks go to Accelerate because only that library can use the matrix unit of Apple silicon. Both linear solvers use a lightweight barrier and let idle threads take over remaining work. Each GPU solver also has a small dense path for up to 32 unknowns. Both CPU precisions are available on Apple silicon. Both the direct solver and BiCGStab have CPU paths.

On the Mac the additional dependencies are available with `brew install glm llvm libomp`. Linux builds use a C++20 compiler with OpenMP and GLM headers. No BLAS library is needed. The build targets the local processor. Set CPU_ARCH to build for another one, for example `CPU_ARCH=znver5` for EPYC Turin or `CPU_ARCH=x86-64-v3` for a portable AVX2 binary. On processors with two threads per core, set `OMP_PLACES=cores` and `OMP_PROC_BIND=spread` so that small teams use separate cores. On EPYC Turin this shortened most linear solves, and builds with Clang (`CXX=clang++`, with libomp) were mostly faster than with GCC. Run the following in a build with the same geometry table as the GPU.

```bash
bash configure_cpu.sh build
OMP_NUM_THREADS=14 python3 run_suite.py build cpu-results --cpu --bits 32 64 --cases n9 sg1 P1-SS P1-SSC P1-CC P1-MCC
./build/cpu64/fem_cpu inputs/sg1.json validation.json 2
```

The runner defaults to the operating system's CPU count and limits nested BLAS threading. The direct solver chooses its team from the factorization work, so small systems use a few threads. On Apple silicon both linear solvers use at most the number of performance cores. Block sizes do not depend on the thread count, and neither do the results. Other operations run in parallel above their work thresholds. Threads take numerical kernel work in blocks of 32 to balance different material substep counts. The workers value records the available OpenMP team. Individual phases may use fewer cores. Use the same cases, output options, precision and refinement count for comparisons. For a thread sensitivity test, repeat into a new results directory with OMP_NUM_THREADS set to 2.

### Build in a local Kratos checkout

This path uses the local Kratos build to export the standard geometry tables. Start from the repository root. The standalone archive omits the optional Kratos build and study scripts.

```bash
src="$PWD/applications/GeoMechanicsApplication/benchmarks/resident_vulkan"
out="$PWD/output/resident/vulkan"
bash "$src/export_geometry.sh" "$out"
bash "$src/configure.sh" "$out/release"
"$out/release/fem" "$out/inputs/sg8.json" "$out/sg8-local.json" 32 8 2
RESIDENT_VK="$out/release/fem" OMP_NUM_THREADS=1 \
    "$PWD/build/soil-python" "$src/test_resident_vulkan.py" -v
```

The optional macOS exporters use the C++20 Kratos build in bin/local-soil/libs. Set KRATOS_LIBS if that directory differs. To regenerate the input set from the local studies, set SOFT_SOIL_STUDY and CAM_CLAY_STUDY to the respective directories containing the Area IV models and recorded time grids, then run the following. STUDY_DIR defaults to output/resident. The generator reuses dates and requested settlement stations. Reaction loads, settlements and pressures from the references never drive the simulation.

```bash
bash "$src/prepare_cases.sh" "$out"
python3 "$src/hardening_paths.py" "$out" --reference
python3 "$src/export_targets.py" "$out"
python3 "$src/run_suite.py" "$out/release/fem" "$out/fresh-check" --root "$out"
python3 "$src/pack_vulkan.py" "$out" "$out/kratos-vulkan.zip"
```

Target collection also expects the native CPU outputs in reference and cpu-field, the prior Singapore FP64 study in sg/anchor, and the Kratos footing histories. It uses NumPy. The standalone solver and runner require no NumPy installation.

## Where the work runs

| Phase | Processor | Application data movement |
|---|---|---|
| JSON parsing or ModelPart export, equation numbering, shape and material tables, stage lists | CPU | Initial model in host memory |
| Sparse pattern, row assembly indices, nested dissection for the direct solver, pipeline or graph creation | CPU | One logical upload of integer graph and numerical input |
| Jacobians, physical gradients, K₀ state and section averages | GPU | Four-byte initialization status |
| Predict, update constitutive laws and their tangents, assemble equilibrium and flow | GPU | No field or matrix readback |
| Solve, refine, check convergence, line search, subdivide, retry, commit material history, store monitors | GPU | No numerical solve on the CPU |
| Batch submission and completion | CPU | Metal and Vulkan read four bytes per batch. CUDA reads four bytes after the complete solve |
| End of analysis | CPU | Read counters, accepted steps, monitors and requested fields once at termination. Write JSON and optionally import primary variables |

Metal and Vulkan on the Mac use shared buffers. Metal replays a prebuilt indirect command buffer. Before each group of commands a small kernel reads the controller phase and sets the range to execute, so an evaluation without a linear solve does not launch the solver kernels. Vulkan on the T4 uses staging copies and a recorded command buffer. The host reads a four-byte flag after initialization and at each batch boundary. Vulkan can also sample heap metadata.

CUDA sends the input once, then runs one conditional graph for the entire solution. Its outer loop advances the nonlinear stage controller. The linear solver executes only when requested by the device. An inner loop handles BiCGStab. Both loop conditions are set by CUDA kernels. The only CUDA status reads are four bytes after initialization and four bytes after termination.

All GPU paths leave the matrix, factors, vectors and history on the GPU until completion. The host obtains counts and then the requested results. The transfer counters describe application reads and writes. They exclude driver activity and command metadata. The host packs numerical inputs in the selected precision and releases its sparse graph, scalar table and ordering coordinates after upload. Set `write_fields` and `write_points` to false for compact output with accepted-step histories and selected monitors.

### Command interface

```text
fem model.json result.json 32|64 [batch=4] [refinements=2] [device-substring]
```

Metal and Vulkan accept a batch size from 1 through 64. The benchmark uses 8. CUDA accepts the same command format and always records one evaluation in its device-controlled loop. A batch contains up to that many evaluations or Krylov iteration groups. A smaller value checks progress more frequently. A larger value may launch more inactive kernels near completion. The direct solver allows zero to four refinement iterations.

Exit code 0 means every stage completed. Exit code 1 indicates an input, device, initialization or output error. Exit code 3 indicates a stopped simulation. Check success and completed before using any results. A stopped simulation can contain diagnostic step history. Its last accepted increment is not a final result. The last_fault field preserves the most recent retry cause, even after recovery. Codes 1, 2, 3, 4, 5 and 6 mean invalid point or residual, Newton or line-search limit, force imbalance, linear failure, exhausted step history and evaluation limit.

Set FEM_VK_PROFILE=1 to add GPU timestamp intervals and profile_bytes to the JSON. Query reads occur per batch in this mode and add overhead. The ordinary timing_s object separates parsing, ordering, allocation and upload, initialization, command recording, the solve loop and result readback. status_reads_within_loop is part of loop. The log's total includes setup and JSON writing. The suite's process_s also includes process launch and teardown. FEM_VK_FORCE_STAGING=1 exercises the discrete transfer path on a unified GPU. FEM_VK_PORTABLE_PIVOT=1 disables the optional FP32 subgroup pivot. Both are verification options.

## Input model

See patch.json and the standalone inputs directory for complete examples. Units must be consistent throughout each input.

* **Nodes and fields.** Set dimension to 2 or 3. Each entry of nodes is a positive unique integer ID followed by its coordinates. The optional vertical_axis is zero-based and defaults to the last direction. Use 1 for Y and 2 for Z in 3D. Axisymmetry uses radius X and axial coordinate Y. The default fields are displacement components. Use fields for shared names and extra_dofs for individual node and field pairs.
* **Blocks.** Each block references a material key, geometry and one or more cell connectivities in Kratos node order. Set start and stop to the first included and first excluded stage numbers, starting at one. Each cell has its own integration point state. Use vertical and vertical_gradient for initial vertical effective compression, ocr for overconsolidation, body and water for vertical gradients and measure for an area or thickness multiplier. Geometry stays fixed throughout the solve.
* **Loads and constraints.** Use fixed pairs globally or per stage. Prescribed entries are triples of node ID, field name and imposed increment. Loads use the same structure. With rebuild enabled, loads define the stage target and the out-of-balance force is released over its increments. With rebuild disabled, loads are changes to the accepted force state. The sudden option applies the full rebuilt load at the first increment. The prescribed, loads, fixed and outflow keys are lowercase.
* **Stepping.** Each stage has a name and an optional steps count or a strictly increasing list of targets ending at one. Supply duration for clay and flow. Set absolute_tolerance and relative_tolerance together in the units of the scaled residual. Choose application-specific tolerances for a new model, particularly for small loads. The solver keeps accepted and trial states separate. The optional surface_load uses precomputed tributary weights and a settlement-dependent pressure evaluated from the last accepted stage.
* **Outputs.** Set capture to node and field pairs for one sample at the end of every stage. Set write_fields to false to skip the final nodal array. Set write_points to true for final point history. fields entries contain ID, field, primary value and residual or reaction. Point stress components use compression positive and order xx, yy, zz, yz, xz, xy. Kratos uses tension positive and a different shear order. WATER_PRESSURE is negative in compression. The checks convert the signs and ordering.
* **Coupling.** A solid card with hydraulics supplies mobility per axis, compressibility and an optional permeability_factor. Use WATER_PRESSURE as a nodal unknown and a positive pressure_scale for row scaling. This is saturated small-strain Biot coupling with coefficient one and backward Euler. Prescribed outward integrated boundary volumes use outflow. The pressure_interpolation block setting is equal by default. The corners option implements T6/P3, Q8/P4, Q9/P4, T10/P4, H20/P8 and H27/P8. Only corner pressures are solved in that mode. The separate mean-storage approximation used by the Singapore section is distinct from the coupled pressure equations.
* **Linear algebra.** The direct solver uses a shared-memory solve for at most 32 equations, otherwise a multifrontal factorization with panel-local pivoting, scaling and residual refinement. Indefinite systems can require different pivoting. The alternative linear_solver value bicgstab uses diagonal scaling with optional linear_iterations, default 1000. BiCGStab saves factor storage. GPU runs use sliced row storage in groups of 32 when the padding fits, with CSR for irregular graphs. The CPU uses CSR with the same summation and reduction order. The iterative solver may fail for poorly conditioned or saddle-point systems. Both paths report numerical failures.

### Geometry, material scope and limits

The fixed catalogue exported from this checkout covers 30 standard geometry names. It includes points, the single-node sphere as a point, lines, triangles, quadrilaterals, tetrahedra, prisms, pyramids and hexahedra. Scalar diffusion tests exercise all 30 names. Elastic solids use the 16 full-dimensional shapes. Passing a shape test does not validate every possible element formulation or material on that shape.

For an explicit custom basis, a Custom block gives nodes, local and points. Each point contains its reference weight followed by each node's shape value and derivatives in local directions. This can represent per-element quadrature and variable node counts. The basis must describe the actual element. Specialized spline, interface and contact physics need their own operators.

The test_nurbs_quadrature example in test_resident_vulkan.py constructs a Kratos spline curve, surface and volume, each with one knot span and unit control weights. It passes the integration points and their weights through the ModelPart adapter. Kratos can group several quadrature points into a single element. The weights for that element must follow the same order. The test solves diffusion with one fixed face and a unit flux on the opposite face, then compares all control values with the exact linear solution. It does not test trimmed surfaces or higher-derivative shell operators.

The GPU implements elastic solids, scalar diffusion and reaction, trusses, mixed planar beams and the following six soil laws.

| Law name | Inputs and scope |
|---|---|
| hardening_soil | Calibrated Hardening Soil with a continuous dilation branch |
| hardening_soil_small_strain | Same tensor return with small-strain memory, reversals and stiffness degradation |
| soft_soil | Modified compression and swelling indices, cap and friction parameters |
| soft_soil_creep | Soft Soil parameters with creep rate and reference time |
| cam_clay | Original Cam Clay with logarithmic yield surface |
| modified_cam_clay | Modified Cam Clay with elliptical yield surface |

An unknown name in a material card is an error. Use the repository's export_hardening helper to calibrate HS inputs through Kratos. It takes a Kratos material file, integer property ID and output card. A GEO_TENSILE_STRENGTH of 0 enables the tension cutoff in hardening_soil, and hardening_soil_small_strain always has it. Nonzero tensile strength, discontinuous dilation and positive dilation with an active void-ratio limit are outside the implemented HS subset. Both laws compare each local step with two half steps and bisect as described in the [Kratos notes](../../custom_constitutive/hardening_soil/README.md). They cover 3D, plane strain and axisymmetry. Run test_hardening_paths.py with the same variables as test_resident_vulkan.py to compare all three with the Kratos laws. GEO_PRECONSOLIDATION_STRESS is exported as pc. The solver needs k0 below 1 for both HS laws. At an exactly isotropic stress with active shear hardening the tangent is approximate, which can add iterations. With hardening_soil_small_strain, FP32 loses accuracy for very small strain steps: the stiffness is 0.003% from FP64 at strain steps of 1e-7 and 2.6% too low at 1e-8. The calibrated card uses dimensionless g0_over_gur and eur_over_ei. Use a consistent pressure reference. Input data for other soil families can be generated with specimens.py and field_cases.py.

An application allocation cap of 24,000,000,000 bytes includes a 512,000,000 byte reserve. Per-buffer storage ranges, host working memory, signed 32-bit offsets, the device heap budget, available workgroup storage and the direct solver's maximum front width of 3,072 can impose smaller limits. The program reports buffer_bytes and, when available, sampled_local_heap_bytes separately. Pipeline, driver and operating system usage can vary. A memory limit never switches the analysis to a CPU solver.

### Kratos integration

kratos_io.py provides from_model_part and solve_model_part. Supply explicit material cards, stages, equivalent condition loads and any block options. The adapter takes active elements in their reference configuration. It preserves node IDs, active primary fields, mixed corner pressure DOFs and homogeneous fixed DOFs. For element-specific rules, provide a weights mapping from element ID to unscaled quadrature weights. The adapter exports the shape values and gradients. For contact, other transient physics or user-defined constitutive laws, geometry alone does not supply a numerical implementation.

```python
from kratos_io import solve_model_part

result = solve_model_part(
    part, executable, {1: calibrated_card}, stages,
    bits=32, batch=8, vertical_axis=1, pressure_scale=1000.0,
    block_options={1: {"vertical": 100.0}},
)
```

Pass `backend="metal"`, `backend="cuda"` or `backend="vulkan"` together with its executable. The default is Vulkan. All four paths accept `linear_solver="direct"` or `linear_solver="bicgstab"`. The adapter checks backend, precision, convergence and solver selection before modifying the ModelPart.

The example assumes a fresh ModelPart with zero initial nodal solution fields, explicit model properties and no unconverted conditions. The adapter writes converged primary nodal values only after a complete solve. Reactions and requested histories are available in the returned object. It does not create a Kratos material restart. Run a fresh FP64 validation from the same physical initial state and load history. For that run, pass the path to the cpu64/fem_cpu executable and specify `backend="cpu", bits=64`.

For a static correction with unsupported element types, linearized_system obtains each active element or condition's DOF list and local matrix and residual on the CPU once. Its operator blocks support arbitrary named DOFs, including rotations or additional coupled fields. Assembly and solution run on the selected backend. This route represents one frozen tangent. It does not reproduce arbitrary nonlinear Kratos element updates or time schemes. Distributed partitions and master-slave constraints must be resolved before export.

For opt-in unit tests set one of `RESIDENT_METAL`, `RESIDENT_CUDA`, `RESIDENT_VK` and `RESIDENT_CPU` to its executable and set `RESIDENT_BITS` to the requested precision. Use the Kratos Python environment.

### Reading the case names

* n9 is the Texas 25 mm footing. g10 and g12 are regraded meshes with different exterior spacing. The original 10- and 12-cell grids are preserved as separate control inputs. For larger Texas runs, use `python3 cases.py texas n9.in tx101.json --stations stations.txt --max-spacing 0.68`. This splits long edges, keeps the footing edge and soil boundaries fixed, and selects BiCGStab. The spacing caps of 1.5, 0.9 and 0.68 m yield 19,800, 52,800 and 100,842 nodes.
* sg1 through sg6 and sg8 are the seven Singapore HS-Small section meshes, with seven construction stages. hs1 is a separate standard HS control.
* The standalone input fine/sgfine.json uses the same section and stage loads as sg8. From the kit directory run `./build/fem fine/sgfine.json fine-result.json 32 8 2`. Its 416 × 296 Q4 grid has 123,849 nodes, 248,052 equations and 492,544 soil integration points. This is a separate scaling test outside the 32 reference histories.
* P1-SS, P1-SSC, P1-CC and P1-MCC are 45-year reconstructions of the Skå-Edeby Area IV embankment using the two study meshes and time grids. Agreement is checked against independent numerical simulations.
* The 2D and 3D specimen cases check nodal displacement, reaction, integration-point stresses and material state. The sealed HS cases also check pore pressure. HS3 and HSS3 compare ten imposed strain prefixes including reversals and changes of shear direction with the Kratos point integrator. They are material checks without a free displacement solve.
* n9-medium and n9-fine tighten the FP32 equilibrium tolerances by factors of ten and one hundred. n9-strict uses the FP64 footing benchmark's absolute and relative global targets. These controls are excluded from completed-case speed ratios.
* The n10, n12 and hs1 controls permit 64 local HS substeps before requesting a global cutback. The main suite keeps the default maximum of 4,096. This changes when the solver retries, without accepting a partially integrated material point. The controls preserve the original meshes.

To regenerate the large input from the benchmark source directory, use

```bash
python3 cases.py singapore ../resident_section/cards.in sgfine.json --divisions 8 --max-spacing 0.5
```

The divisions count sets the number of cells per original interval. The optional spacing in metres splits the long edges of those cells into equal parts while retaining the old grid lines. The 0.5 m setting refines the far field and preserves wall stations. This lets a scaling test keep the same support locations, layer boundaries, integration model and stage schedule. A uniform increase to 11 or 12 divisions also refines the smallest cells near the excavation and may change nonlinear convergence. Always compare completed stages and residuals before using measured speedups.

