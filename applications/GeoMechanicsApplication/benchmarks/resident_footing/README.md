# North footing benchmark

This standalone benchmark is opt-in. Existing Kratos analyses still use their configured solver. The local Kratos build and the six soil law registrations are separate from this standalone driver.

## Run on this Mac

From the repository root, build the Apple executable once and run the entire screen and verification sequence with one Python command.

```bash
bench="$PWD/applications/GeoMechanicsApplication/benchmarks/resident_footing"
out="$PWD/output/resident/replay"
bash "$bench/configure.sh" "$out" metal
OMP_NUM_THREADS=1 build/soil-python "$bench/run_case.py" "$out/metal32" "$out/check" --validate --threads 1
```

Omit `--validate` for screening alone. The single-thread reference reproduced the saved regression sequence in repeated runs. The `--threads` option controls the independent Kratos solve. Its default is two. Use a new output directory for each case. The script saves the independent screen in `screen.csv` and starts Kratos FP64 afresh from the physical inputs. It writes the reference to `kratos.csv` and the differences at common settlement values to `comparison.csv`.

If Kratos visits additional displacements after a cutback, the script also saves a second GPU run in `replay.csv` with those displacements requested. See `replay-comparison.csv` for its errors. Neither loads nor constitutive states enter the replay. The GPU can still cut back elsewhere. The log identifies any stations visited by only one solver. Different accepted loading histories can affect the result of a path-dependent soil model. Check the history alongside the load differences.

### Run the individual steps

From the Kratos repository root, use the existing local Kratos environment to generate a fresh input. The compiler and OpenMP runtime for the CPU target come from Homebrew LLVM and libomp. The Metal target uses Apple clang and the system frameworks.

```bash
bench="$PWD/applications/GeoMechanicsApplication/benchmarks/resident_footing"
out="$PWD/output/resident/replay"
mkdir -p "$out"
build/soil-python "$bench/prepare.py" "$out/n9.in"
bash "$bench/configure.sh" "$out" cpu
bash "$bench/configure.sh" "$out" metal
export FOOTING_SRC="$bench"

# Independent screening with the 0.5 mm schedule
"$out/metal32" "$out/n9.in" "$out/screen.csv" 25 0.5

# Fresh FP64 reference from the original Kratos driver
OMP_NUM_THREADS=2 build/soil-python applications/GeoMechanicsApplication/tests/hardening_soil_footing.py --threads 2 "$out/kratos.csv"

# The recorded reference stepped through 23.25 mm after a rejected trial.
# Request that additional displacement in each comparison. No loads are supplied.
printf '23.25\n' > "$out/stations.txt"
"$out/metal32" "$out/n9.in" "$out/metal.csv" 25 0.5 "$out/stations.txt"
OMP_NUM_THREADS=2 "$out/cpu32" "$out/n9.in" "$out/cpu32.csv" 25 0.5 "$out/stations.txt"
OMP_NUM_THREADS=2 "$out/cpu64" "$out/n9.in" "$out/cpu64.csv" 25 0.5 "$out/stations.txt"
```

Metal estimates how much work to submit before checking progress. This estimate affects polling only. On the recorded 9-cell run and the 10- and 12-cell regraded meshes, one submission covered the entire 25 mm solve at 0.5 mm increments. The regraded 0.125 mm runs also finished in a single submission. Longer histories or larger meshes may need more. The host reads one 4-byte control word per submission. All numerical arrays stay in place. The Metal material kernel writes the tangent array by quadrature point across cells. This lets lanes assembling adjacent cells read neighboring coefficients without moving the array. The CPU retains its element-major traversal.

The exported input and extra station file are reusable. The input comes from the original driver's mesh and material definitions. It contains no reference solution. For a different reference history, use only its additional settlement coordinates as checkpoints. To exercise automatic stepping, omit the extra station file.

### Run the regression checks

Choose the executable under test. The following runs four checks, including a two-cell staged footing and rejection of an oversized mesh before device allocation.

```bash
OMP_NUM_THREADS=1 FOOTING_EXE="$out/metal32" build/soil-python "$bench/test_resident_footing.py"
```

The same command accepts `cpu32`, `cpu64`, `cuda32` or `cuda64` where available. The reference loads use the two-cell mesh, checked independently with Kratos AMGCL and sparse LU.

## Run on an NVIDIA machine

Copy the benchmark directory and the two data files to the machine. In the benchmark directory, place the data files next to the source and use a CUDA toolkit with nvcc, a compatible C++17 host compiler and the target GPU visible. The default build detects the local GPU architecture.

```bash
bash configure.sh bin cuda-ordered
bin/cuda32 n9.in screening.csv 25 0.5
bin/cuda64 n9.in validation.csv 25 0.5
```

All CUDA targets build both precisions. Use distinct output directories when comparing targets. The conditional targets were tested on CUDA 13.0.

| Build target | Device control | Dot products |
|---|---|---|
| `cuda` | Host submits batches and polls one scalar per batch | A single block processes each reduction |
| `cuda-graph` | A CUDA Graph WHILE node repeats until convergence or a bounded stop | Same arithmetic as `cuda` |
| `cuda-fused` | Same device control as `cuda-graph` | Matrix products and residual updates also produce partial dot products |
| `cuda-ordered` | Same device control as `cuda-graph` | Same as `cuda-fused`, with quadrature-major tangent storage during assembly |

The commands above run two independent solves. For the timed 52-station comparison append `stations.txt` to both calls. This contains only the extra 23.25 mm displacement. On the A100 the ordered version was fastest in both precisions. Its curves and stage diagnostics were identical to the fused version for the same precision.

Metal, `cuda-fused` and `cuda-ordered` reuse the space for material validity flags between the equilibrium check and the next material evaluation. A second kernel finishes the reduction and advances the linear solver. This changes floating-point summation order. Check the accepted stations and iteration counts when comparing precision or runtime.

All builds can use the full host CPU allocation. On Linux the Colab tests constrained only the solver process with taskset, first to the first two permitted logical CPUs and then to all permitted CPUs. The CUDA solver submits from a single host thread. Allowing all host CPUs does not initiate a second CPU solve. CUDA FP64 should be checked against the existing CPU FP64 Kratos analysis for each new case.

### Check the GPU boundary

Use a separate process for each profile. Keep the profile output out of the timing medians. The following example assumes the conditional build and the extra station file above.

```bash
nsys profile --sample=none --cpuctxsw=none --trace=cuda --cuda-graph-trace=graph -o north64 bin/cuda64 n9.in traced.csv 25 0.5 stations.txt
compute-sanitizer --tool memcheck --error-exitcode 25 bin/cuda64 n9.in checked.csv 25 0.5 stations.txt
cmp traced.csv checked.csv
cmp traced.csv.steps checked.csv.steps
```

The 9-cell conditional graph contains numerical kernels only. There are two setup uploads, one graph submission for the iteration loop and two retrievals at the end. Graph-level tracing can hide work inside a graph. The absence of copy nodes in this loop is also verifiable in [engine.h](engine.h). Batched CUDA submits additional work if the action returned by the previous batch requests it. Its final status read confirms completion.

On the Colab Tesla T4, two attempts at per-node tracing of the FP64 conditional path reported an illegal memory access. The second attempt used CUDA 13.0 and Nsight Systems 2025.3.1. Whole-graph tracing, ordinary execution and Compute Sanitizer matched the reference curve and step file for that executable. The cause of the node-level failure remains undetermined. Per-node collection of the batched FP64 build also failed on this T4. The per-kernel FP64 measurements used the batched build on L4 and A100.

## Read the outputs

* The curve CSV contains the incremental full-footing load, prescribed displacement and vertical force imbalance in kN and mm. The calculation models one quarter with symmetry and reports the reaction multiplied by four.
* The companion `.csv.steps` gives stage progress, free-equilibrium residual, Newton corrections, cumulative linear iterations and retries, and two effective stresses at the first integration point of element 1. Compression is positive. Before loading, position counts stage increments. During loading, it gives the settlement in mm. A zero pre-loading load or imbalance field means that the loading diagnostic is inactive. K0 is initialized analytically.
* `total` spans input parsing, engine setup, solution and CSV writes. `solve` includes submissions, waits, and retrieval of the results. For CUDA it includes graph construction. The device timing is the sum of Metal command buffer intervals or the CUDA event interval around graph execution. Those intervals are not kernel-only timings. Do not add them to the solver wall time.
* `commands` counts launched kernels, including those returning immediately after a convergence check. `polls` gives completion checks. Only GPU runs have device transfers. CPU builds reuse the bookkeeping fields.
* Metal starts with one to sixteen batches in one command buffer. The number depends on the mesh, increment size and station count. For meshes up to 100,000 nodes, the first batch count times the number of nodes is capped at 100,000. Larger meshes use one batch per submission. The estimate affects host synchronization only. Each batch contains 256 groups of one possible Newton evaluation and up to 16 BiCGStab iterations. Additional submissions contain one batch each. A single completion check means the host first reads the shared action after the entire solution. The batched CUDA path submits 32 groups of up to 32 iterations. Conditional CUDA graphs repeat one group at a time without a host progress check. The solver decides what to execute next on the device. A rejected trial leaves the last accepted history and equilibrium untouched. The host exits on an explicit failure, without substituting CPU arithmetic.
* The 24 GB CUDA guard uses decimal bytes. It checks available memory with a 512 MB reserve and samples total device memory in use after allocation, after graph construction and upon completion of each batch or the conditional graph. It is a software check. It does not limit memory bandwidth, disable compute units, enforce an operating-system allocation quota or guarantee observation of short peaks. The single workspace also uses signed 32-bit element offsets. Those offsets constrain large grids before the nominal 24 GB ceiling.

## Domain of the experiment

This implementation uses the [North example](../../tests/test_hardening_soil_footing/README.md), a symmetric rectangular grid of eight-node bricks with eight integration points per cell. It assumes a fixed water-pressure field, horizontal layers, linear clay and the standard Hardening Soil Texas sand card with exponent 0.5, positive cohesion and continuous Rowe dilatancy. It eliminates prescribed water degrees of freedom. It uses the one-dimensional K0 equilibrium for this geometry, then solves grading, excavation, placement and monotone loading. It carries increments from the previous equilibrium to reduce subtraction of large nearly equal forces in FP32.

The CPU and GPU benchmark targets share the same point update, assembled block stencil, diagonal scaling and BiCGStab algorithm. Their reductions and matrix-vector implementations differ. Setup calibrates the sand parameters on the CPU in double precision in both modes. FP32 uses a linear relative tolerance of 5e-4 and a free residual target of max(0.0002 kN, 0.00015 × initial norm). FP64 uses 1e-7 and max(1e-8 kN, 1e-7 × initial norm). The local stress tolerance is 1.8e-6 or 2e-12 times the stress scale. See [Kratos settings](../../tests/test_hardening_soil_footing/ProjectParameters.json) for the independent reference with AMGCL, ILU0 and GMRES. Its error criteria and K0 solve differ. The Kratos law now also subdivides local steps to control their error. This solver still takes one local step per increment. On the two-cell test mesh this changed the Kratos loads by at most 0.03 kN (0.006%) at 5, 10, 20 and 25 mm. The recorded comparisons in this document predate that change.

The resident solver returns a reaction curve and a compact diagnostic history. It does not export complete nodal and integration-point fields, solve a coupled flow problem, or cover arbitrary Kratos meshes, HS-Small, either Soft Soil variant or the Cam Clay family. FP64 validation starts from the same physical inputs and recomputes the history from scratch.
