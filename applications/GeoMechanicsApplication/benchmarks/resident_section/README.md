# Singapore excavation, Section A–A

This optional benchmark evaluates the plane-strain Case C, round 1 model from the local HS-Small study. It compares standard Hardening Soil (`hs`) and HS-Small (`hss`) in seven construction stages. It uses a standalone structured solver. Existing Kratos analyses and their configured linear solvers are unaffected.

## Reproduce a run

Run these commands in this directory. The checked-in `cards.in` holds four layers of calibrated parameters for each material. It contains no displacement or reaction data. CPU builds require C++17, Eigen and OpenMP. On the Mac, use Homebrew LLVM, Eigen and libomp.

```bash
out="$PWD/../../../../output/resident/section-replay"
bash configure.sh "$out" cpu
OMP_NUM_THREADS=4 "$out/cpu64" cards.in hss 2 32 "$out/reference"
OMP_NUM_THREADS=4 "$out/cpu32" cards.in hss 2 32 "$out/screen"
```

For NVIDIA hardware, the measured environment used CUDA 13.0 and cuDSS 0.8.0.10. The standard CUDA build uses the local GPU architecture. Compilation runs both precision builds concurrently. Set `CUDSS_ROOT` to the directory containing `include/cudss.h` and `lib/libcudss.so.0`. On a CUDA 13 Linux host, the following installs the tested library in the output directory.

```bash
python3 -m pip install --target "$out/dss" --no-deps nvidia-cudss-cu13==0.8.0.10
export CUDSS_ROOT="$out/dss/nvidia/cu13"
bash configure.sh "$out" cuda-graph
"$out/cuda32" cards.in hss 2 32 "$out/screen-gpu"
"$out/cuda64" cards.in hss 2 32 "$out/reference-gpu"
```

The `cuda-graph` target uses a conditional CUDA graph between sparse solves. Its device loop evaluates residuals, searches, retries, commits and stage changes. The host reads a four-byte phase at a request for a linear solve or at termination. It invokes cuDSS on the same stream. The `cuda` target uses the same equations with a host read after each evaluation. Use separate output directories when comparing them. Profiling the sparse library also shows transfers beyond the explicit phase reads. Neither path hands the matrix or material update back to a CPU solver.

Each invocation starts afresh. The last three arguments give the number of subdivisions per base interval, the number of nominal increments per stage and an output stem. The mesh contains 896 times the square of the subdivision count. The study uses 1, 2, 3, 4, 5, 6 and 8 subdivisions and 32 nominal increments. The standard HS control can stop during the initial overburden ramp. Run it by replacing `hss` with `hs` and selecting a new output stem.

A successful process exits with code 0 and prints `RESULT completed=7`. Code 3 indicates a numerical stop, code 4 the evaluation limit, and code 1 a setup, runtime or output error. Use a fresh stem and inspect the process status. A stopped calculation can have an empty profile or only the completed prefix. In the graph build, `GRAPH evaluations` counts residual evaluations and `polls` counts host phase reads, including the last one. A prefix cannot be scored as a final excavation.

Use the local Kratos Python environment to check the executable. The tests check that an unsupported grid is rejected, a stopped standard HS run produces no final result, and HS-Small satisfies equilibrium and reproduces the independent reference at both walls. The same checks accept either precision and either CPU or CUDA executables.

```bash
OMP_NUM_THREADS=1 SECTION_EXE="$out/cpu64" ../../../../build/soil-python test_resident_section.py
```

## Inspect the results

* `<stem>.csv` contains the two walls from installation onwards. Movement in mm is positive inward and down. RL is elevation in metres. For direct comparison with the earlier study, interpolate each stage 7 inward profile to RL 94 through 110 m at 1 m intervals. Keep I69 and I70 separate.
* `<stem>-stages.csv` reports free-equilibrium norms, vertical and horizontal force checks, four strut forces per metre and cumulative accepted steps, retries and Newton corrections. Stage 1 is the drained ramp. At stage 2 the displacements are reset and the walls installed. The five excavations then reach depths of 1.5, 4.5, 7.5, 10.5 and 19 m. Each strut locks to the separation immediately before its lift.
* `total` measures from reading the card through closing the output files. `solve` includes GPU submission, synchronization and result retrieval. Compilation, assignment and setup of the external environment are excluded. Application counters do not include library-internal traffic. Compare independent Nsight Systems traces before drawing conclusions about memory transfers.

## Numerical scope

The model follows the local interpretation of [Wang et al. (2019)](https://doi.org/10.1016/j.compgeo.2018.12.004). It uses four layers, a 150 m by 83 m domain, bonded walls, fixed base, roller sides, a drained initial ramp and an element-mean undrained storage approximation after installation. It omits transient seepage and three-dimensional end effects. The wall stiffness, surcharge, cuts, layer elevations and assumptions for the water table are specific to the study.

The compact material implementation is specialized to the supplied cards. It differentiates the local update, keeps trial and accepted history separate and checks positive definiteness of the HS-Small strain memory before accepting an update. That validity test and the device allocation guard serve different purposes. Rebuilding the cards uses the [Kratos material calibration](export_cards.cc). The Mac calibration instructions are in [export_cards.sh](export_cards.sh).

The FP64 wall formulation uses displacement and rotation. FP32 applies the same elastic beam equations in terms of displacement and scaled bending moment. Continuity of end slopes and zero moments at the ends replace explicit rotations, avoiding subtraction of large stiffness terms on short elements. FP32 assembles force changes about the last equilibrium and rebuilds the full residual whenever the stage changes. FP64 uses a relative residual target of 1e-7. The FP32 screening tolerance is the larger of 0.001 and the stage scale times the smaller of 0.00015 and 0.005 times the fractional increment. Differences in accepted steps, retries and iteration counts affect timing.

In FP32 the initial guess scales the last accepted displacement increment within the same stage. A retry or a stage change clears the predictor. The implementation accumulates wall forces and the mean volume change from each accepted Newton correction. Trial line-search lengths do not change these sums. This preserves small changes in the pore-pressure term when neighbouring nodes have nearly identical displacements. The volume accumulator costs one additional FP32 value per cell. The CUDA FP32 solver also enables [two iterative refinement steps in cuDSS](https://docs.nvidia.com/cuda/cudss/0.8.0/types.html#cudssconfigparam-t). FP64 starts each increment with a zero correction, uses the original pressure evaluation and runs a fresh analysis from the same input.

The CPU path uses Eigen SparseLU. The GPU path builds one fixed sparse pattern on the host, uploads it once and reuses the symbolic analysis. With both hybrid modes disabled, reordering runs on the host and the symbolic factorization, numerical factorization and triangular solves run on the device. See [cuDSS execution phases](https://docs.nvidia.com/cuda/cudss/0.8.0/general.html). The CUDA checks sample memory in use against 24,000,000,000 bytes and reserve 512,000,000 bytes. These software checks do not partition the GPU or enforce a physical memory quota.

This is a numerical comparison of the same case. Agreement between precisions does not establish agreement with the site measurements.
