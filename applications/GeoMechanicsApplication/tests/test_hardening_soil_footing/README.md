# Texas A&M North footing

## Field measurements and loading

J.-L. Briaud and R. Gibbens (1997), [FHWA-RD-97-068](https://rosap.ntl.bts.gov/view/dot/4563),
report a cast-in-place square footing on medium-dense silty fine sand at the Riverside Campus
of Texas A&M University. Sections 4.1 and 4.2, Tables 4.1 and 4.3 and Fig. 4.5 give the
as-built dimensions and ground conditions. The test used a central hydraulic jack and a load
cell. The measured settlement is the average of the four corners. Section 4.3.1 and Fig. 4.12
give a monotonic envelope after 30-minute holds with the unload/reload loops removed.

The nominal first-loading levels were 0.89, 1.78, 2.67, 3.56, 4.45, 5.34, 6.23, 7.12, 8.01,
8.90, 9.79 and 10.24 MN (Figs. C.12–C.13). Fig. B.8 includes the cycles and Fig. C.14 records
a longer hold at 4.45 MN. The displacement-controlled comparison follows the monotonic envelope.
The 25 mm comparison follows the first unloading. Approximate readings from
[Fig. B.8](https://rosap.ntl.bts.gov/view/dot/4563/dot_4563_DS1.pdf#page=181)
give the following loading sequence, with about 1 mm reading uncertainty.

| Peak load (kN) | First hold (mm) | At nominal zero load (mm) | Reload to peak (mm) |
| ---: | ---: | ---: | ---: |
| 4,450 | 17.9 | 10.8 | 21.6 |
| 8,010 | 70.4 | 55.1 | 81.2 |
| 9,790 | 117.5 | 99.5 | 133.3 |
| 10,240 | 147.6 | 129.2 | — |

The monotonic calculation omits these cycles, variable holding times, reaction shafts
and adjacent foundations. The settlement at 4,450 kN increased by 3.7 mm between
the end of the initial hold and reloading. This includes both history and time effects.

[Table 5.5](https://rosap.ntl.bts.gov/view/dot/4563/dot_4563_DS1.pdf#page=70) gives the
following targets. Settlement and applied force are positive downward.

| Settlement (mm) | Load (kN) | Interpretation |
| ---: | ---: | --- |
| 25 | 5,200 | Primary comparison at 0.83% of the footing width |
| 150 | 10,250 | Large-displacement diagnostic at 4.99% of the width |

At the load corresponding to **25 mm**, measured creep from 1 to 30 minutes was 2.4 mm.
This implies 22.6 mm at 1 minute, 9.6% below the 30-minute settlement. A power law through
those two points gives an exponent of $\ln(25/22.6)/\ln(30)=0.02967$. The holds cannot be
resolved by a rate-independent calculation. The original table values are used without correction.

## Materials and provenance

Use kN, m, kPa and tonnes. The sand is the calibrated HSM card in M. Amrane (2025),
[Journal of Engineering and Applied Science 72, 33](https://doi.org/10.1186/s44147-025-00602-2),
Table 1, row *After*. The paper reports calibration using foundation measurements as well as
laboratory tests (pp. 9 and 14). This study assesses transfer to a three-dimensional model
with fixed inputs. It cannot establish blind predictive accuracy.

| Input | Value | Basis |
| --- | ---: | --- |
| Footing side, thickness, embedment (m) | 3.004, 1.219, 0.762 | FHWA Table 4.1, footing 1 |
| Water table, clay top below ground (m) | 4.9, 11 | FHWA §4.2.1, Fig. 4.5 |
| $E_{50}^{ref}, E_{oed}^{ref}, E_{ur}^{ref}$ (kPa) | 18,000, 22,000, 90,000 | Amrane Table 1 |
| $c'$ (kPa), $\phi',\psi$ (degrees) | 0.01, 36, 6 | Amrane Table 1 |
| $\nu_{ur},m,K_0^{NC}$ | 0.2, 0.5, 0.41 | Amrane Table 1 |
| $p_{ref}$ (kPa), $R_f$ | 100, 0.9 | Assumptions, absent from Table 1 |
| Minimum confinement for stiffness (kPa) | 0.05 | Numerical assumption, no change to strength |
| Natural sand unit weight (kN/m³), $e$, $G_s$ | 15.65, 0.75, 2.66 | FHWA Tables 4.3 and A.4, 3 m sample |
| Saturated sand unit weight (kN/m³) | 19.11549 | $9.81(G_s+e)/(1+e)$ |
| Water and concrete unit weights (kN/m³) | 9.81, 24 | Assumed |
| Saturated clay unit weight (kN/m³), porosity | 20, 0.38 | Assumed support layer |
| Clay linear $E$ (kPa), $\nu$, $K_0$ | 100,000, 0.30, 0.50 | Assumed stiff clay |

The entire sand layer uses one card. The 0.6 m sample had a natural unit weight of 15.28 kN/m³
and $e=0.78$. The site description suggests light overconsolidation from desiccation and
prior grading. The calculation uses the minimum admissible initial cap because the local
preconsolidation stress is uncertain. Dilatancy cutoff is disabled. The clay extends at least
to 33 m depth in the field. Keep the model base within the assumed support layer.

Set $n=e/(1+e)$, mass density of water to 1 t/m³, grain density to $G_s$ t/m³ and
the sand residual saturation to $(15.65/9.81-(1-n)G_s)/n$. This represents the natural
weight above the water table and full saturation below it. Set the clay grain density from
the saturated bulk weight and porosity. All pore pressures are prescribed, with Biot
coefficient 1, a grain bulk modulus of 36 GPa and minimum relative permeability of $10^{-4}$.
The latter two are auxiliary input assumptions for the drained formulation.
Vertical coordinate $z$ increases upward. Kratos water pressure is
$9.81\min(0,z+4.9)$ kPa, with zero suction above the water table.

## Quarter-domain calculation

The script builds a graded grid of `UPwSmallStrainElement3D8N` elements with interfaces
at the footing base, water table and clay top. Coordinates range from 0 to $L$ in both
horizontal directions. Set zero normal displacement on both symmetry planes and the far
vertical boundaries, with all displacements fixed at depth $D$. The top 0.762 m is
represented by its equivalent overburden pressure. This retains geostatic loading at the
correct excavation depth while neglecting the stiffness and lateral restraint of the cover.
Discontinuous exterior and footprint loads use separate surface and normal-load conditions.
The interface is smooth with full contact, no uplift or side friction, and no rotation.

Use the 1 m of prior grading reported in FHWA section 4.2.1, with 0.5–1.5 m indicated by Fig. 4.5.
The exact local history is unknown. [Sakleshpur et al. (2021), Tables 2.12–2.13](https://doi.org/10.5703/1288284317348)
also use 1 m of prior removal. Keep all depths and the water level referenced to the test grade.

1. Establish $K_0$ with gravity, fixed hydrostatic pressure, an elastic sand law using
   $E_{ur}^{ref}$ and $\nu_{ur}$ and uniform surcharge $p_0+15.65=27.5753$ kPa.
   Here $p_0=0.762(15.65)=11.9253$ kPa is the cover at test grade.
2. Switch the sand to `GeoHardeningSoilLaw3D` at the equilibrated effective stress.
   Remove the grading surcharge uniformly in four increments. Keep the cap and
   shear histories during unloading. For zero prior grading, start at $p_0$ and
   switch laws at excavation.
3. Remove $p_0$ beneath the footing in eight increments. Retain it outside the footprint.
4. Apply fresh concrete weight as $p_f=1.219(24)=29.256$ kPa in 16 increments.
   The nodes remain free to move vertically during placement.
5. Reset displacements. Keep $p_f$ applied, constrain vertical motion beneath the rigid
   footing, record the zero-increment datum and then prescribe equal downward increments.
   Pseudo-time controls step size only. Newton iterations use GMRES. Extrapolate the
   last accepted displacement increment, with a smooth trial field at the first step.
   If a predictor or iteration leaves the compressive domain, retry with the standard
   analysis step reduction. On exhaustion the run fails and retains the accepted CSV rows.

Let $B=3.004$ m, $A=\sum_{base}R_z$, $p$ be the pressure under the plate and $S$ the
exterior surcharge. The quarter weight with cover at test grade is
$W=L^2[4.9\gamma_{nat}+(11-4.9)\gamma_{sat}+(D-11)\gamma_{clay}]$.
With $R=-\sum_{footing}R_z$ on the constrained bed and zero before loading, the full
incremental load $Q$ and vertical residual $r$ in kN are

$$
Q=4(R-R_0), \qquad
r=4\left[A-W-L^2(S-p_0)-(B/2)^2(p-S)-R\right].
$$

$R_0$ is the reaction at the displacement datum. The full excavated and concrete
weights are 107.61 and 264.01 kN. The calculated jack force excludes both.

## Reproduction

Use a testing-enabled Kratos build with GeoMechanicsApplication on `PYTHONPATH`.
From the GeoMechanicsApplication `tests` directory, check the fixed sand card first.

```sh
export OMP_NUM_THREADS=1
lab=test_element_lab/hardening_soil/laboratory
out=$(mktemp -d)
python3 hardening_soil_benchmarks.py "$out/t8.csv" --texas --substeps 8
python3 hardening_soil_benchmarks.py "$out/t16.csv" --texas --substeps 16
python3 "$lab/refinement.py" "$out/t8.csv" "$out/t16.csv" "$out/texas-steps.csv"
python3 "$lab/compare_laboratory.py" "$out/t16.csv" --output "$out"
python3 -m unittest test_hardening_soil_footing
```

The validation class includes the full 25 mm calculation. Example single-thread
runtimes for the nine-cell model were 10 min on macOS ARM64 and 19 min on Linux
x86-64. For the refinement study run

```sh
for n in 6 7 8 9; do
    python3 hardening_soil_footing.py --divisions "$n" "$out/mesh$n.csv"
done
python3 hardening_soil_footing.py --step-mm 0.25 "$out/half.csv"
python3 hardening_soil_footing.py --step-mm 0.125 "$out/quarter.csv"
python3 hardening_soil_footing.py --extent 30 --bottom 30 "$out/domain.csv"
python3 hardening_soil_footing.py --extent 32 --bottom 32 "$out/domain32.csv"
python3 hardening_soil_footing.py --refine-depth "$out/deep.csv"
python3 hardening_soil_footing.py --floor 0.005 "$out/floor.csv"
python3 test_hardening_soil_footing/compare_footing.py "$out/mesh9.csv" \
    "$out/mesh6.csv" "$out/mesh7.csv" "$out/mesh8.csv" "$out/half.csv" \
    "$out/quarter.csv" "$out/domain.csv" "$out/domain32.csv" "$out/deep.csv" \
    "$out/floor.csv" --output "$out"
```

`--divisions` is the cell count $n$ across a half-footing. The pitch $B/(2n)$ is
also the first vertical and exterior pitch. Grow cells by 60% away from the footing
and merge short end intervals. Below the water table start at 1.9 m in sand and
3.5 m in clay. `--refine-depth` bisects all those deep layers. `--extent` and
`--bottom` set $L$ and $D$ in m. The defaults are $n=9$, $L=D=24$ m, 0.5 mm steps
to 25 mm and one thread. Each row gives settlement, full incremental load and force
residual. The first comparison input is the baseline. Add `--plot` to either comparison
command for optional Matplotlib overlays. Compare at measured settlements by linear
interpolation within the computed range. Exclude the two table anchors from the RMSE.

To check whether a coarse mesh can reach the diagnostic settlement, use
one cell per half-width and refine the prescribed step separately.

```sh
for ds in 0.5 0.25 0.125; do
    python3 hardening_soil_footing.py --divisions 1 --settlement-mm 150 \
        --step-mm "$ds" "$out/one-$ds.csv"
done
python3 test_hardening_soil_footing/compare_footing.py "$out/mesh9.csv" \
    "$out"/one-*.csv --output "$out/diagnostic"
```

The following are separate limit tests. Run individually and retain the last
accepted settlement even when the analysis exits with an error.

```sh
python3 hardening_soil_footing.py --divisions 10 "$out/mesh10.csv"
python3 hardening_soil_footing.py --settlement-mm 150 "$out/diagnostic.csv"
python3 hardening_soil_footing.py --divisions 4 --settlement-mm 150 "$out/coarse.csv"
python3 hardening_soil_footing.py --divisions 2 --settlement-mm 150 "$out/two.csv"
```

## Results

The [laboratory card](../test_element_lab/hardening_soil/laboratory/MaterialParametersTexas.json)
is unchanged between drained triaxial and footing calculations. Axial strain increases
to 16%. Halving the strain increment from 0.0125 to 0.00625 percentage points changes
$q$ by at most 0.010 kPa and no monitored response by more than 0.071% of its scale.

| Cell (kPa) | Observations | RMSE vs measured $q$ (kPa) | RMSE vs PLAXIS $q$ (kPa) |
| ---: | ---: | ---: | ---: |
| 34.5 | 4 | 6.77 | 1.35 |
| 138 | 6 | 21.51 | 5.55 |
| 345 | 6 | 31.72 | 15.14 |

| 3D case | Elements | $Q$ at 25 mm (kN) | Change vs baseline |
| --- | ---: | ---: | ---: |
| 6 cells | 2,250 | 1,540.97 | +3.16% |
| 7 cells | 2,816 | 1,513.63 | +1.33% |
| 8 cells | 3,179 | 1,501.02 | +0.49% |
| 9 cells | 3,971 | 1,493.77 | — |
| 0.25 mm | 3,971 | 1,494.59 | +0.055% |
| 0.125 mm | 3,971 | 1,495.02 | +0.084% |
| $L=D=30$ m | 3,971 | 1,492.20 | −0.105% |
| $L=D=32$ m | 3,971 | 1,491.89 | −0.126% |
| Bisected deep layers | 5,776 | 1,474.82 | −1.27% |
| Floor 0.005 kPa | 3,971 | 1,493.75 | −0.00135% |

These loads predate the error control of local steps. With it the 9-cell
baseline gives 1,493.82 kN (+0.004%). The other rows have not been repeated.

Successive mesh changes relative to the finer result are 1.81%, 0.84% and 0.49%.
The largest absolute vertical residual for the baseline is $1.46\times10^{-6}$ kN
or less. The macOS and Linux runs both added a step at 23.25 mm
and agreed within $10^{-8}$ kN at 25 mm. A different cutback history
can change the last decimals.
Ten cells reach 23.07 mm. At 23 mm the nine- and ten-cell results differ by
0.25%. These checks support the service-load comparison on the stated
meshes. They do not establish convergence at 25 mm on arbitrarily fine meshes.

The 25 mm discrepancy is **−3,706 kN (−71.27%)**. Over the five common figure
points up to 25 mm, load RMSE is 2,304 kN for Kratos and 2,424 kN for the
published axisymmetric model. The discrepancy is already large before the first
major unloading. The fixed card extrapolates stiffness below the lowest laboratory
confinement. In-situ structure, desiccation, contact conditions and small-strain
stiffness are uncertain. The 3D study keeps the published parameters fixed.

As a history sensitivity run `--divisions 4 --grading-depth h` with $h=0,0.5,1,1.5$ m.
This coarser mesh gives 1,335, 1,475, 1,614 and 1,751 kN respectively. Do not use
this range to correct the refined result. On the nine-cell mesh the 0.5 m case
gives 1,369 kN. The ungraded case stops during placement and the 1.5 m case near
23.5 mm.

### Large-settlement diagnostic

The last accepted settlement depends strongly on the cell size $h=1502/n$ mm
at the edge of the plate. The table uses the original material card and
0.5 mm steps. The 150 mm target terminates the one-cell run. The other runs
exhaust the step reductions as the minor compression outside the bed approaches zero.

| Cells per half-width | Load at 25 mm (kN) | Last settlement $s$ (mm) | $s/h$ | Last load (kN) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2,207 | 150.00 | 0.100 | 10,397 |
| 2 | 1,800 | 108.21 | 0.144 | 6,408 |
| 4 | 1,614 | 53.97 | 0.144 | 3,126 |
| 9 | 1,494 | 25.18 | 0.151 | 1,503 |

The one-cell result at 150 mm is 1.44% above the measured 10,250 kN.
At 25 mm it is 57.57% below the measured load and 47.72% above the
nine-cell result. At 100 mm, changing from one to two cells reduces
the load from 7,310 to 5,983 kN. Refining the step to 0.25 and 0.125 mm
on the one-cell mesh gives 10,398.44 and 10,399.02 kN at 150 mm.
The small step sensitivity on that mesh does not establish spatial convergence.
The coarse endpoint provides no estimate of the refined bearing capacity.
Larger movements would require a finite-deformation analysis with an
appropriate soil–footing interface.

To diagnose the limit, sample `CAUCHY_STRESS_VECTOR` and `ENGINEERING_STRAIN_VECTOR`
at all sand integration points after each accepted load step. Build symmetric tensors
in `xx, yy, zz, xy, yz, xz` order, halving the three engineering shear strains.
Take the smallest eigenvalue of the negated stress tensor and the largest absolute
eigenvalue of the strain tensor over all points. On the nine-cell mesh at 25 mm
these give 0.01737 kPa and 4.85%. The last accepted step on both macOS and
Linux is 25.17578 mm with a minimum compression of $1.11\times10^{-5}$ kPa
and a maximum strain magnitude of 4.89%. On macOS the next trial exhausts
the local compressive return at two symmetric points adjacent to the
corner. A rejected displacement predictor is insufficient
to establish a limit on the equilibrium path.

## Offline observations

* `texas_footing.csv` samples the FHWA Fig. 4.12 envelope. Read the square centers on
  the North-only reproduction in Fig. 6.9 and cross-check them against Fig. 4.12.
  At 150 dpi on PDF page 95 the vertical axis maps 343.5 to 1282 pixels to 0 to 160 mm.
  Round to 0.1 mm and allow approximately 1 mm reading uncertainty. The nominal levels
  of 5.34 and 8.90 MN in Figs. C.12–C.13 have no corresponding monotonic points.
  The separate `table` records preserve Table 5.5 despite small differences from the plot.
  FHWA report documentation item 18 states unrestricted distribution. Only measured facts
  and derived numerical observations are included. The PDF SHA-256 is
  `c262ba3d57901c17884ef625ec3b7f4e59a13e26736d0e86cac2d20bb0ec394d`.
* `texas_triaxial.csv` contains Amrane Fig. 5a, reconstituted drained tests labelled as
  3 m samples, and the separate PLAXIS calculations. Use positive axial compression in
  percent and deviatoric stress in kPa. Confine at 34.5, 138 and 345 kPa. The shortest
  numerical curve ends before 6% strain. RMSE uses common samples from 0.5% to 4%
  or 10% strain. The reference peak is the maximum sampled value. The Kratos peak
  is the maximum over the full simulation through 16% strain. The Mohr–Coulomb limiting stresses are
  98.43, 393.59 and 983.92 kPa at these pressures. Independent Figure 5a marker and
  path sampling differ by less than 1 kPa at the selected points. At 10% strain the
  138 and 345 kPa tests give 408 and 961 kPa. The FHWA 3 m sample (Fig. A.14) gives
  approximately 490 and 860 kPa, while the FHWA 0.6 m sample (Fig. A.12) gives about
  410 and 960 kPa. The apparent depth conflict precludes combining these datasets.
* `texas_axisymmetric.csv` gives the increasing-load envelope of the red HSM calculation
  in Amrane Fig. 11a. This PLAXIS model used a 3.38 m diameter equivalent circle and
  15-node triangles. Retain a path vertex when its load exceeds all earlier loads.
  At 25 mm the digitized load of 1,192 kN is 4,008 kN (77.1%) below the tabulated
  field load. The RMSE over the nine overlapping FHWA marker settlements from 1.8 to
  117.4 mm is 3,897 kN. The curve ends before 150 mm.
  Following the very-small-strain analysis on pages 15–17, Fig. 14a gives a
  second HSM curve, about 3,182 kN at 25 mm. On page 17 map $x=160.199$ to
  $273.794$ pt to 0 to 12,000 kN and $y=408.860$ to $568.261$ pt to 0 to 160 mm.
  Both comparisons use the plotted load units. The paper does not specify a
  complete, unique input card for each calculation.
* For both Amrane figures use PDF path vertices and linear interpolation, with the origin
  at the upper left of each page. On page 11, map $x=152.403$ to $277.703$ pt to 0 to 16%
  strain, and $y=548.349$ to $462.369$ pt to 0 to 1,200 kPa. On page 15, map
  $x=151.433$ to $283.575$ pt to 0 to 12,000 kN and $y=111.963$ to $269.699$ pt to
  0 to 160 mm. Use the common origin and interpolate at the sampled settlements,
  including the overlapping FHWA markers. Round stresses and loads to integers. These are plot-derived
  approximations. Amrane © 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
  with [CC0](https://creativecommons.org/publicdomain/zero/1.0/) applied to article data
  unless otherwise credited. Changes include selection, digitization, envelope extraction,
  interpolation and rounding. The PDF SHA-256 is
  `7a3c05ee05a5fb76841e6e4068135bf432ef27336e915229408cf5eb435baafc`.
