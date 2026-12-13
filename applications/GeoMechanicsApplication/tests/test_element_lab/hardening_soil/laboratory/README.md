# Hardening Soil element tests

These homogeneous tests compare the [constitutive model](../../../../custom_constitutive/hardening_soil/README.md)
with independent calculations, laboratory measurements and published numerical
curves. See [source data](fixtures/README.md) for the references, units, licenses,
checksums, interpolation and plot-reading uncertainties. See the
[Texas sand tests and North footing](../../../test_hardening_soil_footing/README.md)
for the separate field study.

## Reproduction

Build GeoMechanicsApplication with LinearSolversApplication and
StructuralMechanicsApplication. From the GeoMechanicsApplication `tests` directory,
with Kratos on the Python path, run

```sh
export OMP_NUM_THREADS=1
python3 -m unittest test_element_lab -k hardening_soil
python3 -m unittest test_hardening_soil_validation

lab=test_element_lab/hardening_soil/laboratory
out=$(mktemp -d)
python3 hardening_soil_benchmarks.py "$out/a4.csv" --substeps 4
python3 hardening_soil_benchmarks.py "$out/a8.csv" --substeps 8
python3 hardening_soil_benchmarks.py "$out/a16.csv" --substeps 16
python3 hardening_soil_benchmarks.py "$out/b8.csv" --dimension 3 --substeps 8
python3 "$lab/refinement.py" "$out/a4.csv" "$out/a8.csv" "$out/steps-4-8.csv"
python3 "$lab/refinement.py" "$out/a8.csv" "$out/a16.csv" "$out/steps-8-16.csv"
python3 "$lab/refinement.py" "$out/a8.csv" "$out/b8.csv" "$out/geometry.csv"
python3 "$lab/compare_laboratory.py" "$out/a16.csv" --output "$out"
```

The last command writes `differences.csv` and `metrics.csv`. Add `--plot` with
Matplotlib installed for four sets of overlays. All tests and tables run
offline without plotting packages. Each run starts a fresh model. Input
tables are in acquisition order, including duplicated measurements at
reversals. `--substeps` divides each control interval equally. Only converged
states at the requested subdivisions enter the output.

## Specimen and measurements

The two displacement–pressure elements are a unit-radius axisymmetric
cylinder (Q8/P4) and a unit cube (H20/P8), both 1 m high without gravity.
The axisymmetric element uses the four-component law. The first stage
equilibrates uniform effective stress with fixed zero pore pressure.
The next stage starts at this datum. Triaxial loading prescribes homogeneous
axial strain, with total normal traction on the lateral faces. A single
radial degree of freedom in 3D enforces transverse symmetry at plastic
edges. The oedometer fixes lateral displacement. All top nodes share one
unknown vertical displacement under a prescribed platen load. The
axisymmetric top line load includes $2\pi r$.

All tables use compression-positive effective stresses in kPa and strains
in percent, with $q=s_v-s_r$ and $p'=s_r+q/3$. Output includes the shear
history, cap pressure, equilibrium errors and integration-point spread.
The driver checks the reaction divided by the cross section independently
of the stress output. Drained runs use `CONSTANT_PW_FIELD` and zero water
pressure. Sealed runs use `FULLY_COUPLED` without imposed pressure or flux,
unit Biot coefficient, saturated porosity 0.47, water bulk modulus 2.2 GPa
and grain modulus 36 GPa. The sealed checks use

```math
\Delta u=-\Delta p_w=s_{r,\mathrm{total}}-s_r,\qquad
\Delta\varepsilon_v=\left[(1-n)/K_s+n/K_w\right]\Delta u .
```

Here $\varepsilon_v$ is a fraction. Multiplying **both** moduli by 1,000
approximates the incompressible limit without changing the soil card.

| Material | $E_{50}^\mathrm{ref}$ | $E_\mathrm{oed}^\mathrm{ref}$ | $E_\mathrm{ur}^\mathrm{ref}$ | $\nu_\mathrm{ur}$ | $m$ | $R_f$ | $\phi$ | $\psi$ | $K_0^\mathrm{NC}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Hostun | 20,000 | 16,000 | 60,000 | 0.20 | 0.650 | 0.900 | 34° | 0° | 0.4408071 |
| Karlsruhe | 20,972.496 | 21,656.676 | 107,278.656 | 0.094 | 0.677 | 0.952 | 37.423° | 7.594° | 0.408 |

Moduli are in kPa at 100 kPa. Both cards have $c'=0$, a 0.01 kPa stiffness
floor, no void cutoff and the smallest initially enclosing surfaces.
For Hostun the oedometric modulus follows $E_s/E_{50}=0.8$, $K_0=1-\sin\phi$
and $R_f=0.9$ are assumptions. Raising the floor to 1 kPa changes none of
the triaxial stresses by more than $10^{-6}$ kPa. Karlsruhe uses the fixed
MLpFEM machine-learning card throughout.

## Numerical verification

At 100 kPa the virgin Hostun tangent is 16,000 kPa and $K_0=0.4408071$.
From 25 kPa the axial compressions at 50, 100 and 200 kPa are 0.301807%,
0.686478% and 1.176765%. On unloading, $ds_r/ds_v=\nu/(1-\nu)=0.25$,
so the minimum stress changes direction at 50.881892 kPa. Subdivide there
on both traversals. Compression at 25 kPa is then 0.815197%. Reloading
recovers the previous maximum. The measured loops overlap, so this final
reload is an analytical check.

The following results at 2% axial compression use 16 subdivisions. The
independent calculation integrates the principal compliance with either
fixed radial stress, finite water storage or zero volume change.
For the last two rows, the elements retain 1/1,000 of the original storage
and the independent columns use exactly zero storage. At the same finite
storage as these elements, the independent $q$ values are 303.570 and
584.034 kPa and the pressure ratios are 0.487194 and 0.464840.
Here $\sigma_c$ is the total cell pressure. Cell pressures and $q$ are in kPa.
For $s_r=300$ kPa the drained strength is 761.1396 kPa. Reversing from
16.3% gives $E_\mathrm{ur}=122\,540.62$ kPa.

| Test | Cell | Element $q$ | Independent $q$ | Volume (%) | Element $\Delta u/\sigma_c$ | Independent $\Delta u/\sigma_c$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Drained | 300 | 505.568 | 505.634 | 0.654589 | 0 | 0 |
| Sealed | 300 | 304.479 | 304.482 | 0.003325 | 0.485300 | 0.485307 |
| Sealed | 600 | 586.551 | 586.559 | 0.006327 | 0.461798 | 0.461806 |
| Stiff fluid and grains | 300 | 303.566 | 303.569 | 0.000003 | 0.487188 | 0.487196 |
| Stiff fluid and grains | 600 | 584.026 | 584.031 | 0.000006 | 0.464833 | 0.464843 |

At every common control, divide the absolute change by the maximum
absolute value on the finer path, separately for each history and quantity.
The largest changes across all paths are given as percentages below.

| Subdivisions | $q$ | Volume | $\Delta u$ | Axial strain | $\gamma$ | $p_c$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 to 8 | 0.0351 | 0.0517 | 0.0148 | 0.0510 | 0.1037 | 0.0220 |
| 8 to 16 | 0.0177 | 0.0258 | 0.0076 | 0.0189 | 0.1051 | 0.0111 |

At eight subdivisions the axisymmetric and 3D stress histories agree
within $10^{-8}$ kPa. At 16 subdivisions the sealed water balance error
is below $10^{-12}$ in strain and the maximum pressure split error is
below $10^{-8}$ kPa. The comparisons below use the 16-subdivision curves.

## Experimental and published numerical comparisons

Use a separate axial strain datum at 25 kPa for each Hostun oedometer
series and keep it through unloading. For each observation $y_i$ at a
control $x_i$, use the first crossing of $x_i$ by linear interpolation
within the same branch. Report $d_i=f(x_i)-y_i$ and
$\mathrm{RMSE}=\sqrt{\sum_i d_i^2/n}$ over the common range. The tables
record both matched and available sample counts. Peaks are the first
maxima of the individual sampled curves. Volumetric strain errors are
in percentage points (pp). A positive difference means greater compression
or less dilation.

### Loose Hostun sand

| Comparison | Quantity | Laboratory RMSE | Paper calculation RMSE |
| --- | --- | ---: | ---: |
| Oedometer, load | Axial strain (pp) | 0.0217 | 0.0114 |
| Oedometer, unload | Axial strain (pp) | 0.0121 | 0.0643 |
| Drained, 300 kPa | $q$ (kPa) | 37.88 | 18.77 |
| Drained, 300 kPa | Volume (pp) | 0.0758 | 0.0423 |
| Sealed, 300 kPa | $s_v/s_r$ | 0.145 | 0.135 |
| Sealed, 300 kPa | Excess pressure (kPa) | 95.60 | 24.45 |
| Sealed, 600 kPa | $s_v/s_r$ | 0.128 | 0.121 |
| Sealed, 600 kPa | Excess pressure (kPa) | 113.36 | 69.20 |

At 300 kPa drained unloading, six readings between 684 and 4 kPa give
0.131 pp axial RMSE. The apparent 0.82 pp recovery exceeds the 0.555 pp
elastic prediction. In sealed loading the measured pressure ratios at 2%
are about 0.45 and 0.36. The model cannot give the late pressure decline
at zero peak dilatancy. At 600 kPa, Figs. 7 and 8 also imply inconsistent
mean stresses. Compare Fig. 7 separately at common $q$. At 300 kPa, only
6 of 17 measured points are reached, with $p'$ RMSE 33.3 kPa. At 600 kPa,
the two measured tracks give 40.8 kPa (13/19) and 46.4 kPa (12/20).
The limited coverage reflects the model's lower terminal deviator stress.
The [flow comparison](../../../../custom_constitutive/hardening_soil/README.md#independent-triaxial-calculation)
discusses the signed Rowe alternative.

### Karlsruhe fine sand

TMD13 and OE9 were used to identify the published card. TMD12 and TMD14
test the same card at other pressures without refitting. The following
signed differences use the **recorded** radial stress and initial deviator.
The final columns give RMSE at the same five axial compression levels for
this replay and for a constant nominal cell pressure with isotropic start.

| Test | Quantity | 0.5% | 1% | 2% | 5% | 10% | Recorded RMSE | Nominal RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| TMD12 | $q$ (kPa) | −7.73 | −10.84 | −17.73 | −33.88 | −22.28 | 20.67 | 23.25 |
| TMD12 | Volume (pp) | −0.031 | 0.004 | 0.226 | 0.988 | 2.128 | 1.054 | 1.048 |
| TMD13 | $q$ (kPa) | −3.28 | 4.70 | 8.28 | −11.20 | −6.84 | 7.40 | 7.69 |
| TMD13 | Volume (pp) | −0.061 | −0.086 | −0.036 | 0.353 | 0.942 | 0.453 | 0.453 |
| TMD14 | $q$ (kPa) | −61.26 | −66.01 | −65.84 | −78.88 | −50.61 | 65.16 | 63.21 |
| TMD14 | Volume (pp) | −0.055 | −0.049 | 0.082 | 0.699 | 1.562 | 0.767 | 0.768 |

Over 0–20% the measured peaks are 331.33, 601.82 and 926.29 kPa.
Recorded-cell predictions peak at 321.21, 624.88 and 927.97 kPa, much
later in the tests. The nominal 200 kPa calculation reaches the analytical
strength 619.614 kPa. Relative to the published PLAXIS TMD13 calculation,
the nominal-cell five-level RMSEs are 16.83 kPa and 0.047 pp. This
agreement in volume coexists with underpredicted experimental dilation.
The small nominal-to-recorded pressure effect cannot account for the
discrepancy. The card has one peak friction and dilation pair and no
density-dependent strength loss.

For OE9, the measured 407.089–0–407.089 kPa cycle gives 1.839%, 1.232%
and 1.992% on first arrival. Kratos gives 2.209%, 0.417% and 1.714%.
RMSEs at 100, 200 and 300 kPa are 0.215, 0.359 and 0.346 pp on the three
branches. The computed reload ends below the original shortening because
the lateral and axial principal directions exchange on unloading, and
shear flow can continue during extension. Zero vertical stress is a
singular control point. Use first arrival without imposing a strain dwell.

For the last unloading step of OE9 the radial effective stress is
$K b$, where $K=(1+\sin\phi)/(1-\sin\phi)$ and $b$ is vertical
pressure. With $\eta=(1+\sin\psi)/(1-\sin\psi)$, the weighted sum
$d\varepsilon_v+2\eta\,d\varepsilon_r$ cancels the peak slip.
Here $\varepsilon_v$ denotes vertical strain. At zero radial strain
the rebound from pressure $b$ to zero is

```math
\Delta\varepsilon_\mathrm{rebound}
=\left[1-2\nu K+2\eta\{(1-\nu)K-\nu\}\right]
\int_0^b\frac{ds}{E_\mathrm{ur}(s)}.
```

The factor in brackets is 9.67152720636. Integrate through the
0.01 kPa stiffness floor. With five or eight subdivisions the
last positive load is 0.0222 or 0.013875 kPa and the rebound is
0.08788885 or 0.06192276 percentage points. At 20 subdivisions the
whole step from 0.00555 kPa uses the floor stiffness and the rebound
is 0.02554317 percentage points. The limiting vertical stiffness is
21.72793 kPa. At complete release the shear stiffness
vanishes. A rigid platen prevents differential motion of the top
nodes without prescribing the rebound.

The published PLAXIS history loads to 400.003520 kPa and ends at
50.000144 kPa. The predicted elastic rebound is 0.27011 pp.
The loading and unloading RMSEs at the three common levels are 0.347 and
0.350 pp. Preserve this strain offset. Initial stresses, stiffness
regularization near zero pressure and cap calibration can affect the
absolute strain. The data do not identify a unique cause.

## Grenoble pressuremeter

[Schanz et al. (1999), section 7.2 and Figs. 9–11](https://www.igs.uni-stuttgart.de/institut/publikationen/Publikationen/Veroeffentlichungen_vor_2010/40.pdf#page=13)
describe loose Hostun sand under 500 kPa surcharge in a chamber 1.50 m
high and 1.20 m in diameter. Hold the chamber wall fixed radially and
suppress cavity movement during initial loading. Then expand the probe
of radius 27.5 mm and active length 160 mm at constant surcharge.
[Biarez et al. (1998), ISC-1, pp. 747–752](https://usucger.org/wp-content/uploads/ISC-1-Vol.2.pdf#page=40)
describe the apparatus. Their test 16 has similar conditions.
[Foray and Flavigny (2004), slide 26](https://www.cfms-sols.org/sites/default/files/manifestations/040505/PForay.pdf#page=26)
show lower membrane pressures for test 16, about 0.58 and 0.75 MPa
at volume changes of 10% and 21%. The
[PLAXIS 2D 2026.1 manual, section 17.2.3](https://files.seequent.com/PLAXIS/Manuals/PLAXIS_2D/English/PLAXIS_2D_3_Material%20Models%20Manual.pdf#page=201)
describes dense sand and a 22 mm probe radius. Twelve experimental
markers in Fig. 17–16 agree with Fig. 11 to within the marker widths.
The specimen identity and pressure corrections remain uncertain.

At $\Delta V/V_0=0.10$ and $0.21$ the original figure gives about
1.35 and 1.86 MPa in the experiment and 1.11 and 1.80 MPa in the
published simulation (reading uncertainty about 0.04 MPa). At fixed
length, $\Delta r/r_0=\sqrt{1+\Delta V/V_0}-1$ gives radial strains
of 4.88% and 10%. Equation (40) converts reference-circumference load
intensity to current pressure. A quantitative replay requires updated
geometry, the end-interface laws and stiffnesses, membrane corrections
and the applied load definition. These two readings provide context
only. There is no Kratos prediction for this test.
