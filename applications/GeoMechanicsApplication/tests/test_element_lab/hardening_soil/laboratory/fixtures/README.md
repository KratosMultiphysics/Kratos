# Laboratory data for Hardening Soil

## Loose Hostun sand

[Schanz, Vermeer & Bonnier (1999), §§6–7.1, Table 1 and Figs. 5–8](https://doi.org/10.1201/9781315138206-27)
report loose Hostun sand with initial void ratio 0.89. The [Stuttgart copy](https://www.igs.uni-stuttgart.de/institut/publikationen/Publikationen/Veroeffentlichungen_vor_2010/40.pdf)
shows the two calibration plots on PDF page 12 and the undrained tests on page 13.
The latter are credited to A. Djedid (1986), *Étude du comportement non-drainé du sable*,
DEA, Institut de Mécanique de Grenoble. The original time records were unavailable.
The source PDF used for digitization has SHA-256
`ad74017b8083815670cd589c44dcb2a4cd7e85ab3f2783efb9331413a89e50c5`.
The proceedings are copyrighted by Balkema. No open license was identified for the
illustrations. The CSVs contain independent approximate numerical readings only.
No figures or PDFs are included.

### Reading the plots

All pressures are in kPa. Both axial and volumetric compression are positive and
expressed as percentages. In each CSV, `experiment` denotes measured data and
`paper` denotes the original numerical calculation. The comparison treats them separately. The following calibration points refer to the original
embedded rasters, with $x$ increasing rightwards and $y$ upwards. Small scan
rotations have been accounted for. Quoted uncertainties are estimates of
reading and trace ambiguity. They are independent of solver tolerances.

| Figure | Extraction procedure | Reading uncertainty |
| --- | --- | --- |
| 5, `hostun_oedometer.csv` | Origin (240, 143.9), end points (928.5, 151) for 2.5% axial strain and (237, 471.5) for 300 kPa. Read central virgin envelope and last unloading curve separately at 25 kPa intervals. Omit intermediate loops and final reload. Read calculated dots separately. | About 0.1 percentage points of axial strain and 5–10 kPa, larger for overlapping low-pressure loops. |
| 6, `hostun_drained.csv` | Use x = 153.5 and 690.5 for 0 and 20% axial strain. The datum at y = 147.5 on the left and 148.5 on the right corresponds to $R=1$ and zero volume strain. Each 119.1 pixels upwards adds 1 to $R=\sigma'_1/\sigma'_3$. Moving up 594.5 pixels subtracts 12 percentage points from volume strain. Pick the central experimental trace for each ordinate separately and the calculated dots on primary loading. | About 0.1 in stress ratio, 0.1–0.2 percentage points in volume and 0.15 percentage points in axial strain. |
| 6, `hostun_drained_unload.csv` | Sample a visible unloading trace at (591,420), (589,350), (585.5,270), (580.5,200), (575.5,170), (569,150). Compute $100\varepsilon_a=20(x-153.5)/537$ and $q=300[y-147.5-(x-153.5)/564]/119.1$. | About 0.15 percentage points axial strain and 30 kPa. The trace cannot be assigned to an individual specimen. |
| 7, `hostun_effective_path.csv` | Origin (277, 171.5), with 549 and 544.5 pixels for 1250 kPa horizontally and vertically. Use dot centres for experiments and continuous lines for calculations. Separate the two visible tracks starting near 600 kPa by proximity, using `experiment_b` for the track with the lower minimum mean stress. The legend does not identify individual specimens. | About 15 kPa. Track assignment near intersections is uncertain. |
| 8, `hostun_undrained.csv` | Lower left (181.3, 154), 20% tick (770.5, 160.2), upper left (175.8, 809.1). Affine coordinates $u,v$ in this basis give $\epsilon_1[\%]=20u$, $R=1+3.5v$, $\Delta u/\sigma_c=1.2v-0.2$. Use filled circles and spades for stress ratios at 300 and 600 kPa, open circles and diamonds for pressure, solid and dashed lines for calculations. Interpolate each ordinate independently in axial strain within its visible range. | About 0.08 in stress ratio, 0.03 in pressure ratio and 0.2 percentage points in axial strain. The first 1% has overlapping symbols and steeper gradients. |

Compare oedometer strains relative to the loading reading at 25 kPa and retain the
same offset on unloading. The two readings near 200 kPa are different points on
the last loop. The 25–200 kPa schedule is a controlled reconstruction.
The drained ratio gives $q=300(R-1)$ kPa. The three experimental traces are not
identified by specimen, so the central stress and volume readings need not
belong to the same specimen.

### Internal check on the undrained observations

For fixed total cell pressure and unit Biot coefficient,
$\sigma'_3=\sigma_c-\Delta u$, $q=(R-1)\sigma'_3$ and $p'=\sigma'_3+q/3$.
Figure 7 contains no axial strain coordinate. Compare its interpolated mean
stress at a common deviator stress, without pairing its dots to Fig. 8 by index.
At 2% axial compression the rounded Fig. 8 readings give the following check.

| Cell (kPa) | R | Pressure ratio | q (kPa) | Inferred p′ (kPa) | Fig. 7 p′ at that q (kPa) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 300 | 3.04 | 0.45 | 337 | 277 | 276 |
| 600 | 2.77 | 0.36 | 680 | 611 | 516 or 489 |

The 600 kPa discrepancy exceeds the estimated reading error. The two Fig. 7
tracks imply maximum pressure ratios near 0.54 and 0.58, while the Fig. 8
diamonds reach about 0.37. Keep the plots as separate observations. The
available data do not establish whether they refer to identical specimens,
pressure normalization and loading histories. Changing the scale to force
agreement would remove this check.

## Karlsruhe fine sand

Stresses are effective and in kPa. Strains are percentages, with positive compression.
[Felić et al. (2026), §§3.3 and 4.3](https://doi.org/10.1007/s11440-026-02951-5)
used TMD13 and OE9 from [Wichtmann & Triantafyllidis (2016), part I](https://doi.org/10.1007/s11440-015-0402-z)
to identify the material parameters. Use their
[ML parameter set](https://github.com/harifel/MLpFEM/blob/0d17edc9232322758a2a03ef5ceac736d876aa89/data/pred_analysis_realTest_01_analysis_RealTest_Karlsruhe_200kPa.txt)
unchanged at 100 kPa (TMD12) and 300 kPa (TMD14). These are holdouts for this parameter set.
The TMD13 and OE9 comparisons are calibration replays.

### Measurements

The TMD rows in `karlsruhe_triaxial.csv` are adapted from Huan Wang (2026),
[Sand Triaxial Test Database, version 3](https://doi.org/10.4121/086847a6-ba39-4d66-973b-6b93028c7ad8.v3),
4TU.ResearchData, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
From section 6 of `integrated_dataset/01_Karlsruhe_fine_sand.csv`, select TMD12, TMD13
and TMD14 in source order, retain the radial stress, compute $q=\sigma'_v-\sigma'_r$
and round to 0.01 kPa. Each test has 201 samples spaced by 0.1 percentage points of axial
strain. The volume column retains the source resolution of 0.0001 percentage points.
The TMD13 values agree with linear interpolation of the original MLpFEM raw file at
all 201 samples within rounding (maximum differences 0.00924 kPa for $q$, 0.00496 kPa
for $\sigma'_r=p'-q/3$ and 0.000050 percentage points for volume).

| Test | Initial relative density (%) | Initial radial stress (kPa) | Initial q (kPa) | Peak q (kPa) | Axial strain at peak (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| TMD12 | 62.9 | 100.56 | 1.43 | 331.33 | 8.3 |
| TMD13 | 62.7 | 199.82 | 1.75 | 601.82 | 10.6 |
| TMD14 | 63.8 | 298.44 | 1.60 | 926.29 | 10.0 |

Use the recorded initial stress and subsequent radial pressure when replaying each
measured history. For the nominal comparison, start from isotropic stress and hold
the nominal cell pressure. Compare the five common strain levels 0.5, 1, 2, 5 and 10%
separately from the peaks over 0–20%. The observed post-peak weakening is outside the
perfectly plastic strength limit of HS.

The OE9 rows of `karlsruhe_oedometer.csv` retain the measured stress and strain
columns of `01_rawdata_cropped/OE9.dat` from the
[pinned MLpFEM data](https://github.com/harifel/MLpFEM/tree/0d17edc9232322758a2a03ef5ceac736d876aa89/data/01_analysis_RealTest_Karlsruhe_200kPa).
Each branch has 28 records. At 407.089 kPa there are two readings (1.839 and 1.826%)
and at zero stress after unloading there are also two readings (1.232 and 1.228%).
Keep both readings at each reversal. Interpolate linearly within each branch in the
original order. The measured strains at 100, 200 and 300 kPa are 1.2991, 1.5408
and 1.7007% on loading, 1.6259, 1.7155 and 1.7807% on unloading and 1.6308, 1.7709
and 1.8829% on reloading.

### Published numerical results

The PLAXIS rows are sparse linear interpolations of the published `10_MachineLearning`
exports at the same commit. Negate the exported compressive strain fractions and multiply
by 100. Retain positive triaxial $q$ and negate the negative oedometer stresses.
The export contains a 400.003520 kPa peak followed by unloading to 50.000144 kPa.
It has no reload branch. At 1% axial compression and 200 kPa cell pressure, TMD13 gives
295.91 kPa against 321.77 kPa from the calculation. These numbers refer to the experiment
and published PLAXIS run respectively. The MLpFEM repository includes an
[MIT license](https://github.com/harifel/MLpFEM/blob/0d17edc9232322758a2a03ef5ceac736d876aa89/LICENSE),
reproduced in [MLpFEM-LICENSE.txt](MLpFEM-LICENSE.txt).

### Source checksums

The MLpFEM paths below are relative to `data/01_analysis_RealTest_Karlsruhe_200kPa`.
The parameter file is in the parent directory.

| Source | SHA-256 |
| --- | --- |
| Wang, `01_Karlsruhe_fine_sand.csv` | `f37920848e53c7baaa131912e691c42119906d586ba9ece6b5c8996078446c9f` |
| MLpFEM parameter file | `fb3a4ee233be6247dda85e0f6da57809da3e68396bf24586418e7ebd724a84ab` |
| `01_rawdata_cropped/TMD13.dat` | `a1ad34917ad2745f4c975067b185af0ee98f5087ae0b3dacdc32550fab527ab8` |
| `01_rawdata_cropped/OE9.dat` | `92ef2c63d8c0902a42e5e13504bef24bf5f7ad30cb452b60596aedbee42800a2` |
| `10_MachineLearning/Triaxial test_q_eps1.txt` | `eb2f2c1efd46a2e127babc9c5259a2e16d49f0155fb1cb5a3141d0770311b6db` |
| `10_MachineLearning/Triaxial test_epsvol.txt` | `a8ba9655a16a7b68f8d615d400304129d1b04a8020be3efe30a4c6708f031da8` |
| `10_MachineLearning/Oedometer.txt` | `d291a2426d993d93b99f0cb1b13e98dcb496048e742b346d93f261ed2f3400fe` |

## Texas A&M sand

`texas_triaxial.csv` contains sparse deviatoric stress observations for the
[North footing comparison](../../../../test_hardening_soil_footing/README.md#offline-observations).
That section gives the source, chart coordinates, digitization, licensing and limitations.
The experimental and PLAXIS columns are separate. No volumetric data are inferred.
