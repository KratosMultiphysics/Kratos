# Soft Soil and Soft Soil Creep

Use **SS** for rate-independent compression and **SSC** for isotropic and deviatoric creep. Both use a fixed Mohr–Coulomb strength surface and infinitesimal effective Cauchy stress. They share the pressure-dependent elastic response, geometry, local solve and stage transfer. SS enforces plastic consistency. SSC integrates a time-dependent rate law even at fixed total strain.

| Element stress state | SS | SSC | Strain order |
|---|---|---|---|
| Plane strain | `GeoSoftSoilLawPlaneStrain` | `GeoSoftSoilCreepLawPlaneStrain` | xx, yy, zz, xy |
| Axisymmetric | `GeoSoftSoilLawAxisymmetric` | `GeoSoftSoilCreepLawAxisymmetric` | rr, axial, hoop, radial–axial |
| 3D | `GeoSoftSoilLaw3D` | `GeoSoftSoilCreepLaw3D` | xx, yy, zz, xy, yz, xz |

## Running the examples

Build GeoMechanicsApplication with StructuralMechanicsApplication and LinearSolversApplication. From the application directory with Kratos on the Python path, run

```sh
python tests/soft_soil/run.py SS PlaneStrain
python tests/soft_soil/run.py SSC Axisymmetric
python tests/soft_soil/run.py SSC 3D --sealed
python tests/test_soft_soil.py
```

Every selector works with either drainage condition. [ProjectParameters.json](../../tests/soft_soil/ProjectParameters.json), [SS.json](../../tests/soft_soil/SS.json) and [SSC.json](../../tests/soft_soil/SSC.json) specify a one-metre oedometer, initially under 100 kPa isotropic compression. The normal load is 105 kPa for one day. Without `--sealed`, all water pressures are fixed to zero. With it, flow through the boundaries is zero. The examples use synthetic data, kPa, m and days, no body acceleration and an explicit Biot coefficient of one. The driver changes the mesh and law suffix together, and supplies the two additional shear entries and permeability components in 3D.

## Material contract

For direct Python use, [test_named_material_inputs_and_trial_clock](../../tests/test_soft_soil.py) builds the SSC properties by name and checks a one-day relaxation with time in hours.

All pressures, cohesion and moduli use the same stress unit. All strain indices are dimensionless. Angles are degrees.

| Property | Definition |
|---|---|
| `GEO_MODIFIED_COMPRESSION_INDEX` | λ*, virgin isotropic logarithmic slope |
| `GEO_MODIFIED_SWELLING_INDEX` | κ*, elastic logarithmic slope, 0 < κ* < λ* |
| `POISSON_RATIO` | Unloading/reloading ν in (−1, 0.5) |
| `GEO_COHESION`, `GEO_FRICTION_ANGLE`, `GEO_DILATANCY_ANGLE` | c ≥ 0, 0 < φ < 90, 0 ≤ ψ ≤ φ |
| `GEO_COMPRESSION_CAP_SIZE` **or** `K0_NC` | Cap slope M or the normally consolidated lateral/vertical ratio K in (0, 1). Supply exactly one. |
| `INITIAL_STRESS_VECTOR` | Optional fallback effective stress, tension positive, used only on first activation with zero supplied stress |
| `GEO_PRECONSOLIDATION_STRESS` **or** `OCR` **or** `POP` | Initial generalized cap pressure, vertical overconsolidation ratio ≥ 1 or nonnegative vertical pre-overburden pressure. Omit all three for pc = E at the initial stress. |
| `K0_MAIN_DIRECTION` | Required for OCR or POP with `K0_NC`. Zero-based normal slot of the vertical stress. |
| `GEO_MODIFIED_CREEP_INDEX`, `GEO_CREEP_REFERENCE_TIME` | Required only for SSC. Use μ* > 0 and τ > 0, typically one day in project time units. SS rejects both. |
| `GEO_MAX_NUMBER_OF_SUB_STEPS` | Optional positive bound on completed local intervals per global increment, default 256 |

Use natural logarithms. Convert void ratio e measured at the reference state from natural-log compression/swelling slopes by dividing by 1+e. For decimal indices use λ* ≈ Cc/[(1+e) ln 10], μ* ≈ Cα/[(1+e) ln 10]. For one-dimensional swelling, κ* ≈ 3(1−ν)Cr/[(1+ν)(1+e) ln 10] assumes K ≈ 1 during unloading. This factor is 2 for ν = 0.2. This is the conversion of Vermeer & Neher (1999), Eq. 32. Prefer measured isotropic slopes. For incompressible grains the logarithmic compression is ln[(1+e₀)/(1+e)]. Its small-strain approximation is (e₀−e)/(1+e₀). The implementation accumulates infinitesimal strains. Large settlement, strong rotation and large changes of void ratio require separate assessment.

## Stress, strength and initial history

Kratos uses tension-positive effective stress and engineering shear. Internally, σ and ε are compression positive and shear strains are tensor components (minus half the engineering values). Water pressure and the Biot term belong to the element. Define p = tr σ/3, s = σ − pI, q² = 3 s:s/2, P = p + c cot φ, E = P + q²/(M²P). E is the **equivalent pressure**. The hydrostatic intercept expressed as unshifted p equals pc − c cot φ. Elastic bulk modulus is p/κ*, and G = 3(1−2ν)p/[2(1+ν)κ*]. The cohesion shift is used for strength and cap geometry only.

For each ordered principal pair the strength inequality is
`(1−sin φ)σi − (1+sin φ)σj ≤ 2 c cos φ`.
The most compressed and least compressed principals govern. Replacing φ by ψ in the stress-dependent part gives the nonassociated shear potential. The cap potential is E, symmetric under principal permutations. Its gradient is α I/3 + 3s/(M²P) where α = 1 − q²/(M²P²). On any fixed Lode ray with failure ratio η = q/P, simultaneous SS activation gives P = pc/[1+(η/M)²]. Compression and extension corners have η = 6 sin φ/(3 ∓ sin φ), respectively. All ordered planes and the ellipsoid are enforced together.

Supply M greater than the compression failure ratio so α stays positive throughout the strength domain. Vermeer & Neher (1999), Eq. 19, instead set M = 6 sin φcv/(3 − sin φcv) from the critical-state friction angle. That choice is rejected here when φcv ≤ φ, because α reaches zero at or before failure and the creep rate, which divides by α, is then undefined. Supply `K0_NC` to derive M from the normally consolidated stress ratio. It must be low enough to give M above the failure ratio. In SS, M controls K. For c = 0, zero lateral strain on proportional NC loading gives η₀ = 3(1−K)/(1+2K). Per unit change in ln p, cap volume is B = λ* − κ* and plastic shear is 2λ*/3 − 2η₀κ*(1+ν)/[9(1−2ν)]. Equating their shear-to-volume ratio to 2η₀/(M² − η₀²) gives Brinkgreve (1994), Eq. 4.26. For nonzero cohesion this is a shape estimate rather than an exact K path.

Start at p > 0 inside or on the strength surface. With OCR or POP, reconstruct the previous vertical maximum v from current compressive vertical stress times OCR or plus POP. Assuming the historical principal stresses (v, Kv, Kv), set Pₘ = v(1+2K)/3 + c cot φ and pc = Pₘ + [v(1−K)]²/(M² Pₘ). For isotropic preloading use the generalized pressure of that isotropic state directly. SS requires E ≤ pc at initialization. SSC permits overstress. The model has no independent tensile cutoff. Cohesion may allow a tensile principal stress while p stays positive. Zero confinement, the apex at zero shifted pressure, and the dry side α ≤ 0 are outside the contract. Initialize an equilibrated effective stress field before physical time stepping.

## Integration and tangent

Let x be the cap or creep volume increment. Only this volume updates pc by pc_new = pc_old exp(x/B). Shear dilation contributes to strain independently. SS uses x = max(0, B ln(E_new/pc_old)). For SSC let n = B/μ*. The volume rate is μ*/τ times (E/pc)^n. The tensor rate is this rate times the gradient of E divided by α. Equivalent age is τ(pc/E)^n. It grows by the elapsed time at constant effective stress and changes with stress on other paths. It is derived from stress and pc, with no independent input clock.

At constant E, integration gives x = μ* ln[1 + (Δt/τ)(E/pc_old)^n]. For fixed total strain in an unshifted hydrostat, p = p_old exp(−x/κ*) and x = (μ*κ*/λ*) ln[1 + (λ*/κ*)(Δt/τ)(p_old/pc_old)^n]. To recover both limits implicitly, interpolate ln E linearly in x within a substep. Integrating dt/dx yields

```text
y = x/μ*                  d = n ln(E_new/E_old)
R(u) = expm1(u)/u         R(0) = 1
y R(y−d) = (Δt/τ) (E_old/pc_old)^n
```

Multiplying by R(y)/R(y−d) gives an equation for expm1(y). Evaluate it using logarithms, including the limit at zero. This interpolation is approximate on general stress paths. Each accepted local interval limits the tensor strain increment norm to κ*/2. For SSC with positive duration, it also limits x to 0.05κ* and |d| to at most 1, except when even the rate estimated at the larger equivalent pressure and old cap underflows over the interval. Rapid unloading can concentrate creep near the start of the interval. These checks do not bound the error on every stress path. Check time and strain refinement for the problem of interest.

The local solve allows 35 Newton iterations and requires the Euclidean norm of the two strain residuals below 10⁻¹²κ*. Each bisection consumes one additional interval from the budget. A very large initial overstress, long hold or pressure close to zero may exhaust it. Reduce the global increment or increase `GEO_MAX_NUMBER_OF_SUB_STEPS` after checking the units, initial state and stress path. A local exception terminates a standard analysis unless its driver implements a retry. Treat the last committed point as the accepted state.

Two coupled unknowns suffice. Use z = ln(p/p_old) and t = 3Hγ/(M²P), where H is twice the shear modulus at the logarithmic mean pressure and γ is the cap or creep multiplier. Project the deviatoric predictor (s_old + H dev Δε)/(1+t) onto the Mohr–Coulomb planes at P. When principal order would reverse, average the crossing pair and solve for the common edge value. With l the resulting deviatoric stress correction multiplier and x the value supplied by the SS or SSC equation, solve

```text
κ* z + x − 2 sin ψ (1+t) l/H − tr Δε = 0
t α M²P/(3H) − x = 0
```

This form avoids dividing a small volume increment by α. A damped Newton solve uses the derivatives of both residuals. For each strain column at fixed Δt, differentiate the residuals including incoming stress and hardening sensitivities, solve the same 2×2 Jacobian for dz and dt, and substitute back into the stress and compaction differentials. Off-diagonal principal components use the ratio of returned to trial eigenvalue differences, with the identity on the elastic pair and zero on a merged pair. The derivatives propagate through each accepted half step. At an activation, edge or subdivision switch the tangent is branch dependent. Use one-sided checks there. Nonassociated flow can give an unsymmetric matrix.

## Clock and restart

SSC reads `ProcessInfo[DELTA_TIME]` on each call. Missing, negative or nonfinite time is an error. Zero time freezes creep but still permits elasticity and shear failure. Positive time includes fixed-strain relaxation. Use a zero-duration constitutive step for instantaneous initialization or a separate geostatic stage. Numerical load factors are not elapsed time. SS ignores duration. Changing `TIME` origins has no direct effect. Keep physical units fixed across stages. For example, converting a day to 86,400 seconds multiplies time, τ and dynamic viscosity expressed in stress × time by 86,400. Keep intrinsic permeability fixed, or divide hydraulic conductivity by 86,400 when supplied as length per day.

Each trial starts at the same committed state. Binary cutbacks split time and strain in equal fractions. Failed local integration throws and leaves history untouched. After global convergence call `FinalizeMaterialResponseCauchy` once. It integrates the accepted strain from the committed state. No trial advances the clock. In GeoMechanics the stage displacement starts from zero. The recreated law uses saved stress and `STATE_VARIABLES`, which take precedence over initial inputs. Displacement and total-displacement resets preserve the material history. Calling `ResetMaterial` on the constitutive law clears its committed stress, strain, cap history and elapsed time. Apply a new initial stress before initialization. A stress change on a running element requires consistent reinitialization of stress and history. Do not switch between SS and SSC histories.

The committed outputs are `GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE` and either `GEO_VOLUMETRIC_CAP_STRAIN` for SS or `GEO_VOLUMETRIC_CREEP_STRAIN` and `GEO_CREEP_TIME` for SSC. The last is elapsed physical time since activation. `STATE_VARIABLES` stores those quantities in that order, with two entries for SS and three for SSC. Cap and creep strain outputs are positive in compression.

## Sources

- [Neher (2008), §5.1](https://www.igs.uni-stuttgart.de/dokumente/Mitteilungen/60_Neher.pdf#page=88), Eqs. 5.15, 5.29 and 5.34–40, Figs. 5.5–6. The invariant cap is shared by all principal permutations. The three unordered MC pairs generate six ordered planes.
- [Neher, Wehnert & Bonnier (2001)](https://www.igs.uni-stuttgart.de/institut/publikationen/Publikationen/Veroeffentlichungen_vor_2010/60.pdf), Eqs. 2–7 and 18–19 for the shifted cap and creep extension.
- [Brinkgreve (1994)](https://repository.tudelft.nl/record/uuid:6738de62-4dde-45b0-b3bd-3635504767c2), §§4.1–4.3 and 5.4.2–5.4.3 for NC lateral stress and combined yield. The predecessor uses a circular shear cone.
- [Vermeer & Neher (1999)](https://doi.org/10.1201/9781315138206-24), Eqs. 1–17, 18–30 and 31–34. The original equivalent pressure in Eq. 18 is unshifted. The regression examples check the implementation. Site-specific validation requires measured data and appropriate boundary conditions.
