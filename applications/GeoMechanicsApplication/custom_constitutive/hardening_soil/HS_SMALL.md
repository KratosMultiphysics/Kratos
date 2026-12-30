# Hardening Soil with small-strain stiffness, HS-Small(MC)

These laws implement an incremental, infinitesimal-strain interpretation of
[Benz (2007)](https://bentleysystems.service-now.com/sys_attachment.do?sys_id=a29cb282877fced4abaf2fc6cebb3556).
Equation numbers refer to the dissertation. The Mohr–Coulomb (MC) variant
uses fixed peak friction and cohesion. It shares the [Hardening Soil
stress return](README.md) and changes the strain history, elastic stiffness,
calibration, plastic hardening and mobilized dilation. The Matsuoka–Nakai
surfaces of §7.3.3 and the corresponding field curves are outside this model.
Results will not exactly match the PLAXIS HSsmall model, whose contractive flow
rule differs from the one in the dissertation.

## Using the laws

| Registered name | Effective stress and engineering strain order | Example |
|---|---|---|
| `GeoHardeningSoilSmallStrainLawPlaneStrain` | xx, yy, zz, xy (rr, axial, hoop, rz for axisymmetry) | [Drained](../../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoilSmallStrain_2d.json) |
| `GeoHardeningSoilSmallStrainLaw3D` | xx, yy, zz, xy, yz, xz | [Drained](../../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoilSmallStrain_3d.json) |

Use equal-order or mixed-order small-strain UPw elements and a nonsymmetric
solver. The [coupled Hostun example](../../tests/test_element_lab/hardening_soil/laboratory/MaterialParametersHostunSmallStrain.json)
supplies water and grain properties. Specify a constant pore-pressure field
for drainage or solve the water equation with impermeable boundaries for a
sealed specimen. See [§4 of the constitutive guide](../README.md#4-hardening-soil)
for the shared inputs, boundary conditions and limitations of FIC stabilization.

In addition to the HS inputs, supply both of the following properties.

| Property | Units and checks | Loose Hostun sand |
|---|---|---|
| `GEO_HS_G0_REF` | Initial shear modulus at reference pressure, at least $G_{ur}^{ref}$ | 67,200 kPa |
| `GEO_HS_GAMMA_0_7` | Positive strain fraction $g_0$, independent of pressure | 0.0001 |

Use one system of stress units for all moduli, pressure, cohesion and stress.
For Table D.1, $E_0^{ref}=168000$ kPa and $\nu_{ur}=0.25$ give
$G_0^{ref}=E_0^{ref}/[2(1+\nu_{ur})]=67200$ kPa. The corresponding
$G_{ur}^{ref}=24000$ kPa, so $R=G_0^{ref}/G_{ur}^{ref}=2.8$.
The peak dilation angle must be between zero and the friction angle in degrees.
Negative mobilized dilation is determined by the flow rule below.
A material with an infeasible simultaneous cap and shear calibration is rejected.

## Conventions and history

Kratos stress and strain are positive in tension. In the equations below
$s=-\sigma'$ and $\Delta e=-\Delta\varepsilon$ are positive in compression.
Order principal effective stresses as $s_1\ge s_2\ge s_3=b$.
Halve the engineering strain shears to form a tensor. Stress shears stay
unchanged, so the Voigt scalar product gives the physical stress work.
Write $v=\mathrm{dev}(\Delta e)$ and $D=v/\|v\|_F$.

Use the total deviatoric strain increment, including plastic deformation,
to drive the history. This lets a prescribed strain path determine its
history before the local stress solve. In the principal basis of $D$,
let $H$ be the previous signed strain history and $d_i$ the principal
increments of the unit direction. With $r_i=1$ unless $d_i H_{ii}<0$,
set $r_i=1/\sqrt{1+H_{ii}}$ in a reversing direction. Form

```math
H_a=\operatorname{diag}(r)(I+H)\operatorname{diag}(r)-I,\qquad
H_b=H_a+v,\qquad
g_a=\sqrt{3}\|D H_a\|_F,\quad g_b=\sqrt{3}\|D H_b\|_F .
```

Return $H_b$ to the material basis. Resetting only some axes can leave a
nonzero trace. The unit shift in Eqs. 6.1–6.6 acts on fractions throughout.
A shift of 100 would require percent strains throughout that operation.
The full product in Eq. 6.7 retains off-diagonal memory. For
$D=\operatorname{diag}(1,-1,0)/\sqrt{2}$ and an in-plane history with
diagonals $3,-3$ and shear $4$ in units of $10^{-5}$, the projection is
$5\sqrt{3}\,10^{-5}$. Retaining only the diagonals gives $3\sqrt{3}\,10^{-5}$.

In a repeated principal subspace diagonalize the restricted history.
This removes the arbitrary rotation of the eigenvectors inside a tie.
An infinitesimal splitting of a tied direction can select another branch.
A gap of at most $128u$ in the unit deviator is treated as a tie, where
$u$ is double-precision machine epsilon. For close, distinct pairs up to
$64\sqrt{u}$, project the original increment onto the pair in extended
precision. Use the resolved gap in the frame derivative as well.
Along proportional triaxial loading $g=|e_1-e_3|$. Simple shear with
engineering strain $\gamma$ gives $g=\sqrt{3}|\gamma|/2$ since
$H_{xy}=\gamma/2$ on the virgin branch. A symmetric cyclic excursion
from $-A$ to $+A$ spans $2A$.

A hydrostatic increment cannot select a loading plane. Keep the history
unchanged and evaluate the instantaneous reloading tangent at
$g=\sqrt{3/2}\|H\|_F$, its proportional-path invariant. This choice also
defines the elastic predictor at a zero step. To avoid a spurious reversal
from a displacement reset, use this branch when the deviator norm is at most
$\max(\min(32u,\sqrt{u} g_0),128u\|H_{Voigt}\|_\infty)$, with double-precision
machine epsilon $u$. The absolute bound allows for accumulated gradient
roundoff across a displacement reset and its equilibrium correction.
A prescribed reversal below this resolution will also retain the old
history. This convention applies to the history alone. A
small resolvable stress difference can still select a principal direction
in the pressure derivative. The strain trace and its derivative are formed
before scaling by the hardening factor to retain small volume changes as
the Poisson ratio approaches one half.

## Stiffness and return

With $a=c\cot\phi$, use $L(b)=[(\max(b,b_{min})+a)/(p_{ref}+a)]^m$
where $b_{min}$ is the negative of `GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS`.
Both $G_0$ and
$G_{ur}$ scale by $L$. Constant $\nu_{ur}$ makes the bulk modulus change
by the same factor as shear stiffness. The floor affects stiffness alone.
The failure deviator is $q_f=2(b+a)\sin\phi/(1-\sin\phi)$.

For the unclipped scalar curve at normalized strain $x$, the secant
reduction is $1/(1+0.385x)$ and the tangent reduction is its square.
At $x=1$ these are 0.72202 and 0.52132. Using $3/7$ would give 0.70
and 0.49. Here $g_0$ retains the published parameter convention.
In the coupled model use the doubled reloading threshold for the elastic
part even on first loading (§7.3.1). With $k=0.385/(2g_0)$,

```math
\mu(g)=\max\left(1,\frac{R}{(1+kg)^2}\right),\quad
g_c=\frac{\sqrt{R}-1}{k},\quad
P(g)=\frac{R z}{1+k z}+g-z,\quad z=\min(g,g_c).
```

The step factor $\bar\mu=[P(g_b)-P(g_a)]/(g_b-g_a)$ includes the part
before the tangent reaches $G_{ur}$, even if the step ends beyond the
cutoff. Below the cutoff this is $R/[(1+kg_a)(1+kg_b)]$, including the
equal-endpoint limit. For a crossing use
$1+[(g_c-g_a)/(g_b-g_a)]k(g_c-g_a)/(1+kg_a)$.
Continue updating history past the cutoff. The effective elastic modulus
is $\bar\mu\bar E_{ur}$, where $\bar E_{ur}$ is the reciprocal of the
mean compliance over the confinement interval, including floor crossings.

The primary tangent uses the undoubled threshold. Its running minimum,
normalized by $G_{ur}$, is stored as $M$. Apply Eqs. 7.33–7.34 to **both**
plastic mechanisms. Use the following discrete approximation.

```math
F(g)=\max(1,R/(1+2kg)^2),\quad
M_a=\min(M_n,F(g_a)),\quad M_b=\min(M_a,F(g_b)),\quad
h=(\sqrt{M_a M_b})^{1+E_{ur}^{ref}/E_i^{ref}} .
```

Changing direction may lower the minimum at the start. On a plastic
step bisect if $M_a>1.1M_b$ while subdivision is available. A reversal
can restore stiffness while leaving the minimum unchanged. The optional
work correction in Appendix A and a separate plateau at a fixed stiffness
ratio are omitted. The model has no dependence on an arbitrary total
strain origin.

Let $q=s_1-b$ and use $[x]_+=\max(0,x)$. Use the shear history
$\kappa$ and the enclosing cap intercept $p_c$ as hardening coordinates.
For the corrected stress, write

```math
B=\left[\frac{2q}{L(b)}
\left(\frac{1}{E_i^{ref}(1-R_f q/q_f)}-\frac{1}{E_{ur}^{ref}}\right)\right]_+,
\quad
C=\sqrt{(p+a)^2+(Q/\alpha)^2}-a,
```

where $p=(s_1+s_2+s_3)/3$,
$Q=s_1-s_2+\frac{3+\sin\phi}{3-\sin\phi}(s_2-b)$ and
$\alpha$ is the calibrated cap aspect ratio. Evaluate $B$ only to peak,
with $B=0$ at the cohesionless apex. When $E_i^{ref}>E_{ur}^{ref}$
the shear surface can stay inactive until the second root of $B=0$.

On hardening branches the physical shear slip is
$[B-\kappa_n]_+/h$ and the cap plastic volume is
$[C-p_{c,n}]_+ E_{ur}^{ref}/(h H_{ref}\bar E_{ur})$.
The latter uses **minor confinement** in Eq. 7.23. Update
$\kappa=\max(\kappa_n,B)$ and $p_c=\max(p_{c,n},C)$.
Additional slip on the fixed peak surface leaves the shear hardening
coordinate at its previous maximum or the peak value, whichever is larger.
Multiplying the strain balance by $h$ lets the principal solver use
$h\Delta e$ and modulus $\bar\mu\bar E_{ur}/h$ with the same admissibility
conditions. The elastic factor cancels out of the cap compliance.
The optional void ratio obeys $1+e_v=(1+e_{v,n})\exp(-\mathrm{tr}\Delta e)$
using physical **total** strain. The existing void limit suppresses positive
dilation while allowing contraction.

### Tensile cutoff

Use `GEO_TENSILE_STRENGTH` for a nonnegative maximum tensile stress $T$,
in the same units as cohesion (Eq. 7.87). It defaults to zero and cannot
exceed $c\cot\phi$, the tensile stress at the MC apex. In compression-positive
coordinates the admissible principal stresses satisfy $s_i\ge -T$.
The HS-Small solver first seeks an interior or boundary solution of the
shear and cap equations. For a tensile return it fixes one, two or all
three principal stresses at $-T$, solves the free principal strain equations
with the same shear and cap evolution, and checks the nonnegative normal
extensions on the active planes. The corner check allows the cap and shear
flows to partition between tied faces. With zero cohesion and dilation the
tensile normals allow expansion at the apex, where shear by itself has
zero plastic volume.

Internally the return translates pressures by $T$ and reduces the cohesion
shift by $T$. This keeps $b+a$, $p+a$, the pressure factor, strength and
cap growth unchanged. The calibration takes place before translation.
Stress and cap pressure in output and restart files use the physical datum.
With the tensile planes active, the tangent projects perturbations onto
the free equations and includes rotation of the principal frame.
A fully released point has zero stiffness for further opening. Check
boundary conditions for unconstrained modes if several points release.

### Mobilized flow

For each active pair take $u=q/[q+2(b+a)]$ and
$w=(\sin\phi-\sin\psi)/(1-\sin\phi\sin\psi)$. Use the associated cap
normal and shear direction $((1-d)/2,0,-(1+d)/2)$ on the extreme pair.
Its trace is $-d$. Above $u=w$ use Rowe's $d=(u-w)/(1-uw)$. Below it
use Eqs. 7.39–7.40 in the triaxial coordinates of that pair.

```math
\eta=\frac{6u}{3-u},\quad M_{cs}=\frac{6w}{3-w},\quad
\frac{p_{cs}}{p}=\frac{(3-w)(1-u)}{(3-u)(1-w)},\quad
t=\frac{\eta-M_{cs}(p_{cs}/p)^{1/15}}{10},\quad d=\frac{t}{\sqrt{1+t^2}}.
```

This uses the positive exponent printed in Eq. 7.39, cancels $u$ in
Eq. 7.40 before taking the isotropic limit and takes contraction as a
negative dilation angle (Fig. 7.7). It converts a tangent to a sine.
The alternative empirical cutoffs of Eqs. 7.36–7.37 are excluded.

### Underlying HS calibration

Match the half-strength secant, the constrained reference tangent and the
normally consolidated stress ratio together. Use the mobilized flow above,
including contraction, in this identification step. Benz uses the nonnegative
Rowe rule of Box 7.1 here. With contractive flow during loading that choice
misses the input $E_{oed}^{ref}$ and $K$ when $m<1$. The internal constants
therefore differ from the printed ones, while the three inputs are recovered.

For HS-Small interpret `K0_NC` as the slope $K$ of the virgin line
$s_h+a=K(s_v+a)$ in shifted pressures. This is also the limiting ratio of
physical stresses at high pressure. For $c>0$, the ratio $s_h/s_v$ varies
along the line. Conventional HS specifies the physical ratio at $p_{ref}$.
The two conventions coincide for $c=0$.

This is a modeling choice for extending the reference tests of §7.2 to
cohesive materials. The shift makes all mobilizations constant on the line.
The reference tangent is the coefficient of
$[(s_v+a)/(p_{ref}+a)]^m$, obtained by continuation of the virgin line
from high pressure. If $K(p_{ref}+a)-a$ lies below the floor or in tension,
the reference state itself is virtual. Do not initialize a test in tension
to measure that tangent. The card must still satisfy
$K p_{ref}>b_{min}$ and $1-K<2K\sin\phi/(1-\sin\phi)$.
Cohesion enters the actual stiffness and strength at every update.

For example, imposing the physical ratio at reference confinement made
the D.2 limestone card infeasible. Using the slope above permits all four
D.2 materials with their printed inputs. The three D.7 cards with $K=0.80$
remain infeasible. A different $K$ requires an independent justification.

For each trial $E_i^{ref}$ remove the elastic and shear rates from
the constrained axial and volume rates.
With remaining compliances $A,V$, $p_*=(1+2K)/3$ and $q_*=1-K$,

```math
\alpha^2=\frac{q_* V}{p_*(A-V/3)},\qquad
H_{ref}=\frac{\sqrt{p_*^2+(q_*/\alpha)^2}}{V K^m}.
```

Require $V>0$ and $A>V/3$. Integrate the axial rate to $q_f/2$ at
reference confinement by ten-point Gauss quadrature, splitting at shear
onset and the change to dilation. Bisect on $E_{ur}^{ref}/E_i^{ref}$ to
match $q_f/(2E_{50}^{ref})$. The [independent calculation](small_strain_reference.py)
uses Simpson quadrature and a stress-controlled Runge–Kutta path in
shifted pressures. The resulting constants differ from the printed
internal values, particularly for clay. They are calculated from the inputs.

| Benz card | $E_i^{ref}$ here / printed (kPa) | $\alpha$ here / printed | $H_{ref}$ here (kPa) |
|---|---:|---:|---:|
| D.1 loose Hostun | 25,279 / 23,800 | 1.504 / 1.56 | 42,096 |
| D.1 dense Hostun | 66,464 / 65,488 | 1.453 / 1.47 | 72,537 |
| D.1 kaolin | 15,382 / 14,050 | 0.758 / 0.78 | 1,591 |
| D.2 limestone | 441,507 / 415,649 | 1.383 / 1.52 | 363,642 |
| D.6 Texas sand | 32,906 / 30,785 | 3.148 / 5.08 | 40,403 |

Setting $R=1$ gives $\bar\mu=M=h=1$. The elastic response then agrees
with conventional HS. The calibration, cap law and mobilized flow described
here still apply. Use the original HS laws to reproduce conventional HS
plastic paths.

## State, stages and restart

The vector returned by `STATE_VARIABLES` holds committed state. Its layout
uses zero-based indices.

| Entry | Plane strain and axisymmetry | 3D | Units |
|---|---|---|---|
| 0 | $\kappa$ | $\kappa$ | strain |
| 1 | $p_c$ | $p_c$ | compression-positive stress |
| 2 | void ratio, zero if disabled | same | dimensionless |
| 3 onward | $H_{xx},H_{yy},H_{zz},H_{xy}$ | $H_{xx},H_{yy},H_{zz},H_{xy},H_{yz},H_{xz}$ | signed tensor strain |
| last (7 or 9) | $M$ | $M$ | dimensionless, $1\le M\le R$ |

The four-component form includes hoop history in axisymmetry. Store
**physical** tensor shears. Require $I+H$ positive definite both when
importing a state and after each accepted subincrement. An increment that
would prevent a future directional reset is rejected. Reduce the increment
and check whether the imposed strain still permits small-strain kinematics.
Initial effective stress must respect the tensile cutoff and lie inside
or on the failure surface. Without supplied history, use $H=0$, $M=R$, $\kappa=B$ and the
smallest enclosing cap, or the specified larger
`GEO_PRECONSOLIDATION_STRESS`. This defines a fresh history at the
initial stress. A geological loading path must be applied or transferred
explicitly. An elastic $K_0$ stage can supply the initial stress.

A UPw element can pass history before initial stress. The law checks the
joint state once both are available. Supply all 8 or 10 entries when
transferring history. The three-entry HS vector is incompatible. Empty
history clears the datum and requests fresh initialization. To reset only
directional memory keep the other entries and zero the tensor. Finalize
the step after editing integration-point values so subsequent stages see
the new state. A change in the displacement origin alone preserves memory.
Reinitialize after a property change and check admissibility with the new
card. Numerical checks cannot establish physical compatibility of two cards.

The law archives the strain datum and effective stress separately. Restore
with the same material properties. Each trial starts at the committed
state and computes only the outputs requested by the flags. Finalization
integrates the accepted total strain again. A failed trial leaves the
committed state intact.

## Tangent, verification and limits

The algorithmic tangent differentiates the strain direction, rotation and
reset of history, integrated stiffness, running minimum, scaled strain,
pressure-dependent return and flow. Each accepted substep propagates the
sensitivities of stress, both hardening coordinates, $H$ and $M$ with
respect to the original engineering strain increment. Use the tangent
of the selected branch at a switch. Centered differences at a switch or
a change of partition may compare distinct branches.

With the GeoMechanics application built for testing, run

```sh
KratosGeoMechanicsCoreTest --gtest_filter='*HardeningSoil*'
cd applications/GeoMechanicsApplication
python3 custom_constitutive/hardening_soil/small_strain_reference.py
cd tests
python3 -m unittest -v test_hardening_soil_small_strain
```

### Berlin sand I

The [drained Berlin sand example](../../tests/test_element_lab/hardening_soil/laboratory/MaterialParametersBerlinSandSmallStrain.json)
uses the mechanical properties from [Rocscience, Table 16.1](https://static.rocscience.cloud/assets/verification-and-theory/RS3/16-Hardening-Soil-Model-with-Small-Strain-Stiffness-PLAXIS.pdf#page=5).
The additional hydraulic properties come from the laboratory fixture.
The test holds effective confinement at 100 kPa. Use $100+1/\tan(35^\circ)$ kPa
in the shifted stress calculation. The independent triaxial strain integrals
give the following targets, positive in compression.

| Axial strain | Deviator (kPa) | Volume strain (%) |
|---:|---:|---:|
| 0.00153296 | 100.00 | 0.07988 |
| 0.00652697 | 200.00 | 0.19851 |
| 0.02702354 | 272.86 | 0.04257 |
| 0.05000000 | 272.86 | −0.39618 |

After peak, $d\varepsilon_v/d\varepsilon_a=-2\sin\psi/(1-\sin\psi)$ at
constant stress. The validation test checks the first two stations and
the end of this dilating branch. This provides a control on volume change
as well as on peak stress. The published curves in Figs. 16.4–16.5 are
software comparisons. They are separate from these integration targets.

### Undrained silt

The [silt card](../../tests/test_element_lab/hardening_soil/laboratory/MaterialParametersSiltSmallStrain.json)
uses the mechanical parameters from [Muñoz-Gaete et al. (2025), Table 4](https://doi.org/10.3390/app15158726).
Table 2 gives an effective cell pressure of 400 kPa for the third test.
Use unit Biot coefficient and multiply both bulk moduli in the laboratory
fixture by 1000 to approach constant volume.

For $m=1$, write $r=q/(b+c\cot\phi)$ and $z=\ln[(b+c\cot\phi)/(b_0+c\cot\phi)]$,
where $b$ is the effective minor stress. Zero total volume strain determines
$dz/dr$. Integrate the axial strain and $z$ in $r$, switching shear
hardening on at its first positive root. At failure $r$ stays constant,
both stiffness factors have reached one, and axial strain is linear in $z$.
The independent solution reaches failure at 8.27% axial strain. At 18% it
gives $q=328.93$ kPa and excess pressure 271.83 kPa. The test checks this
limiting solution through contraction and dilation. The observations in
Fig. 3 were used to calibrate the published material. Those data have
finite storage and are a separate comparison. Large strains here exercise
the constitutive response within an infinitesimal-strain formulation.

### Cyclic work

The signed tensor memory does not guarantee positive work on every
closed strain path (§6.3). For example, start loose D.1 sand at 100 kPa
isotropic effective pressure with $\kappa=0.3$, $p_c=500$ kPa, zero
directional history and $M=R$. Keep all normal strains fixed. Prescribe
engineering shear in units of $10^{-4}$ through
$0,2,1.5,4,3.5,6,5.5,8,0$. With 512 equal increments per leg, the
stress work is about −0.001584 kJ/m³ and the residual shear stress
magnitude is 10.21 kPa. Both plastic coordinates stay fixed. The stress
and directional history are still different from their initial values.
Interpreting this work as a damping ratio would be incorrect. The optional
Appendix A correction depends on the choice of strain and stress origins.
Use measured closed cycles to assess the applicability of the model.

### Field applications

A local step without an admissible return is rejected after bounded subdivision.
Local steps are also subdivided to control their error, as described in the
[Hardening Soil notes](README.md).
Check the loading path, confinement, contact, mesh and increment sensitivity
in boundary-value problems. A reversal after a large loading step can be
difficult for global Newton iterations. Passing material tests cannot
establish settlement or pore pressure accuracy for a site. The model omits
creep, cyclic accumulation laws, liquefaction mechanisms and finite strains.

#### Recovery after an inadmissible trial

The [three-dimensional footing reversal test](../../tests/cpp_tests/custom_constitutive/test_hardening_soil_law.cpp)
replays one integration point at the start of the first unload of the Texas
North footing. At about 4,500 kN, a Newton trial for a 0.25 mm unloading
increment proposed an engineering shear increment $\Delta\gamma_{yz}$ of
about $-3.28$. This is an intermediate iterate. It would make $I+H$
indefinite. The material must reject the trial both with and without a
tangent request and preserve the last committed stress and history.

The test then supplies the converged strain increment from a retry at
0.125 mm. Its shear component is about $-5.87\times10^{-5}$. The updated
stress and history must agree with an untouched clone of the original
material point. The test supplies both increments explicitly. A global
solution strategy still needs to handle the rejection and decide whether
to retry.

```sh
KratosGeoMechanicsCoreTest --gtest_filter='*HardeningSoilSmallStrain_TrialRetryAtFootingReversal'
```

#### Checks against measurements

The comparisons below are research examples with site-specific assumptions.
The application tests use independent integration targets and state checks.
The field errors below are reported for context and do not define test
tolerances.
The field calculations used the cap calibration before the contractive flow
of Eqs. 7.39 and 7.40 was included, and local steps without error control.
They have not been repeated. In the plane-strain Singapore section of the
[resident benchmark](../../benchmarks/resident_section/README.md) the
calibration changed the final wall movement at I69 from 27.01 to 26.82 mm.
Error control changed it by less than 0.001 mm.

- **Initial stiffness.** For the four Singapore materials in
  [Leung, Pappin and Koo (2010), Table 2](https://files01.core.ac.uk/download/pdf/229086571.pdf#page=3),
  take $q=p'$ in triaxial compression, so the minor effective compression is
  $2p'/3$. With zero cohesion, fit $m$ and the reference modulus to the
  readings at $p'=80$ and $400$ kPa. For example, the Old Alluvium clay
  gives $m=\log(72/30)/\log(5)$ and $G_0(160)=30\cdot 2^m=43.74$ MPa
  against 46 MPa. The four held-out errors at 160 kPa range from 1.5%
  to 4.9% low. This checks pressure interpolation of $G_0$ only.
- **Texas North footing.** The drained quarter model used the field
  stiffnesses and 350 kPa prior overburden increment from
  [Obrzud and Truty, §5.3](https://www.zsoil.com/zsoil_manual_2018/Rep-HS-model.pdf#page=183).
  With three brick elements across the half-width and seven nominal load
  targets, the computed settlement at 10,250 kN was 83.23 mm. The
  [field reading after a hold](https://rosap.ntl.bts.gov/view/dot/4563/dot_4563_DS1.pdf#page=70)
  was 150 mm. The time-independent model omits the hold response. A
  monotonic loading check cannot replace the measured unloading sequence.
- **Shenton Park footings.** For the [four load tests](https://doi.org/10.5703/1288284317348),
  the material inputs used the first footing in calibration. The settlement
  errors for F1, F2 and F3 were 1.84, 1.15 and 4.34 mm RMS over six readings
  each. F3 needed a coarser mesh to cover the readings. None of the F4
  variants reached the last measured load, so a full-curve error is unavailable.
- **Berlin excavation.** A separate plane-strain solver used the Kratos
  material update at each integration point. A 7,040-cell section with
  three prestressed anchors reached the final cut at 16.8 m. The
  [benchmark report, Part I, Fig. 7](https://www.academia.edu/4101825/PART_I_RESULTS_OF_BENCHMARKING_PART_II_REFERENCE_SOLUTION_AND_PARAMETRIC_STUDY_CGG_IR006_2002March_2002_BENCHMARKING_IN_GEOTECHNICS_1)
  describes inclinometer readings referenced to the wall base. Subtracting
  the computed displacement at 32 m from the computed profile gives 1.83 mm
  RMS error at the 12 non-reference depths in Benz, Fig. 8.19. Absolute toe
  movement is unknown. A 28,160-cell check stopped after 81.29% of the final
  load release. It supplies no final displacement score.
- **Singapore excavation.** A separate plane-strain reconstruction of
  [Wang et al. (2019), Section A–A](https://doi.org/10.1016/j.compgeo.2018.12.004)
  used the first-round Case C stiffnesses and four levels of struts.
  Assuming bonded walls and initial water at wall-head level, the calculated
  final wall profiles exceeded the observations. The RMS errors were 14.87 mm
  at I69 and 6.80 mm at I70 over 17 elevations per wall. Refining from
  3,584 to 14,336 cells gave 15.55 and 6.95 mm. Groundwater assumptions
  and three-dimensional effects remain important uncertainties.
