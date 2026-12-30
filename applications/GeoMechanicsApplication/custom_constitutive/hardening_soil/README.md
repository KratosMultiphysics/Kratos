# Hardening Soil formulation

This is an effective-stress, small-strain interpretation of
[Schanz, Vermeer & Bonnier (1999)](https://doi.org/10.1201/9781315138206-27).
Equation numbers below refer to that paper unless a different source is specified.
The two mechanisms share stress. Only shear slip hardens the shear surface, and
only cap plastic volume moves the cap. Peak cohesion and friction remain fixed.

## Signs, stiffness and strength

Kratos uses tension-positive stresses and engineering shear strains. Negating
the stress tensor **before** sorting gives compression-positive effective
principal stresses $s_1\ge s_2\ge s_3$ with their matching eigenvectors.
The principal strains below are positive in compression. The stress shift
$a=c\cot\phi$ follows Eqs. 3, 4 and 24. Define

```math
L(t)=\left(\frac{t+a}{p_\mathrm{ref}+a}\right)^m,\quad
E_{50}=E_{50}^\mathrm{ref} L(\max(s_3,s_\mathrm{min})),\quad
E_\mathrm{ur}=E_\mathrm{ur}^\mathrm{ref} L(\max(s_3,s_\mathrm{min})).
```

Use isotropic elasticity with $G=E_\mathrm{ur}/[2(1+\nu_\mathrm{ur})]$ and
$\Delta\varepsilon_2^e=\Delta\varepsilon_3^e=-\nu_\mathrm{ur}\Delta q/E_\mathrm{ur}$
at constant confinement (correcting Eq. 6).
The floor applies only to stiffness. For a shear face $(i,j)$,

```math
q=s_i-s_j,\quad q_f=\frac{2\sin\phi}{1-\sin\phi}(s_j+a),
\quad q_a=q_f/R_f,\quad E_i=\frac{2 E_{50}}{2-R_f},
\quad B=\frac{2q}{E_i(1-q/q_a)}-\frac{2q}{E_\mathrm{ur}}.
```

Use the minor stress of that pair for its moduli. The admissible domain is
$B\le\gamma$ and $q\le q_f$. The latter is Eq. 23 and matches Eq. 2 on
the triaxial compression failure line. Evaluate $B$ only up to $q_f$.
At the cohesionless apex $q=q_f=0$, take $B=0$ with finite stiffness floor.

For constant confinement without cap flow or dilation,
$\varepsilon_1=q/E_\mathrm{ur}+B/2=q/[E_i(1-q/q_a)]$.
The elastic subtraction in Eqs. 7–9 therefore contains **twice** the elastic
axial strain. Subtracting it once, as suggested in
[#14366](https://github.com/KratosMultiphysics/Kratos/issues/14366#issuecomment-4475984253),
would leave $q/(2E_\mathrm{ur})$ extra strain. At $q=q_f/2$ the ideal
secant is $E_i(1-R_f/2)$. Eq. 1 uses $E_i=2E_{50}$ and thus gives
$(2-R_f)E_{50}$. Here the exact ideal half-strength secant follows the
paper's parameter definition and the [PLAXIS 2D 2024.1 manual, Eqs. 137 and
143](https://bentleysystems.service-now.com/sys_attachment.do?sys_id=0d2f6a7a97668a1081d373b0f053af9b#page=68).
The full model also includes cap and dilatancy strains.

## Shear flow

Let $u=\sin\phi_m=q/(s_i+s_j+2a)$, $w=\sin\phi_\mathrm{cv}=
(\sin\phi-\sin\psi)/(1-\sin\phi\sin\psi)$.
The **plus** shift corrects Eq. 12 for positive compression and gives
$u=\sin\phi$ at peak even with cohesion. The signed Rowe value is
$d_R=(u-w)/(1-uw)$. Use the standard HS convention in
[PLAXIS Eq. 148](https://bentleysystems.service-now.com/sys_attachment.do?sys_id=0d2f6a7a97668a1081d373b0f053af9b#page=71)
and [Rocscience Eq. 15.9](https://static.rocscience.cloud/assets/verification-and-theory/RS2/15-Hardening-Soil-Model-PLAXIS.pdf#page=4).

```math
d=\sin\psi_m=\begin{cases}
0 & u<0.75\sin\phi,\\
\max(0,d_R)&u\ge0.75\sin\phi,\ \psi>0,\\
\sin\psi&u\ge0.75\sin\phi,\ \psi\le0.
\end{cases}
```

Determine activation consistently in the cap calibration and the stress
update. The mobilized branch includes equality. Allow
$64\epsilon_\mathrm{mach}\max(|s_1|,|s_3|,q_*)$ in the comparison
with $q_*=0.75\sin\phi\,(s_1+s_3+2a)$. The principal stress terms
account for the loss of precision in $q=s_1-s_3$ at small $\phi$.
For example, with $c=0$ and $\phi=34^\circ$,
$K_0^\mathrm{NC}=(1-0.75\sin\phi)/(1+0.75\sin\phi)$ lies on this boundary.

Each nonnegative slip increment multiplies $n_i=(1-d)/2$,
$n_j=-(1+d)/2$, with the remaining component zero. Its trace is $-d$,
consistent with Eqs. 14–15 and 39 and opposite to the sign printed in Eq. 10.
Negative $d$ contracts, positive $d$ expands. At the critical void ratio set
$d=0$ (Eq. 38). Update $1+e=(1+e_\mathrm{old})\exp(-\Delta\varepsilon_v)$
using **total** volumetric strain. At peak any additional slip is perfectly plastic.

Before peak the shared $\Delta\gamma$ is the sum of the slip increments.
In triaxial compression, $2\Delta\varepsilon^s_1-\Delta\varepsilon^s_v$
equals that sum on faces 12 and 13. In extension,
$\Delta\varepsilon^s_v-2\Delta\varepsilon^s_3$ gives the same normalization
on faces 13 and 23. Equal loading in tied directions gives equal shares.
The superscript $s$ excludes cap strain.

## Cap and constrained calibration

```math
p=\frac{s_1+s_2+s_3}{3},\quad \alpha=\frac{3+\sin\phi}{3-\sin\phi},
\quad Q=s_1+(\alpha-1)s_2-\alpha s_3,\quad
F_c=(Q/M)^2+(p+a)^2-(p_c+a)^2\le0.
```

The mean corrects the missing divisor on p. 8 and the parentheses in Eq. 27
follow the ellipse on p. 9. This gives $p=p_c$ in hydrostatic yielding,
$Q=q$ in compression and $Q=\alpha q$ in extension. The associated normal
per unit plastic volume is $\mathbf{1}/3+Q\nabla Q/[M^2(p+a)]$.
Use $dp_c=H_\mathrm{ref} L(p_c)d\varepsilon_v^c$ from the rate law
(Eqs. 31–33). Both $H_\mathrm{ref}$ and $p_c$ have stress units.
Eq. 36 would give a dimensioned strain with that definition of $H$.
Integrating the reciprocal modulus instead, with $T=p_\mathrm{ref}+a$ and
$z=(p_c+a)/T$, gives

```math
\Delta\varepsilon_v^c=\frac{T}{H_\mathrm{ref}}\begin{cases}
(z_1^{1-m}-z_0^{1-m})/(1-m) & m<1,\\
\log(z_1/z_0) & m=1 .
\end{cases}
```

Initialize the smallest enclosing cap at
$p_{c,0}=\sqrt{(p+a)^2+(Q/M)^2}-a$ unless a larger intercept is prescribed.
Initialize $\gamma_0$ to the largest current $B$ among the principal pairs.
For $m=1$ the initial $p_c+a$ must be strictly positive. A virgin
cohesionless cap cannot leave zero under this logarithmic law.
As $m$ approaches 1 from below, a virgin pressure proportional to
$(\Delta\varepsilon_v^c)^{1/(1-m)}$ can fall below the representable
range of double precision. Such paths require a physically justified
positive initial stress or cap. The stiffness floor does not shift the cap.

For a virgin constrained path prescribe $s_h+a=k(s_v+a)$ where
$k=(K_0^\mathrm{NC}p_\mathrm{ref}+a)/T$.
The ratio of **physical** stresses equals the specified $K_0^\mathrm{NC}$
at $s_v=p_\mathrm{ref}$. For cohesive soils this defines the calibration
path explicitly. Start below reference with $s_h$ above the stiffness floor,
on both surfaces. Choosing any such start leads to the same local result.
For $c=0$ this is the proportional path. Write $P=(1+2k)/3$,
$U=E_\mathrm{ur}^\mathrm{ref}k^m$, $\nu=\nu_\mathrm{ur}$.
Along the ray $B$ scales as $(s_v+a)^{1-m}$, hence
$b=dB/ds_v=(1-m)B/T$ at reference. Subtracting elastic and shear
compliance from the target axial and volume compliance leaves

```math
A=\frac1{E_\mathrm{oed}^\mathrm{ref}}-\frac{1-2\nu k}{U}-\frac{1-d}2 b,\qquad
V=\frac1{E_\mathrm{oed}^\mathrm{ref}}-\frac{(1-2\nu)(1+2k)}{U}+db.
```

The axial component of the normalized cap normal must equal $A/V$.
Since $p_c+a=h(s_v+a)$, this determines both constants directly.

```math
M^2=\frac{1-k}{P(A/V-1/3)},\qquad
h=\sqrt{P^2+[(1-k)/M]^2},\qquad
H_\mathrm{ref}=h^{1-m}/V.
```

Require a sub-peak ray, $V>0$ and $A>V/3$. Then cap volume grows and
$b\ge0$ (neutral shear for $m=1$). All compliance terms scale identically
along the ray, proving the lateral increments vanish and Eq. 37 holds.
This closed-form calibration avoids fitting a discretization-dependent pair
of constants. Independent constrained replays can test both residuals.

## Stress integration

Use compression-positive variables within the point update. Let $D$ be the
isotropic elastic stiffness at unit Young's modulus and $b=s_3$. Use the
integral compliance over the confinement change, including any crossing of
the stiffness floor,

```math
E_*^{-1}=\frac{1}{b-b_0}\int_{b_0}^{b}\frac{dt}{E_\mathrm{ur}(t)},
\qquad T=S_0+E_* D\Delta\varepsilon.
```

This gives $E_*=E_\mathrm{ur}(b)$ at constant confinement. Recompute the
ordered eigenvalues $t$ and eigenvectors $U$ of $T$ within Newton's method.
Form $D$ directly for unit modulus. Evaluate the volumetric contribution
to $D\Delta\varepsilon$ from the trace before multiplying by the Lamé
coefficient. Sum the least and greatest normal strains first. This
reduces cancellation near incompressibility and makes the result
independent of the axis order. At an initially hydrostatic state
classify isotropic loading using the unscaled principal strain
increments. Comparing a small deviator with the trial mean pressure
can suppress resolved shear near incompressibility.

During unloading an elastic solution and a plastic return can both
satisfy the finite-step equations. Test the elastic branch first.
For $b_0>s_\mathrm{min}$, bracket a root on $0\le b\le b_0$ when
$t_3(b_0)<b_0$ and $t_3(0)\ge0$. The sign of $t_3(b)-b$ is the
sign of the smallest eigenvalue of

```math
\frac{S_0-bI}{E_*(b)}+D\Delta\varepsilon .
```

Here $S_0-bI$ is positive semidefinite and $1/E_*$ is positive
and nonincreasing. This matrix therefore decreases strictly in the
positive definite order. The unloading root is unique within this
interval. Apply Brent's method to $(t_3(b)-b)/b_0$ in $b/b_0$ and
test the recovered stresses with the same residual, history and
admissibility checks. Below the floor the unloading modulus is constant
and no scalar search is needed.

On complete elastic release from $b_0>0$ let $s_0$ be the largest
absolute initial stress component. A small error in the normal strains
can produce a large error in mean stress when $\nu$ approaches $1/2$.
With $\tau=64\epsilon_\mathrm{mach}$, require all three conditions at
$b=0$ before selecting the origin,

```math
\|t\|_\infty\le10^{-8}s_0,\qquad t_1-t_3\le\tau s_0,\qquad
\frac{(1-2\nu)|\sum t_i|}{3 E_*}
\le\tau\|\Delta\varepsilon\|_\infty .
```

The strain norm uses engineering components. The deviatoric check
accounts for cancellation of the old stress, while the volumetric
check uses the scale of the actual increment. Use the incoming principal
axes and the initial minor-stress projector for the limiting derivative
on this ray, also for cohesive materials. Both plastic histories stay fixed.

Plastic flow is coaxial with the returned stress. Eliminate the hardening
multipliers by consistency. With $[x]_+=\max(x,0)$,

```math
\Delta\gamma=[B(s_1,b)-\gamma_0]_+,\qquad
p_c=\max(p_{c,0},\sqrt{(p+a)^2+(Q/M)^2}-a).
```

Let $\lambda$ denote total shear slip. It equals $\Delta\gamma$ below
strength and may grow further at $q_f$. Use $b=z_3$, $s_2=z_2$ in the
open sector and $z_1=s_1+\kappa\lambda$. Usually $\kappa=E_\mathrm{ur}(b_0)$.
When $S_0=0$, $c=0$ and $p_{c,0}=0$, use
$\kappa=\sqrt{E_{50}(0)E_\mathrm{ur}(0)}$ to balance the scales of the
primary and unloading terms. This leaves the elastic predictor unchanged.
This coordinate increases through elastic unloading, shear hardening and
perfect plasticity without introducing another unknown. At fixed $b$,
first try $s_1=z_1$ and zero slip. At fixed ratio $x=q/(b+a)$,
$B$ varies as $(b+a)^{1-m}$ above the floor and as $b+a$ below it.
As $B$ increases with $x$ at fixed $b$, unloading at constant or
decreasing $x$ cannot increase $B$. On this branch use the zero-slip
tangent including at neutral unloading and at peak. Allow the smaller of
the local stress tolerance and $10^{-8}(b+a)$ in comparing deviators.
When the initial ratio is zero require zero trial deviator for this
test so that small shear increments can still activate virgin shear.
Check all shear inequalities against the incoming history.

On the plastic side of a neutral ray, use the bracketed elastic trial as
a starting point for the interior equations. Prefer an elastic solution
or a shear return with $b<b_0$ and no cap hardening. At a dilatancy
jump use the branch selection below before accepting positive slip.
For $z_1\ge b+q_f+\kappa[B(b+q_f,b)-\gamma_0]_+$ set $s_1=b+q_f$.
On the intervening branch invert the hyperbola using the root in $[0,q_f]$,

```math
Y=z_1-b+\kappa\gamma_0,\quad r=R_fY/q_f,\quad
A=1-2\kappa/E_\mathrm{ur}(b),\quad d=A+(2-R_f)\kappa/E_{50}(b)+r,
\qquad q=\frac{2Y}{d+\sqrt{d^2-4Ar}}.
```

This is the rationalized solution of $Y=q+\kappa B(b+q,b)$.
For $q_f=0$ the intervening branch is empty. On all branches
$\lambda=(z_1-s_1)/\kappa$. Both mechanisms can load together.
The cap volume increment $v$ follows the integrated law above. With unit
shear and cap flow directions $n$ and $N$ (normalized by slip and volume),
solve the three principal equations

```math
R=P\{s-t+E_*D(\lambda n+vN)\}=0,\qquad z=Pz .
```

Here $P$ is the identity or averages the upper or lower pair on a tied
edge. On the upper edge both stresses are strength-limited together.
A tied pair must accommodate the omitted trial stress difference. For the
lower pair, the maximum difference in plastic strain is
$-\lambda n_3+(2\alpha-1)vQ/[M^2(p+a)]$. For the upper pair it is
$\lambda n_1+(2-\alpha)vQ/[M^2(p+a)]$. Compare with
$(1+\nu)|t_i-t_j|/E_*$ and reject negative face shares. Check ordering,
compression, strength and shear admissibility of all three pairs.
At the cohesionless apex the strain must lie in the convex cone of
permutations of the peak flow. For contractive flow prefer the regular
branch, which can coexist with a zero-stress solution.

For $u_*=0.75\sin\phi$ with a **positive** jump $d_+=d_R(u_*)>0$,
the two limiting flows may point towards each other. Neither $d=0$
nor $d=d_+$ can then sustain the loading. Complete the graph at $u_*$
by allowing part of the slip to dilate. This is a numerical convention
for Eq. 148. If $\lambda_+$ of the total slip $\lambda$ occurs on
the mobilized side, its dilative volume is $v_s=d_+\lambda_+$.
Summing the two strain increments gives

```math
\Delta\varepsilon^s =
\frac{\lambda}{2}(1,0,-1)^T-\frac{v_s}{2}(1,0,1)^T,\qquad
0<v_s<d_+\lambda,\qquad
s_1=b+\frac{2u_*}{1-u_*}(b+a).
```

This is the limit of alternating flow on the two sides. Retain
$\lambda=B-\gamma_0>0$ and replace $z_1$ by $s_1+\kappa v_s$.
Differentiate the stress constraint and both terms in the strain.
Project on a tied edge and add the cap strain as before. Test this
interior solution first when starting on the switch, including at
the cohesionless origin, or in the last localized interval. For
an endpoint use the applicable one-sided flow. Treat volumes
within $64\epsilon_\mathrm{mach}\max_i |s_i|/\kappa$ of an endpoint
as unresolved in $z_1-s_1$. Require $\lambda>64\epsilon_\mathrm{mach}\gamma_0$
to sustain the jump. At zero slip use the shear-inactive
rate, allowing $64\epsilon_\mathrm{mach}$ relative roundoff on
the incoming shear history. Try one further Newton correction at
the switch or when the initial estimate already satisfies the
convergence test with positive slip. This resolves small shear
increments. Keep the correction only if it reduces the residual
and passes the convergence and admissibility checks. Use the local
stress tolerance to identify the switch, also bounding the
ratio error by $10^{-8}$ when the denominator is positive.
A negative jump can have two distinct admissible departures. Keep
the incoming branch there, with the following rule at the origin.

The mobilized ratio is undefined at zero stress when $c=0$. If there
is no interior solution on the switch, first try a departure with $d=0$.
Accept a shearing departure only if $s_3>0$ and $u\le u_*$ to tolerance.
Otherwise use the mobilized return, retaining the peak rule for slip
at the origin. This selection recovers the limit along a sub-threshold
proportional ray. For example, $s=t(0.01175,0.006,0.005)$ kPa with
$0<t\le1$ gives $u=27/67$ throughout. With $\phi=34^\circ$ this is
below activation. Starting with mobilized contractive flow instead can
select another root or miss a compressive solution. The selection at
the origin is an additional convention for this nonunique case.

### Principal strain equations

Let $e=\operatorname{diag}(U^T\Delta\varepsilon U)$,
$s^0=\operatorname{diag}(U^T S_0 U)$ and $h$ be the plastic strain
increment in the trial frame. Use tensorial shear strains for the
rotation. With $C=(1+\nu)I-\nu\mathbf{1}\mathbf{1}^T$, the equivalent
form $F=CR/E_*$ gives

```math
F=P\left(C(s-s^0)/E_*+h-e\right)=0.
```

The projection commutes with $C$. Except for bracketed unloading with
decreasing deviator, solve in strain to avoid subtracting large
volumetric stresses near incompressibility. Omit the common Lamé
term before diagonalizing $T$. It affects neither the trial axes nor
the gaps. Recover the middle normal strain from the imposed trace.
Backtrack on $F$ and scale the residual and Jacobian by $E_*$ after
differentiation. On bracketed unloading with $t_1-t_3\le s_{1,0}-b_0$
use the stress equations to resolve small changes in slip.

When $1-2\nu < 64\epsilon_\mathrm{mach}/10^{-11}$, recovering pressure
from a small volume residual can amplify roundoff beyond the local
tolerance. After identifying an elastic return or an inactive cap
with zero shear dilation and dilation derivative, use
$\operatorname{tr} h=0$ exactly. With $V=\operatorname{tr}\Delta\varepsilon$,
the equivalent normal residual is

```math
P\left[(1+\nu)(s-s^0)+E_*\left(h-e-\frac{\nu V}{1-2\nu}\mathbf{1}\right)\right].
```

Use this refinement outside the fixed-axis origin and sustained
mobilization cases. When the active set changes, use the corresponding
flow and derivative.

### Complete plastic release

For a cohesionless, compressive initial state with positive peak dilation
$d=\sin\psi$, a return to zero stress can still carry slip. With
$A=(1-d)/2$, $B_p=(1+d)/2$, the face flow is $(A,0,-B_p)^T$.
In the trial frame at $b=0$ the required plastic strain is
$u=e+C s^0/E_*$. For $\lambda=-\sum u_i/d>0$, its components must satisfy
$u_1\le A\lambda$ and $u_3\ge-B_p\lambda$. These inequalities describe
the convex hull of the permutations of the face flow times $\lambda$.

In the strict interior the stress derivative is zero. At the boundary
use the one-sided peak equations where a compressive branch leaves the
cone. Set $K=1+x_f$. For either edge write $s=bR$. Multiplication by
$L^T$ eliminates the slip and the split between faces.

| Active bound | $R^T$ | $L^T$ |
|---|---|---|
| $u_3=-B_p\lambda$ | $(K,K,1)$ | $(1,1,A/B_p)$ |
| $u_1=A\lambda$ | $(K,1,1)$ | $(B_p/A,1,1)$ |

For a fixed incoming state the limiting normal derivative is

```math
\frac{ds}{de} =
\frac{E_* R L^T}{L^T C\left(R+\frac{\partial_b E_*}{E_*}s^0\right)}.
```

Rotation of the returned stress contributes zero at the apex. When
both bounds are active, take the limit from the single peak face,
allowing $s_2$ to vary independently. Define
$\delta=64\epsilon_\mathrm{mach}\max(\|S_0\|_\infty,
E_*\|\Delta\varepsilon\|_\infty)$. Recheck a regular return for contact
if the stress is within the larger of $\delta$ and the Newton residual
tolerance of zero. The reconstructed face or edge residual must be at
most $\delta$. Recover the slip from the sum of the extensional components
divided by $-B_p$. This avoids division by a small dilation.

The determinant of the projected Jacobian on an edge has the sign
of the denominator above. The slip column and the projection leave
a positive scale factor. If the determinant is nonpositive or singular
to machine precision, retain the apex rate. A reversal of the major
and minor axes can put the regular solution inside the cone. In
`HardeningSoil_ApexReversal` a second admissible solution exists at
$b=0.290431$ kPa. A compressive perturbation can select that solution
discontinuously. There is no unique two-sided derivative.

### Starting from zero effective stress

At $S_0=0$ and $c=0$ the trial axes are the principal strain axes. Compute
these once. A vanishing trace to roundoff must not erase the deviatoric
increment. Classify isotropic loading using the unscaled principal strains.
Only trial differences enter the strain equations. Compute them from
$t_i=E_* e_i/(1+\nu)$, omitting the common volumetric stress.
For hydrostatic stress evaluate $Cs=(1-2\nu)s$ directly. In an elastic
hydrostatic return check convergence on the pressure residual
$E_*\|F\|_\infty/(1-2\nu)$. When the peak flow
has zero dilation the apex requires a trace-free increment to within
$64\epsilon_\mathrm{mach}\max_i |e_i|$. Even a small resolved compression
can generate substantial pressure when $\nu$ is close to $1/2$.
Select this apex before testing regular candidates. Its zero stress
tangent describes continued trace-free loading. At a finite old cap,
a one-sided compressive perturbation instead gives
$d\sum s_i/d\sum e_i=E_\mathrm{ur}(0)/(1-2\nu)$ below the stiffness
floor. A unique two-sided derivative does not exist there.

Use compressive starting stresses $b(1+x,1+x/2,1)$ in the deviatoric case.
These estimates affect the Newton search. Each candidate must still pass
consistency, branch and edge checks.

1. Start on $x_*=2u_* /(1-u_*)$ at the old cap or, for virgin loading,
   at the radius estimated from the trial stress. Limit the latter by the
   inverse cap integral for positive volume, ignoring shear dilation. When
   the mean trial stress is nonpositive, use the trial norm for the estimate.
2. If this fails, try $b=p_\mathrm{ref}$. Keep $x_*$ for sustained
   mobilization. Use zero spread for suppressed flow and otherwise the
   midpoint between activation and failure in hyperbolic strain
   $x/(1-R_f x/x_f)$, with $x_f=q_f/b$.
3. For $b$ up to the stiffness floor, estimate the spread from
   $e_1-e_3\simeq(1+\nu)xb/E_\mathrm{ur}(0)+B$. Both terms are linear
   in $b$. On a dilating branch invert the Rowe relation with dilation
   estimated from $-\sum e_i/(e_1-e_3)$ where applicable. This estimate
   neglects elasticity, edge sharing and cap flow. For sustained
   mobilization also start the interior equations at both ends
   $s_2=b$ and $s_2=b+x_* b$ using this estimate and the cap estimate.
4. For virgin loading at peak or sustained activation, adding
   $d(e_1-e_3)$ to the volume
   cancels the slip contribution on a single face. Neglecting elasticity
   gives $v\simeq(\sum e_i+d(e_1-e_3))/(1+d(N_1-N_3))$. For positive
   numerator and denominator invert the cap law to estimate confinement
   up to the stiffness floor. Use the strain spread as the initial slip
   and $d=d_+/2$ for the sustained case.
5. At peak with $d>0$ also use the untied component $i$ on each edge.
   Ignoring elasticity only for this estimate, the trace and $e_i$ give
   $\lambda\simeq(e_i-N_i\sum e_j)/(n_i+dN_i)$ and
   $v\simeq\sum e_j+d\lambda$. For positive slip and volume, invert
   the cap law and try this estimate below the stiffness floor.

### Contractive loading and nonuniqueness

An active contractive shear surface can admit both unloading and continued
plastic flow. In the absence of cap growth the consistency equation gives

```math
(1+\nabla B^T D_e n)\,d\lambda=\nabla B^T D_e\,d\varepsilon.
```

When the factor multiplying $d\lambda$ and the right side are both negative, $d\lambda>0$ satisfies
consistency while the elastic solution unloads into the interior. Here
$D_e$ is the current elastic matrix and $n$ includes the edge partition.
This loss of uniqueness can occur for negative $\psi$ and a large
$\nu_\mathrm{ur}$. A small residual alone cannot distinguish the roots.

After checking elastic unloading towards lower confinement, prefer
continuation towards increasing confinement for positive volume $V$,
mobilized $d=\sin\psi<0$ and $b_0$ at or above the stiffness floor.
Estimate the new stress by scaling $T=s_0+a\mathbf{1}$ by $t>1$. Write
$y=\int_1^t z^{-m}dz$ and $\rho=\sqrt{(p_0+a)^2+(Q_0/M)^2}$. Along
this ray $B=t^{1-m}B_0$. The elastic volume, shear contraction and cap
compaction give three terms, with delays for the previous history.

```math
\begin{aligned}
V &= A y + \max(S y-\delta_s,0)+\max(C y-\delta_c,0),\\
A &= (1-2\nu_\mathrm{ur})\sum_i T_i/E_\mathrm{ur}(b_0),\\
S &= -d(1-m)B_0,\qquad \delta_s=-d\max(\gamma_0-B_0,0),\\
C &= \rho J(\rho-a),\qquad
\delta_c=\int_{\rho-a}^{\max(p_{c,0},\rho-a)}J(p)\,dp .
\end{aligned}
```

Here $J$ is the reciprocal cap modulus. The right side is the maximum
of four affine functions with positive slopes. Take the smallest of
their inverse values at $V$. Use the inverse below with $w=y$ to
obtain $t$. Calculate the starting slip directly as
$\max((1-m)B_0 y-\max(\gamma_0-B_0,0),0)$. This avoids subtracting
nearly equal hardening values and gives exactly zero for $m=1$.

Write $\tau=64\epsilon_\mathrm{mach}$. Test for an initially active
shear surface within $\tau\max(\gamma_0,s_{1,0}\partial B/\partial q)$.
This includes the effect of roundoff in the principal stress difference.
If active and $1-m>\tau$, start with a slip of at least $2\tau\gamma_0$.
For estimated slip above $\tau\gamma_0$, augment the major stress by at
least $2\tau s_1$. This biases the first estimate towards active shear
even for short increments or a small hardening slope. Before peak,
$B/q$ increases with $q$ at fixed confinement, so
$\partial B/\partial q\ge B/q$. For a neutral or inactive estimate
reduce the major stress by the same stress margin, keeping it at or
above the minor stress. Solve the full equations without a lower
bound on slip or an offset in stress. Accept this candidate
only when $b>b_0$ and the usual residual, ordering and yield checks
pass. Otherwise retain the trial and fallback searches. On the peak the
estimate omits additional perfectly plastic slip.

This branch selection is a numerical convention. Even when both
solutions increase confinement, it can select continued shear over an
admissible elastic increment. Check sensitivity to the stress path and
material parameters when $1+\nabla B^T D_e n\le 0$. The tests
`HardeningSoil_ContractiveCap`, `HardeningSoil_ShearRay` and
`HardeningSoil_DelayedShear` cover constrained compression and
shear paths with and without a delay. `HardeningSoil_RisingPressure`
checks unloading under rising confinement. `HardeningSoil_NeutralRay`,
`HardeningSoil_WeakShearGradient` and `HardeningSoil_LowFrictionRay`
check the branch selection near $m=1$ in two pressure units.

### Cap continuation

After an unsuccessful trial return at nonzero shifted confinement,
estimate the cap radius $r=p_c+a$ from a positive volume $v$.
Let $r_0=p_{c,0}+a$, $J_0=(dv/dp_c)_0$ and $w=v/(r_0J_0)$. Invert
the integrated cap compliance using

```math
\log(r/r_0)=
\begin{cases}
\log(1+(1-m)w)/(1-m), & m<1,\\
w, & m=1 .
\end{cases}
```

Use the initial-stiffness trial norm plus $a$ as an upper bound on
the estimate. For $s=b\mathbf{1}+x(b+a)(1,\theta,0)^T$ the cap gives

```math
b+a=\frac{r}{\sqrt{[1+(1+\theta)x/3]^2+
                    [x(1+(\alpha-1)\theta)/M]^2}} .
```

First try $v=V$ and the initial stress ratios, including the two
ends and midpoint of the middle stress interval to allow an edge to
release. On a very soft cap, neglect the initial deviator, elastic
strain and dilation to estimate $y=Q/(p+a)$ from
$e_2-V/3\simeq V(\alpha-1)y/M^2$. For $0<y<3(\alpha-1)$ this gives
$x=2y/(1+\alpha-y)$ at midrange. Also try the activation ratio.

At peak $N_1-N_3=3(\alpha^2-1)/M^2$. Estimate the strain spread
$g=(1+\nu)(t^0_1-t^0_3-s_{1,0}+b_0)/E_\mathrm{ur}(b_0)$ from the
initial-stiffness trial values $t^0$. Eliminating slip gives

```math
v\simeq\frac{V+dg}{1+d(N_1-N_3)},\qquad
\lambda\simeq g-(N_1-N_3)v.
```

Require a positive denominator and volume for this estimate. On a
dilating peak face the cap can grow even when $V<0$. All estimates
initialize the same coupled equations with the full elastic increment.

At $m=1$ a fixed $x$ above the stiffness floor leaves $B$ unchanged.
When the cap grows, refine the solution and test the shear-inactive
limit if slip is within $64\epsilon_\mathrm{mach}\gamma_0$. Reconstruct
the previous $x$ bounded by $x_f=q_f/(b+a)$ and require zero slip,
convergence and admissibility. This selects a one-sided derivative
even on a peak ray without additional slip.

### Cap coordinates for Newton iteration

On a soft cap at peak or sustained activation, $z_1$ controls only
the plastic strain. During cap loading in the strain formulation,
scale this column to the infinity norm of the Jacobian before the edge
projection. Undo the scaling in the Newton step, including $z_2$ on
an upper tie. These coordinates have zero direct stress derivative,
so that the returned stress map is unchanged.

For distinct principal stresses outside sustained mobilization,
$dp=dQ=0$ gives
$ds=(1+x_f,-2-x_f,1)^T\,db$ because $(2\alpha-1)/(2-\alpha)=1+x_f$.
Along this direction both the cap normal and its volume are fixed.
Evaluate the shear terms directly, avoiding subtraction of large cap
derivatives. Recover the original step using $dz_1=ds_1+\kappa\,d\lambda$.

On a single peak face $s_1=b+x_f(b+a)$ and
$Q/(p+a)=6\sin\phi/(3-\sin\phi)$. The flow directions are constant
and $p_c+a$ is proportional to $T=\sum s_i+3a$ on the active cap.
In place of the Newton variation in $s_2$, use a scaled trace variation.
Let $k=(dv/dp_c)(p_c+a)/T$. Then

```math
ds=(1+x_f,-2-x_f,1)^T\,db+(0,1,0)^T\,dT,\qquad
dT=\frac{d\hat z_2}{1+E_* k},\qquad dv=k\,dT .
```

This avoids cancellation of large cap terms for changes at fixed trace.
For a step from the cohesionless origin ending below the stiffness floor,
only the elastic strain distinguishes different $b$ at fixed $T$ and slip.
The largest change between the two edges is
in $s_2$. The end values of $b$ are $b_l=T/(3+x_f)$ and $b_u=T/(3+2x_f)$.
When $(2+x_f)(b_l-b_u)\le64\epsilon_\mathrm{mach}\max_i|t_i|$, test the lower
then upper edge at the same trace and slip. Use the first that satisfies
the residual, peak, cap and face partition checks. Otherwise keep the
original return. This is a numerical selection at the limit of strain
resolution. Corner tangents are one-sided.

Finite increments can have several compressive solutions, including
different amounts of dilation on the same activation ray. The search
order defines a selection, with no uniqueness guarantee. Check the
increment size when the selected return changes. At very small pressures
a finite peak slip can coexist with an unbounded cap compliance as
$b\to0$. The inverse cap pressure and its derivative must remain
representable in the selected pressure units.

### Local convergence

Newton uses backtracking and at most 32 iterations per candidate.
A tensile predictor can collapse the initial principal differences to zero.
Outside the deviatoric origin search above, if the ordinary face, edge
and apex checks fail and $p_{c,0}+a>0$, retry the same equations with
$z_2=z_3=p_{c,0}$ and
$z_1=z_3+(1+\nu)(t_1^0-t_3^0)$ before bisecting. Apply the candidate
edge constraints to this starting point. Here $t^0$ uses the initial
stiffness. The added spread is the difference of the major and
minor trial elastic strains multiplied by $\kappa$. This changes only
the initial estimate. Check the same residuals and admissibility conditions
at convergence.

When the required cap pressure equals the previous one to roundoff,
use the loading slope for an outward trial correction and the unloading
slope otherwise. Test $N^T R<0$ in stress form and $N^T F<0$ in strain
form. Exclude the singular virgin origin and the pressure refinement
with zero plastic trace. This rule only selects a Newton direction.
The cap volume is unchanged and the converged derivative uses the actual
compaction. A trial step switching a surface on or off can increase the
residual. In that case try one further correction and accept the pair
only if it reduces the original residual. Intermediate estimates may
explore $b\ge -a$. Accepted stresses must satisfy $b\ge0$.
In elastic unloading solve for confinement and recover the other stresses
from $s_i=b+(t_i-t_3)$. Preserve a hydrostatic solution if the trial
spread is at most $64\epsilon_\mathrm{mach}\max_i|t_i|$. Otherwise recover
the trial gaps even below the convergence tolerance.

The target stress residual is $10^{-11}\max_i |s_i|$ with a roundoff
floor of 64 machine epsilons times the larger of the reference pressure
and previous maximum principal stress magnitude. At the virgin
cohesionless origin there is no initial stress subtraction. Limit the
reference pressure in this roundoff estimate to
$E_\mathrm{ur}(0)\max_i|e_i|$ there. Use the same stress scale
when testing the corner partition. Also limit any principal ordering
violation to $10^{-8}\max_i|s_i|$, including close to the apex.
The strength and shear
inequality tolerance is $10^{-8}$ relative to stress and shear scales.
The cap equality or inequality holds by construction. Failed returns and
discontinuous dilatancy activations trigger bisection up to depth 12.

Each accepted step is also repeated as two half steps from the same state.
Bisect if the results differ by more than $10^{-3}$ in stress, shear history
or cap pressure. The scales are the largest stress component plus $a$ and
the stiffness floor, the larger of the shear history and that stress divided
by $E_{50}^\mathrm{ref}$, and the larger of the stress and the shifted cap
pressure. This applies to elastic steps too, since the minor stress can
change direction. It stops at depth 6, i.e. 64 parts. A split restarts the
whole increment with pieces of that size. Keep the full step if
a half step has no admissible return. The two halves only provide the
estimate, so a step that passes gives the same result as without the check.
The decision uses values alone. A tangent request does not change it.

The law keeps the bisection level until the load step is accepted. Deciding
it afresh at each global iteration makes the stress jump whenever a point
switches between split and unsplit. In the footing case `n9` of the resident
solver that raised the Newton corrections from 266 to 889 with 20 rejected
steps. With the stored level it takes 272 and none. An earlier trial with a
larger strain can therefore refine the accepted step, which changes the
stress within the tolerance above.

On random strain paths with steps near 0.3% per component the largest stress
error fell from 79% to 3% for HS and from 78% to 5% for HS-Small. The median
is about 0.3%. The [resident GPU solvers](../../benchmarks/resident_vulkan/README.md)
use the same rule, except for the footing benchmark. Every step now needs
at least three single steps. A two-cell footing run took about twice the
CPU time with the same 207 global iterations. Its loads changed by at most 0.006%.

The final crossing interval uses the incoming flow unless the stress
ratio stays on the positive jump. A void cutoff crossing
splits the increment at the exact logarithmic volume change, including on
reversal. For the cutoff decision, resolve volume changes relative to
$64\epsilon_\mathrm{mach}\|\Delta\boldsymbol\varepsilon\|_\infty$ in
engineering components. At $e_\mathrm{old}=e_\mathrm{cv}$ take the
maximum of this tolerance and $\epsilon_\mathrm{mach}$, since
subtracting accumulated strains can produce spurious changes in relative
volume. Preserve $e$ for an unresolved trace. At an
endpoint within this tolerance of the logarithmic crossing, store
$e_\mathrm{cv}$ exactly. Otherwise use
$\Delta e=(1+e_\mathrm{old})\operatorname{expm1}(-\Delta\varepsilon_v)$.
A failed trial leaves the input state unchanged.

### Algorithmic derivative

For each engineering strain column differentiate the accepted equations,
including changes to the previous stress, $\gamma_0$ and $p_{c,0}$ from
earlier substeps. With $A$ the derivative of the unprojected residual
with respect to $z$, solve with $PAP+I-P$. Differentiate the modulus using
$\partial_b E_*=E_*(1-E_*/E_\mathrm{ur}(b))/(b-b_0)$ or its limit.
For a short chord write $\ell(p)=\max(p,s_\mathrm{min})+a$,
$y=(b-b_0)/\ell(b)$ and $w(t)=[\ell(b)-\ell(b_0+t(b-b_0))]/(b-b_0)$.
With $A_j=\int_0^1 w(t)^j\,dt$, expansion of the compliance integral gives

```math
\partial_b E_*=\frac{mE_*}{\ell(b)}
\left[A_1+y\left(\frac{m+1}{2}A_2-m A_1^2\right)+O(y^2)\right].
```

Above the floor $A_1=1/2$ and $A_2=1/3$. On crossing, integrate the
clipped linear function on the two parts of the chord. Use the expansion
for $|y|\le\sqrt[3]{\epsilon_\mathrm{mach}}$ to balance the truncation
error against roundoff in the divided difference. At constant pressure
use the limiting slope above the floor and zero at or below it.

In the strain formulation differentiate before applying $E_*$ as a
row scale. For variations of the incoming state and imposed strain
rotated into the converged frame this gives

```math
E_*\,dF=P\left[C(ds-ds^0)+E_*(dh-de)
            -\frac{dE_*}{E_*} C(s-s^0)\right].
```

Use $dE_*=\partial_b E_*\,db+\partial_{b_0} E_*\,db_0$. The two
rotation terms in $ds^0$ and $de$ cancel from the diagonal because
$U^T T U$ is diagonal. Directly rotating the strain variation avoids
forming and then cancelling large bulk stiffness terms. For the
zero-plastic-trace refinement replace $C$ by $(1+\nu)I$ and $de$
by $de+\nu\,dV\mathbf{1}/(1-2\nu)$ in this expression.

In the principal frame the off-diagonal derivative is
$(s_i-s_j)(U^T dT U)_{ij}/(t_i-t_j)$. This includes rotation of the
elastic trial even when stress and strain increments are noncoaxial.
Use a ratio of one on elastic branches.
The resulting tangent generally lacks major symmetry.

The common principal-stress utility tests off-diagonal components against
an absolute tolerance of $10^{-16}$. To resolve directions even at low
confinement, let $x$ be the maximum absolute component of the current
stress tensor. For $x>0$, divide by $b_s=2^{\lfloor\log_2 x\rfloor}$
before diagonalization and multiply the principal values by $b_s$
afterwards. This binary scale places the largest magnitude in $[1,2)$
without rounding its significand. Use $b_s=1$ for zero stress.
Reject nonfinite trial stresses, principal stresses, derived histories and
requested tangents before writing any output or committing a new state.

At equal eigenvalues use a symmetric minor-stress derivative. Preserve
elastic splitting and suppress relative rotation on a persistent plastic
edge. At hydrostatic cap loading the isotropic selection matches bulk and
simple shear directions. At switching surfaces the derivative is one-sided.
Adaptive bisection, including error control, differentiates the accepted partition. Perturbations
that change that partition can cross a discontinuity. For a void cutoff the
fraction itself is differentiated.

Near a repeated principal stress the individual directions are sensitive
to rounding. For two distinct eigenvalues the change of a unit eigenvector
satisfies $u_j^T du_i=(u_j^T dT u_i)/(t_i-t_j)$. Even an elastic tangent
depends on that direction through the pressure derivative. Decimal unit
conversion can therefore change a tangent more than the stress, particularly
for gaps close to the tie tolerance. The `HardeningSoil_ScaledTangent` test
uses a $10^{-10}$ kPa gap at 1 kPa confinement in Pa, kPa, MPa and GPa.
It checks a nonzero normal response to engineering shear analytically.
`HardeningSoil_SmallConfinement` repeats this check in plane strain at
$10^{-4}$ kPa confinement with the same relative gap.
`HardeningSoil_CyclicPermutation` checks all entries after exactly
relabeling axes. With a prescribed gap of $10^{-11}$ kPa at $0.1$ kPa
confinement this avoids rounding the inputs during the transformation.

For example, use the [loose Hostun parameters](#independent-triaxial-calculation)
and unload in one increment. Use the initial enclosing histories for the
stress below and a 0.01 kPa stiffness floor. These components are
compression-positive with engineering shear strain. Negate both vectors
at the Kratos interface.

| Component | Initial stress (kPa) | Strain increment |
|---|---:|---:|
| $xx$ | 29.280736357659435 | -0.0027754484542009653 |
| $yy$ | 24.58645627876397 | -0.001989017938381894 |
| $zz$ | 22.132807363576596 | -0.0015787785926720298 |
| $xy$ | -10.16699539776463 | 0.003397664203791037 |
| $yz$ | 3.161078238001315 | -0.001052856966030183 |
| $xz$ | -6.2274819197896125 | 0.0020803254259286743 |

Read as binary64, then multiply stress and pressure-valued properties by
1,000 in binary64 for the Pa case. Both paths end near $s_3=0.03125$ kPa.
Solving the elastic pressure equation above at 88 digits for each represented
input gives gaps of $3.124014$ and $3.125599$ times $10^{-12}$ kPa.
Centered stress differences on these high-precision solutions at strain
steps $10^{-24}$ to $10^{-30}$ give tangent infinity norms of 17,586.182
and 17,586.417 kPa. After conversion to kPa the norm of the difference
is $\|D_\mathrm{Pa}-D_\mathrm{kPa}\|_\infty=4.860832$ kPa.
By the triangle inequality, approximations within $10^{-4}$ relative to
their respective derivatives must differ by at least 1.34357 kPa.
Thus a $10^{-9}$ relative unit comparison cannot hold uniformly for
smooth tangents at arbitrarily small gaps. Multiplication by 1,024
preserves the represented stress and gives identical converted derivatives.

#### Small elastic gaps and short floor crossings

An elastic unloading step can leave a minor gap smaller than one unit
in the last place of the **initial** stress. Also, a small error in $b$
can change the fraction of a short chord above the stiffness floor.
Both effects amplify rounding in the tangent. With $S_0$ the initial
compression-positive tensor and $L$ the unit-modulus elastic stress
increment, let $v$ be a unit eigenvector for a simple minimum at the
solution. Then

```math
F(b)=b-\lambda_{\min}(S_0+E_* L)=0,\qquad
F'(b)=1-\partial_b E_*\, v^TLv
=\frac{E_*}{E_\mathrm{ur}(b)}
 +\frac{\partial_b E_*}{E_*}(v^TS_0v-b_0)>0 .
```

The equality follows from the chord derivative above. The final term is
nonnegative because $v^TS_0v\ge b_0$ and $E_\mathrm{ur}$ is nondecreasing.
This bound holds at a compressive root, including each one-sided
selection in the minor eigenspace at a tie and either one-sided slope
at $b=b_0=s_\mathrm{min}$. Outside the root a nonpositive derivative
terminates refinement.

Let $s=\max_i|s_i|>0$, $\tau=10^{-11}$ and $s_L$ be the local residual
target divided by $\tau$. Refine a requested elastic tangent if either
of the following conditions holds.

- $\partial_b E_*\ne0$ and $\tau s < s_2-s_3 \le \sqrt{\tau}\max(s,\|S_0\|_2)$.
- $\max(|b_0-s_\mathrm{min}|,|b-s_\mathrm{min}|)\le\sqrt{\tau}\,s_L$.

Both thresholds use the square root of the local tolerance to flag a
potential loss of half the significant digits in the gap or chord fraction.
They do not bound the error. The spectral norm makes the gap criterion
independent of the Cartesian axes. Use Boost's header-only
`cpp_bin_float_quad` for the shifted projections, chord and pressure
corrections. Diagonalize $U^T(S_0+E_* L-bI)U/s$ in double precision
after the subtraction. Apply the same shift about the previous Rayleigh
quotient to resolve $b_0$. Allow six Newton evaluations with a scaled
minor residual target of $\epsilon_\mathrm{mach}^{3/2}$. Retain the
original derivative if the correction fails or a principal stress
differs by more than $10^{-8}s$. The stress, history, active set and
symmetric selection at ties are unchanged. Precision lost when specifying
the original inputs cannot be recovered.

`HardeningSoil_CloseTriple`, `HardeningSoil_UnloadingGap` and
`HardeningSoil_ObliqueUnloading` compare against the implicit derivative
for the actual binary inputs. `HardeningSoil_FloorCrossing` checks a
pressure chord spanning $2\times10^{-11}$ kPa across the stiffness floor.

On complete elastic release from above the floor, resolve the incoming
frame in the same shifted coordinates. For a fixed initial state and a
distinct minor direction $v_0$, the limiting stress variation is

```math
dS=E_*\,dL+[E_\mathrm{ur}(0)-E_*]\,\frac{S_0}{b_0}
              (v_0^T dL\,v_0).
```

It follows by substituting $L=-S_0/E_*$ and differentiating the
pressure-dependent modulus along the incoming branch. This limit
depends on the initial minor direction even though the final stress
vanishes. `HardeningSoil_ReleaseUnits` checks it for a rotated
nearly hydrostatic initial stress in kPa and Pa.

### Material-point verification

Run the GeoMechanics C++ tests with `--gtest_filter='*HardeningSoil*'`.
`test_hardening_soil_origin.cpp` prescribes compressive targets using
integrated compliance and both plastic strains. It checks the inverse
return, a rotated pure shear step, isotropic reloading and all six tangent
columns under nearly incompressible double yielding. At peak, test the
constant-trace direction on a single face and prescribed slip on both
edges. For negligible elastic strains, scaling the applied strain by
$r$ scales the stress by $r^{1/(1-m)}$ on a virgin peak edge. Thus
$(1-m)D_\mathrm{alg}\Delta\varepsilon=\sigma$ in this limit.

`test_hardening_soil_continuation.cpp` checks loading from nonzero
effective stress. For an exact finite path below the stiffness floor,
take $c=\psi=0$ and $s=b(1+x,1,1)^T$. With symmetric shear sharing on
the lower edge, require the elastic and shear increments together to
be parallel to the cap normal. Substituting $n=(1/2,-1/4,-1/4)^T$
and $d\lambda=dB$ gives

```math
x=\frac{x_f}{R_f}\left[1-\frac{E_\mathrm{ur}/E_i}
 {(1-2\nu)(1/3+3/M^2)}\right],\quad
p_c=b\sqrt{(1+x/3)^2+(x/M)^2}.
```

For $0<x<x_f$ and increasing $b$ the exact strain direction is $N$.
Both $E_\mathrm{ur}$ and the ratio $p_c/b$ are constant. The imposed
trace is $(1-2\nu)(3+x)\Delta b/E_\mathrm{ur}+v$. Use the Hostun
properties with $m=0.95$ and increase $b$ from $10^{-10}$ to
$10^{-3}$ kPa. The end pressure $p_c=0.0016146040$ kPa, shear history
$0.00025716128$ and directional tangent follow from this scalar relation.
The same tests also cover shifted peak rays with and without additional
slip, rotating edge returns and unloading at the dilation switch.

`test_hardening_soil_paths.cpp` solves radial equilibrium in drained loading
and prescribes zero volume in sealed loading. At 2% Hostun compression the
step refinement gives the following values. Stresses are in kPa.

| Steps to 2% | Drained $q$ | Drained $\varepsilon_v$ (%) | Sealed $q$ at 300 | $\Delta u/300$ | Sealed $q$ at 600 | $\Delta u/600$ |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 505.424 | 0.65440 | 303.558 | 0.487178 | 584.006 | 0.464821 |
| 200 | 505.529 | 0.65454 | 303.563 | 0.487187 | 584.019 | 0.464832 |
| Independent path | 505.634 | 0.65467 | 303.569 | 0.487196 | 584.031 | 0.464843 |

Constrained tests start at two pressures on the calibration ray and
recover $K_0^\mathrm{NC}$ and $E_\mathrm{oed}^\mathrm{ref}$ in one and
16 steps for $c=0,10$ kPa and $m=0.65,1$. Smooth tangent tests use a
rotated inverse solution and centered perturbations of all six columns.
They require relative norm error below $10^{-4}$. The tests also cover
one-sided sliding, cutoff reversal with and without continued shear,
and rollback after exhaustion.

For the sustained switch test set $\psi=20^\circ$, $p_{c,0}=500$ kPa
and impose $u=u_*$ on the Hostun card. Let $x=2u_* /(1-u_*)$ and
$s_2=(s_1+s_3)/2$. For $b$ increasing from 100 to 105 kPa with
$d=d_+/2$, $\Delta\gamma=0.000197764845$. Since
$\Delta(\varepsilon_1-\varepsilon_3)=(1+\nu)x\Delta b/E_*+\Delta\gamma$,
changing both extreme strains equally by $|h|<d_+\Delta\gamma/4$
leaves the stresses fixed. The tangent must annihilate $(1,0,1)^T$.
Additional tests cover entry from below, loading from zero stress
and an upper edge with cohesion and cap hardening.

For `HardeningSoil_CompressiveTrial` use $m=1$, $\nu=0.49$ and
$\psi=-3^\circ$. From $(30,20,10)$ to $(10,6.25,5)$ kPa the elastic
compliance is $\ln(2)/3000$ in inverse kPa. The initial-stiffness
trial has only positive eigenvalues but reverses the ordering. The
elastic chord retains the ordering and stays within both surfaces.
For an elastic increment with distinct end stresses define the minor
direction $w$, $\bar C=1/E_*$, $H=-(\bar C'/\bar C)(S-S_0)$ and
$Z=D\,d\varepsilon/\bar C$. The derivative at fixed initial state is

```math
dS=Z+H\,\frac{w^T Z w}{1-w^T H w}.
```

In coaxial unloading with unchanged ordering, the minor normal
component thus uses $E_\mathrm{ur}(b)$ at the end, including below the
floor. `HardeningSoil_RotatedSwitch` checks the rotated derivative at
$b=1$ kPa, $\nu=0.4999$ and $m=1$.

The `HardeningSoil_DeepNeutral` test unloads from $(250,175,100)$ kPa
with $\psi=20^\circ$ and $m=1$ to $b=0.015$ kPa. The two binary64
increments differ in the last digits. With $x_0=1.5$,
$J=e_3+\nu\sum e_i/(1-2\nu)$ and
$N=n_3+\nu\sum n_i/(1-2\nu)$, the two scalar checks are

```math
J=\frac{(1+\nu)p_\mathrm{ref}}{E_\mathrm{ur}^\mathrm{ref}}\ln(b/b_0)+N\lambda,
\quad e_1-e_3-x_0 J=\frac{(1+\nu)b}{E_*}(x-x_0)+(1-x_0 N)\lambda.
```

Here $e$ is the compression-positive increment and $\lambda$ is the
increase in $B$ on the loading side. Rounding the middle strain to
preserve the trace gives a ratio change within the neutral comparison
tolerance. The numerical selection is the elastic rate
$D_{33}=15004.00027$ kPa. The exact binary64 inputs treated at higher
precision give a positive left side of $1.36\cdot10^{-18}$ in the
second equation, below the resolution of this comparison.
For the other increment the scalar equations at 70 digits give
$\lambda=4.58\cdot10^{-17}$ and the active rate $D_{33}=18.07517$ kPa.
The distinct one-sided derivatives describe the same limiting stress.

The rotated elastic unloading and low-confinement peak/cap tests
prescribe the end state for one implicit increment. For the former,
the minor stress falls from 100 to 30 kPa at $m=1$. The mean compliance
is $\ln(100/30)/42000$ in inverse kPa. The latter uses a synthetic
$E_\mathrm{ur}^\mathrm{ref}=300000$ kPa and $p_{c,0}=0.2$ kPa, with
0.0001 slip beyond peak. These checks recover the discrete solution
with error control switched off. A sequence of smaller increments can give a different result when the
principal directions or plastic flow change during loading. Error control
estimates this difference and limits it per local step, but errors can
still accumulate over many increments.

For example, parameterize the rotating elastic stress path as
$S(t)=S_0+t(S_1-S_0)$ with the one-step stress $S_1$. The smaller
eigenvalue of the $xz$ block is
$b(t)=[300-223t-\sqrt{(100-85t)^2+64t^2}]/2$ kPa.
Along a proportional strain ramp the differential compliance gives
$\int_0^T dt/b(t)=\ln(100/30)/70$. Simpson integration gives
$T=1.003428896$ and Kratos $\sigma_{xx}=-200+154T=-45.471950$ kPa.
At 16, 32 and 64 equal increments the absolute errors are 0.003128,
0.000784 and 0.000196 kPa. The single-increment target is $-46$ kPa.

During plastic loading the work conjugate to shear slip is
$[q-d(s_1+s_3)]/2\ge0$ since $d\le q/(s_1+s_3+2a)$. The work conjugate
to cap volume is $p+Q^2/[M^2(p+a)]\ge0$. In `HardeningSoil_RotationWork`
both mechanisms remain active. Integrate the differential compliance
by fourth-order Runge–Kutta in the rotating principal frame, applying
the elastic shear compliance to off-diagonal components. The limiting
Kratos $\sigma_{xy}$ is $-7.95364032$ kPa. Shear and cap contribute
0.00665909 and 0.02415868 kPa to plastic work per unit volume.
The end-stress rule recovers the following values.

| Increments | $\sigma_{xy}$ (kPa) | Plastic work (kPa) |
| ---: | ---: | ---: |
| 8 | −7.937206 | 0.0308552 |
| 16 | −7.945394 | 0.0308365 |
| 32 | −7.949510 | 0.0308271 |


## Independent triaxial calculation

Run `python3 reference_paths.py` here. It integrates compliance at prescribed
$q/s_3$ by midpoint quadrature. For a sealed test it solves zero volume
change by bisection in radial stress. Cap pressure is the running maximum of
the enclosing intercept. The reference covers cohesionless compression up to
first failure. It uses no production return algorithm or pore-pressure degrees
of freedom.

The Karlsruhe comparison uses the [Felić et al. (2026)](https://doi.org/10.1007/s11440-026-02951-5)
[fixed card](https://github.com/harifel/MLpFEM/blob/0d17edc9232322758a2a03ef5ceac736d876aa89/data/pred_analysis_realTest_01_analysis_RealTest_Karlsruhe_200kPa.txt)
at nominal radial pressures of 100, 200 and 300 kPa.

For loose Hostun sand use Table 1, $E_{50}^\mathrm{ref}=20000$,
$E_\mathrm{oed}^\mathrm{ref}=16000$ (interpreting $E_s/E_{50}=0.8$),
$E_\mathrm{ur}^\mathrm{ref}=60000$ kPa, $\nu=0.2$, $m=0.65$,
$\phi=34^\circ$, $\psi=0^\circ$. Assume $c=0$, $R_f=0.9$,
$K_0^\mathrm{NC}=1-\sin\phi$, $p_\mathrm{ref}=100$ kPa, no void cutoff,
zero initial shear history and $p_c$ equal to cell pressure.
Recompute cap constants in each variant to satisfy the same constrained inputs.

| Shear flow | Ideal initial slope | Drained $q$ (kPa) | Drained $\varepsilon_v$ (%) | Sealed $q$ (kPa) | Sealed $\Delta u/300$ | Sealed $\Delta u/600$ |
|---|---|---:|---:|---:|---:|---:|
| Signed | Eq. 1 | 491.59 | 1.125 | 110.54 | 0.836 | 0.811 |
| Signed | Exact secant | 474.08 | 1.133 | 96.60 | 0.855 | 0.830 |
| Limited | Eq. 1 | 520.58 | 0.683 | 304.72 | 0.500 | 0.480 |
| Limited | Exact secant | 505.63 | 0.655 | 303.57 | 0.487 | 0.465 |

All samples are at 2% axial compression with a 300 kPa cell except the
last column. With the selected last row, $M=1.23307020$ and
$H_\mathrm{ref}=30019.6728$ kPa. At 0.5%, 1% and 2%, doubling 2048 to
4096 intervals changes $q$ by less than 0.0001 kPa, volume fraction by
less than $2\times10^{-9}$ and pressure ratio by less than $8\times10^{-8}$.

The signed Eq. 1 variant reaches only 151 kPa peak deviator at 300 kPa.
The cap stays inactive on its sealed path. Increasing the initial cap by
50% leaves the 0.836 result unchanged. With limited flow the same change
reduces 0.487 to 0.393. Consolidation history matters, but cannot explain
the signed result. In Figs. 7–8 the 300 kPa path reaches more than 300 kPa
deviator and open circles give approximately $0.45\pm0.03$ near 2%.
The filled symbols use the left stress-ratio scale, open symbols the right
pressure scale and lines the authors' computations. In Figs. 5–6 the dots
instead denote computations. Calibration uses Figs. 5–6 only.

For Fig. 8 put $R=s_1/s_3$ and $r_u=\Delta u/\sigma_c$. Then
$s_3=\sigma_c(1-r_u)$, $q=(R-1)s_3$ and $p'=s_3+q/3$.
Compare Fig. 7 at the same **deviator** on the rising branch. Its horizontal
axis is $p'$ and it has no strain coordinate. Approximate reading errors
are 0.08 in $R$, 0.03 in $r_u$, 0.2 percentage points in strain and 15 kPa
in Fig. 7. All rows below refer to 2% axial strain.

| Cell (kPa) | Source | $R$ | $r_u$ | $q$ (kPa) | $p'$ (kPa) | Fig. 7 measured $p'$ at that measured $q$ (kPa) |
|---:|---|---:|---:|---:|---:|---:|
| 300 | Limited, exact secant | 2.973 | 0.487 | 303.57 | 255.03 | |
| 300 | Fig. 8, experiment | 3.04 | 0.45 | 337 | 277 | 276 |
| 600 | Limited, exact secant | 2.819 | 0.465 | 584.03 | 515.77 | |
| 600 | Fig. 8, experiment | 2.77 | 0.36 | 680 | 611 | 516 or 489 |

The 600 kPa records disagree beyond reading uncertainty. Specimen identity
across figures is unknown. Preserve both observations separately.

The flow choice follows the later documented standard model. The figures
cannot identify the historical code uniquely. See also
[Wehnert (2006), sections 3.4.3–4](https://www.igs.uni-stuttgart.de/dokumente/Mitteilungen/53_Wehnert.pdf#page=68)
on excessive initial contraction in other Hostun specimens. With $\psi=0$,
sealed $\Delta\varepsilon_v=0$ requires $dp\le0$ as cap volume is nonnegative.
On the strength plateau this gives constant pressure. The late decrease
in Fig. 8 is unresolved. Positive peak dilation can instead produce excessive
undrained strength. The modification of [Truty & Obrzud (2015)](https://doi.org/10.1515/sgem-2015-0022)
and small-strain extensions are outside this formulation.

See the [laboratory comparisons](../../tests/test_element_lab/hardening_soil/laboratory/README.md)
for finite water storage, element convergence, measured paths and
comparisons with published calculations.
