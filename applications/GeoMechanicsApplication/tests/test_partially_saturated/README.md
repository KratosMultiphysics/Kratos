# Test Cases for partially saturated flow
## Saturated below phreatic level

**Author:** [Mohamed Nabi](https://github.com/mnabideltares)

**Source files:** [Partially saturated flow](https://github.com/KratosMultiphysics/Kratos/tree/master/applications/GeoMechanicsApplication/tests/test_partially_saturated)

### Case Specification
In this test case, a column of 1 x 5 m soil is considered (set between $`y = -5 \mathrm{m}`$ and $`y = 0 \mathrm{m}`$). A phreatic line is set at the level of $y = -2$ m. The water pore pressure field is then calculated.
The simulation is done on a double stage process, and steady state Pw and U-Pw elements are considered. This test is conducted for various configurations, including

- 2D3N: for Pw and U-Pw small strain elements
- 2D6N: for Pw and U-Pw small strain and U-Pw different order elements.

The pressure distribution along the column is then compared with its analytical result.

### Results

The picture below illustrates the pressure contours resulting from the simulation (as an example the 2D6N for Pw is shown below).

<img src="documentation_data/test_saturated_below_phreatic_level_pw_triangle6n_results.png" alt="Pressure field for case of saturation below phreatic level at stage 2" title="Pressure field at stage 2" width="600">

## Slow dry–filled–dry cycle with van Genuchten retention

[The test](../test_partial_saturation.py) reuses the [1 m by 5 m triangular column](test_saturated_below_phreatic_level_pw_triangle3N/column.mdpa)
with 20 `TransientPwElement2D3N` elements and unit thickness. Only the base has a prescribed
pressure. The sides and top are impermeable. The Python test supplies the head table
before the pressure process starts. Run it from the GeoMechanicsApplication tests folder.

```sh
python -m unittest -v test_partial_saturation.KratosGeoMechanicsPartialSaturation.test_van_genuchten_dry_filled_dry
```

The column equilibrates from $t=-10^6$ s to $t=0$ with the water table at the base
($H=-5$ m). Dry means that every integration point is unsaturated. The imposed level rises
at $10^{-7}$ m/s to $H=1$ m at $6\times10^7$ s, then falls at the same speed to the base
at $1.2\times10^8$ s. A final hold of $10^6$ s lets the column return to equilibrium.
The saturated hydraulic conductivity is $0.1$ m/s. Both ramps follow the same retention
curve without hysteresis.

### Independent reference

[Van Genuchten (1980)](https://doi.org/10.2136/sssaj1980.03615995004400050002x),
Eqs. (2)–(3), (8)–(9) and (21)–(22), gives the Mualem model used by
[VanGenuchtenLaw](../../custom_retention/van_genuchten_law.cpp). With $y$ positive upwards
and $\gamma_w=\rho_w g=10000$ N/m³, the signed pressure head is $-p/\gamma_w$ for
Kratos `WATER_PRESSURE` $p$ in Pa. The paper uses the positive suction magnitude.
Set $x=\max(p,0)/p_b$, with $p_b=\gamma_w/\alpha=20000$ Pa
(`VAN_GENUCHTEN_AIR_ENTRY_PRESSURE`) and $\alpha=0.5$ m⁻¹.
For `VAN_GENUCHTEN_GN` $n=2$, $m=1-1/n=1/2$ and `VAN_GENUCHTEN_GL` $\ell=1/2$,

$$S_e=(1+x^2)^{-1/2},\qquad S=0.2+0.8S_e,\qquad
K_r=\sqrt{S_e}\,(1-xS_e)^2.$$

Volumetric water content is $\theta=\phi S$ for porosity $\phi=0.5$. The inputs
`RESIDUAL_SATURATION` and `SATURATED_SATURATION` are $S_r=0.2$ and $S_s=1$.
The relative permeability floor of $10^{-6}$ stays inactive. For $p\leq0$, all three
quantities equal one.

The [element's gravity term](../../custom_elements/U_Pw_small_strain_element.cpp)
uses the Bishop coefficient $S_e$. In the slow, zero-flux limit, $dp/dy=\gamma_w S_e$.
Integrating from $p(H)=0$ gives $y-H=p/\gamma_w$ below the water table and

$$y-H=\frac{p_b}{2\gamma_w}\left(x\sqrt{1+x^2}+\operatorname{asinh}(x)\right)$$

above it. For example, at $H=-3$ m on either ramp the limiting solution is

| $y$ (m) | $p$ (Pa) | $S_e$ | $S$ | $K_r$ |
| ---: | ---: | ---: | ---: | ---: |
| −1 | 17853.36 | 0.746008 | 0.796806 | 0.096389 |
| −5 | −20000 | 1 | 1 | 1 |

At the dry limit, the top pressure is 35723.01 Pa. Since $S_e\,dy=dp/\gamma_w$,
the integrated water volume is $0.5(0.2\times5+0.8\times35723.01/10000)=1.92892$ m³.
The full column holds 2.5 m³.

### Checks

Each step compares the pressure profile with the limiting solution, allowing 1 mm in
the saturated region and 25 mm in the unsaturated region for the finite ramp rate and
interpolation on 0.5 m layers. The test interpolates the nodal pressure at all 60 Gauss
points to check saturation and relative conductivity independently.

For effectively incompressible grains and water, the storage change is the pore volume
times the change in mean saturation. The test compares this with the integral of the summed
base reactions (positive into the column). Backward Euler uses the end-of-step saturation
derivative, so the cumulative balance error is first order in the step size. The test
limits that error to 0.0065 m³ and checks that halving the time step from 200000 s to
100000 s reduces it by at least 45% while preserving the pressure and saturation histories.
