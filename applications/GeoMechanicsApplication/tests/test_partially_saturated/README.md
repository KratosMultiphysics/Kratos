# Test Cases for partially saturated flow
## Saturated below phreatic level

**Author:** [Mohamed Nabi](https://github.com/mnabideltares)

**Source files:** [Partially saturated flow](https://github.com/KratosMultiphysics/Kratos/tree/master/applications/GeoMechanicsApplication/tests/test_partially_saturated)

### Case Specification
In this test case, a column of 1 x 5 m soil is considered (set between $`y = -5 \mathrm{m}`$ and $`y = 0 \mathrm{m}`$). A phreatic line is set at the level of $y = -2$ m. The water pore pressure field is then calculated.
The two-stage analysis covers Pw and U-Pw elements. The triangular meshes use the following configurations.

- 2D3N: for Pw and U-Pw small strain elements
- 2D6N: for Pw and U-Pw small strain and U-Pw different order elements.

The pressure distribution along the column is then compared with its analytical result.

### Triangular mesh results

The picture below illustrates the pressure contours resulting from the simulation (as an example the 2D6N for Pw is shown below).

<img src="documentation_data/test_saturated_below_phreatic_level_pw_triangle6n_results.png" alt="Pressure field for case of saturation below phreatic level at stage 2" title="Pressure field at stage 2" width="600">

### Quadrilateral meshes

[The quadrilateral tests](../test_partial_saturation.py) build a column of ten
1 m by 0.5 m elements in memory. The phreatic line coincides with an element
boundary. The tests reuse the 3-node triangle solver settings for each field
formulation and the [shared material properties](Common).

| Element family | Nodes per quadrilateral | Pressure interpolation |
| --- | --- | --- |
| `TransientPwElement` | 4, 8, 9 | All nodes |
| `UPwSmallStrainElement` | 4, 8, 9 | All nodes |
| `SmallStrainUPwDiffOrderElement` | 8, 9 | Four corner nodes |

Stage 1 initializes the pressure field. Stage 2 solves for the interior water
pressures with the bottom pressure fixed at −30,000 Pa and the top pressure
fixed at the tension cut-off $p_t$. The U-Pw cases fix all displacements to
isolate the flow response.

#### Analytical checks

The active test uses $p_t = 0.001$ Pa to keep the integration points above
the phreatic line on the unsaturated side of the discontinuity in
`SaturatedBelowPhreaticLevelLaw`. Relative permeability is 1 below the
line and $k_r = 0.001$ above it. With $y$ in metres, the resistance from
the bottom to elevation $y$, scaled by the saturated permeability, is

$$
R(y) = \min(y,-2) + 5 + \frac{\max(y+2,0)}{k_r}.
$$

The test compares every final nodal pressure against the hydrostatic
pressure plus the imposed suction distributed in proportion to resistance,

$$
p(y) = \min(10{,}000(y+2),0) + p_t \frac{R(y)}{R(0)}.
$$

For a unit cross section, the sum of the water pressure reactions at the top
should equal $-(k/\mu) p_t / R(0)$, approximately $-5.78 \times 10^{-9}$,
where $k$ is the vertical permeability and $\mu$ is the dynamic viscosity.

#### Zero cut-off regression

With $p_t = 0$, the expected pressure above the phreatic line and the net
top flow are both zero. Some quadrilaterals develop spurious pressures
and flow in this case. The zero cut-off test is skipped as requested in
[#12932](https://github.com/KratosMultiphysics/Kratos/issues/12932).

To reproduce the failure, temporarily remove the skip decorator from
`test_saturated_below_phreatic_level_quadrilaterals_zero_cut_off` and run
the quadrilateral cases from the GeoMechanicsApplication `tests` directory.

```sh
python -m unittest test_partial_saturation -k quadrilaterals
```
