# Columns of different order U-Pw elements

This is a family of small regression tests for the pore water pressure field of "diff order" elements, i.e. elements whose pore water pressure is interpolated with polynomials of one order less than the displacements:
- SmallStrainUPwDiffOrderElement2D6N (quadratic displacement, linear pressure)
- SmallStrainUPwDiffOrderElement2D10N (cubic displacement, quadratic pressure)
- SmallStrainUPwDiffOrderElement2D15N (quartic displacement, cubic pressure)

For the 10-noded and 15-noded triangles, the pore water pressure degrees of freedom are located at a subset of the element nodes (see the [element documentation](../../custom_elements/README.md)). The pressures at the remaining nodes are interpolated for output.

## Setup
- Geometry: a column of 1.0 [m] wide and 2.0 [m] high, consisting of two unit squares. Each square is divided into four triangles that meet at its centre, so the elements share edges in opposite directions.
- Constraints:
    - The bottom nodes are fixed in X and Y direction, and the nodes on the sides are fixed in X direction.
    - The water pressure at the top nodes is fixed at 0.0.
- Material: a linear elastic material (`GeoLinearElasticPlaneStrain2DLaw`), fully saturated (`SaturatedLaw`), with a porosity and a Biot coefficient of zero. As a result, the storage and coupling terms vanish and a single time step results in the steady-state water pressure.
- Loads: a VOLUME_ACCELERATION of -9.81 [m/s^2] in Y direction is applied to the entire column. For the non-linear pressure cases, the test replaces this load by a depth-dependent VOLUME_ACCELERATION, using the `AssignVectorVariableProcess`.

## Assertions
Since the sides and the bottom are impermeable and the water pressure at the top is zero, the steady-state water pressure satisfies $\nabla p = -\rho_w \mathbf{g}$, so $p(y) = \rho_w \int_y^H g_y(s) \, ds$, with $\rho_w = 1.0$ and $H = 2.0$. The water pressure is checked at every node of the column, including the interpolated values at nodes without pressure degrees of freedom:

| Gravity $g_y(y)$       | Water pressure | Reproduced exactly by | Not reproduced by |
|------------------------|----------------|-----------------------|-------------------|
| $-9.81$                | linear         | 2D6N, 2D10N, 2D15N    | -                 |
| $-9.81 (1 + 0.5 y)$    | quadratic      | 2D10N, 2D15N          | 2D6N              |
| $-9.81 (1 + 0.25 y^2)$ | cubic          | 2D15N                 | 2D10N             |

The "not reproduced" cases assert a clear deviation from the exact pressure, which shows that the other checks are sensitive to the order of the pressure field.