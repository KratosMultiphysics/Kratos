# XFEM feasibility for a U-Pw triangle

`UPwSmallStrainElement2D3N` cannot represent a displacement jump inside the triangle.
Kratos can split the triangle for integration, but the element has no equations for the jump.
For a discontinuity that follows the mesh, the [U-Pw interface elements](README.md#u-pw-interface-elements)
already provide two sides with separate nodes.

## What can be reused?

At [be47b50877](https://github.com/KratosMultiphysics/Kratos/tree/be47b50877efbe5199cb59a403c833f2a78570b9/applications)
Kratos has no standalone XFEM application. The two [core variables labeled XFEM](../../../kratos/sources/variables.cpp),
`CRACK_OPENING` and `CRACK_TRANSLATION`, are scalars. Adding them to the nodes leaves this element's equations unchanged.

* **Displacement enrichment.** [Moës, Dolbow and Belytschko (1999)](https://scholars.duke.edu/publication/1663651),
  §3.1, Eqs. (15)–(20), add $N_j H \mathbf{b}_j$ at each node whose support is split away from the tips.
  Here $N_j$ is the nodal shape function and $H$ is +1 on the positive side and −1 on the other.
  The jump away from the tips is $\mathbf{u}^+ - \mathbf{u}^- = 2\sum_j N_j\mathbf{b}_j$.
  Each $\mathbf{b}_j$ adds two displacement unknowns in 2D. If all three supports are split and
  contain no tip, keeping pressure continuous would give 9 + 6 = 15 DOFs on the triangle.
  A node whose support contains a tip instead gets four vector coefficients (eight scalars)
  per tip for the square-root functions in Eq. (16).
* **First mismatch.** [UPwBaseElement](U_Pw_base_element.cpp) uses the same
  [DOF list](../custom_utilities/dof_utilities.hpp) for `GetDofList` and `EquationIdVector`.
  It orders `DISPLACEMENT_X` and `DISPLACEMENT_Y` by node, then the three `WATER_PRESSURE` values.
  `GetNumberOfDOF` fixes the local system at 9 × 9. [CalculateAll](U_Pw_small_strain_element.cpp)
  uses the parent geometry's shape functions and gradients for both fields, with no internal jump mode.
* **Split integration.** Section 3.3, Eq. (26) and Fig. 10 divide the integration domain along the crack.
  The subtriangles introduce no DOFs. Core's [Triangle2D3ModifiedShapeFunctions](../../../kratos/modified_shape_functions/triangle_2d_3_modified_shape_functions.cpp)
  supplies weights, shapes and gradients on each side of a straight cut given by nodal signed distances.
* **Pressure enrichment.** The 2D [EnrichmentUtilities](../../../kratos/utilities/enrichment_utilities.h)
  routine `CalculateEnrichedShapeFuncions` computes scalar modes for a gradient jump and a value jump.
  It does not assign nodal equations. In [TwoFluidNavierStokes](../../FluidDynamicsApplication/custom_elements/two_fluid_navier_stokes.cpp),
  `ComputeSplitting` uses `GI_GAUSS_2` on both sides of the `DISTANCE` zero contour and retains
  the opposite-side nodes' shape functions for enrichment. Without surface tension,
  `CondenseEnrichmentWithContinuity` penalizes the pressure jump and eliminates three local
  pressure amplitudes for the cut below. The global fields are `VELOCITY` and `PRESSURE`.
  The soil element would still need a displacement jump and a hydraulic condition on the crack.

## One triangle and an uncut control

This example needs a Kratos Python build with GeoMechanicsApplication. It queries the element's
DOFs and quadrature before material initialization. The example samples the sign function at the
returned points independently of the element's assembly.

```python
import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication

for height in (1.5, 0.5):
    model = KM.Model()
    part = model.CreateModelPart("Soil")
    for variable in (KM.DISPLACEMENT, KM.WATER_PRESSURE, KM.DISTANCE,
                     KM.CRACK_OPENING, KM.CRACK_TRANSLATION):
        part.AddNodalSolutionStepVariable(variable)

    for i, (x, y) in enumerate(((0, 0), (1, 0), (0, 1)), start=1):
        node = part.CreateNewNode(i, x, y, 0.0)
        node.SetSolutionStepValue(KM.DISTANCE, y - height)
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.WATER_PRESSURE,
                         KM.CRACK_OPENING, KM.CRACK_TRANSLATION):
            node.AddDof(variable)

    properties = part.CreateNewProperties(1)
    element = part.CreateNewElement(
        "UPwSmallStrainElement2D3N", 1, [1, 2, 3], properties)
    dofs = element.GetDofList(part.ProcessInfo)
    points = element.GetIntegrationPoints()
    signed_area = sum(1 if p[1] > height else -1 for p in points) / 6
    names = [d.GetVariable().Name() for d in dofs]
    print(height, names, len(points), signed_area)
```

Both cases return the nine U-Pw DOFs and three points, each with [weight 1/6 m²](../../../kratos/integration/triangle_gauss_legendre_integration_points.h).
Coordinates, signed distance $d=y-h$ and displacements are in metres. At $h=0.5$ m the upper
triangle has legs of 0.5 m, so its area is 1/8 m². The remaining area is 3/8 m². Since $H=+1$
above the line and $-1$ below, its integral is the upper area minus the lower area.

| Height | Exact $\int H\,dA$ | Parent rule | Split rule |
| --- | --- | --- | --- |
| 1.5 m, uncut | −1/2 m² | −1/2 m² | No split needed |
| 0.5 m, cut | −1/4 m² | −1/6 m² | −1/4 m² |

For the cut, pass the triangle geometry and distances (−0.5, −0.5, 0.5) to `Triangle2D3ModifiedShapeFunctions`.
Summing the weights from `ComputePositiveSideShapeFunctionsAndGradientsValues` and its negative-side
counterpart separately with `GI_GAUSS_2` gives 1/8 m² at three points above and 3/8 m² at six below.
The [ModifiedShapeFunctionsTriangle2D3Horizontal test](../../../kratos/tests/cpp_tests/modified_shape_functions/test_triangle_2d_3_modified_shape_functions.cpp)
checks the same areas using one point per subtriangle.

## Soil and water pressure

The paper assumes small-strain linear elasticity and traction-free faces (§2, Eqs. (1)–(4)).
The displacement jump and split integration apply to a through-cut. The elastic tip fields require
separate validation in plastic soil. Closed or pressurized faces need a contact or traction law.
The paper has no water equation. A hydraulic model must specify whether pressure is continuous
or may jump and how normal flux crosses the faces.

To reproduce the assembly check on the same triangle, use the saturated plane-strain properties from
[CreatePropertiesForUPwSmallStrainElementTest](../tests/cpp_tests/custom_elements/test_u_pw_small_strain_element.cpp)
with `BIOT_COEFFICIENT` set to 1 and `BULK_MODULUS_FLUID` to 2 × 10⁹ Pa. Set all nodal
`WATER_PRESSURE` values to −10,000 Pa and leave displacements, rates, body acceleration and initial
effective stress at zero. For each distance field, call `Initialize`, `CalculateLocalSystem` and
`CalculateOnIntegrationPoints` for `TOTAL_STRESS_VECTOR`.

Changing only the distances left the matrix and residual unchanged. Each total normal stress was −10,000 Pa at all
three points, consistent with unit Biot and Bishop coefficients in
$\boldsymbol{\sigma}=\boldsymbol{\sigma}' + \alpha\chi p_w\mathbf{I}$ and the
[pressure convention](../custom_retention/README.md#sign-convention-for-fluid-pressure)
(compression negative, suction positive).

## History transfer

`UPwBaseElement::Initialize` allocates constitutive and retention laws, stress
and finalized state by integration point. Restart saves these arrays with the integration method.
The C++ `SetValuesOnIntegrationPoints` for `CAUCHY_STRESS_VECTOR` accepted three vectors and rejected
nine. A moving cut would need to initialize or transfer history on each side as point locations
change, even if the point count stays the same. Copying by index could mix the two sides.
