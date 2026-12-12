# Surface interface element tests with 3 + 3, 4 + 4, 6 + 6 and 8 + 8 nodes

This folder contains integration tests for the surface interface elements with Neumann and Dirichlet boundary conditions. 

## Setup
For these specific test cases, three non-connected surface interface elements with different orientations are used. These interfaces are embedded in triangular and quadrilateral meshes with node configurations of 3 + 3, 4 + 4, 6 + 6, and 8 + 8 nodes, as illustrated in the schematic below. Note that the node pairs are co-located—i.e., they occupy the same spatial positions. The single-stage tests utilize all three elements, whereas the multi-stage tests are limited to the horizontally aligned element only.

![Schematic](Schematic.svg)

Two types of test cases—Dirichlet_single_stage and Neumann_single_stage—are performed in a single stage and consist of a single time step. In the Neumann test cases, a normal and shear traction is applied to one side of the interface, while the other side is fixed. In the Dirichlet test cases, a prescribed displacement is applied to one side of the interface, with the opposite side similarly constrained.

Additional test cases—Dirichlet_multi_stage and Neumann_multi_stage—involve two stages, with two time steps per stage.

All interfaces are modeled using a linear elastic material law. A subset of the tests are done with a linear elastic user defined dll (UMAT) to validate that workflow.

## Assertions
Each test checks the displacements, relative displacements and tractions against the linear elastic law

$$\Delta \tau = C \Delta u$$,

where $\Delta \tau$ is the traction increment, $C$ is the constitutive tensor, $\Delta u$ is the relative displacement between the two sides of the interfaces.

For the linear faces, a uniform traction produces the same uniform displacement as in the Dirichlet tests.

### Quadratic Neumann cases

The [face condition](../../custom_conditions/U_Pw_face_load_condition.cpp) distributes a uniform
traction $t$ according to the normalized shape function integrals $f_i = \int_A N_i\,dA/A$.
The [interface](../../custom_elements/lumped_integration_scheme.cpp) evaluates stiffness at each
node pair using [diagonal scaling](../../../../kratos/geometries/geometry.h).
Its weights are $w_i = d_i/\sum_j d_j$, where $d_i$ is the quadrature average of $N_i^2$.

| Face | Node | $f_i$ | $d_i$ | $w_i$ | $f_i/w_i$ |
| --- | --- | --- | --- | --- | --- |
| Triangle 6 | Corner | 0 | 7/450 | 7/213 | 0 |
| Triangle 6 | Midside | 1/3 | 32/225 | 64/213 | 71/64 |
| Quadrilateral 8 | Corner | −1/12 | 1/30 | 3/76 | −19/9 |
| Quadrilateral 8 | Midside | 1/3 | 8/45 | 16/76 | 19/12 |

For the triangle, evaluate $N_i^2$ with the [four-point rule](../../../../kratos/integration/triangle_gauss_legendre_integration_points.h)
using barycentric shape functions $L_i(2L_i-1)$ and $4L_iL_j$. The quadrilateral uses
the $4\times4$ Gauss rule. Both rules follow the integration order used for diagonal scaling.

Balancing nodal forces gives $A w_i C \Delta u_i = A f_i t$ in the local frame.
Each node pair therefore carries traction $(f_i/w_i)t$. The weighted average recovers $t$.
Each triangle has its own local shear axes, with the first axis along its first edge.
The single-stage loads are negative. The quadratic multi-stage tables prescribe positive
normal and shear loads of $(666,1334)$ and $(1332,3000)$ at the ends of the two stages.
