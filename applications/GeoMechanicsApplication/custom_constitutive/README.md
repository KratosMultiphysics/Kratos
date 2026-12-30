# Constitutive laws

## 1. Linear Elastic material model

### 1.1 Incremental linear elastic interface law

This constitutive law for an interface element linearly relates increments of tractions $`\Delta \tau`$ to increments of relative displacement $`\Delta \Delta u`$.
Relative displacement for interface element is the differential motion between the two sides of the interface. As a
consequence the relative displacement has unit of length $`[\mathrm{L}]`$ and the stiffness has unit of force over cubic length $`[\mathrm{F/L^3}]`$.
Currently, this law is implemented for 2D and 3D cases. The constitutive matrix is

```math
    K = \begin{bmatrix} k_n \quad 0 \quad 0 \\ 0 \quad k_t \quad 0 \\ 0 \quad 0 \quad k_s \end{bmatrix}
```
where $`k_n`$ is normal, $`k_t`$ and $`k_s`$ are tangential components. The current implementation uses $`k_s=k_t`$.  

### 1.1.1 Relative displacement and traction
In 2D plane strain $`y`$ is the opening/closing direction of the interface, while differential motion in the tangential direction
gives shear. Similar to the continuum, the normal behavior is placed first in the relative displacement and traction vectors. The shear behavior
follows after the normal motion or traction in these vectors.

```math
    \Delta u = \begin{bmatrix} \Delta u_y \\ \Delta u_x \end{bmatrix}
```
```math
    \tau = \begin{bmatrix} \tau_{yy} \\ \tau_{xy} \end{bmatrix}
```

Where:
* $`\Delta u_y`$: Relative displacement in the $y$-direction (normal to the interface).
* $`\Delta u_x`$: Relative displacement in the $x$-direction (tangential to the interface).
* $`\tau_{yy}`$: Traction in the $y$-direction (normal to the interface).
* $`\tau_{xy}`$: Shear traction in the $x$-direction (tangential to the interface).

### 1.1.2 2D Elastic constitutive tensor

The elastic behavior of the interface is characterized by the 2D elastic constitutive tensor $`C`$, which relates the traction and relative displacement vectors. The constitutive tensor in 2D is expressed as:
```math
    C = \begin{bmatrix} C_{yy} & 0     \\
                         0     & C_{xy} \end{bmatrix}
```

Where:
* $`C`$: Represents the 2D elastic constitutive tensor.
* $`C_{yy}`$: Represents the `INTERFACE_NORMAL_STIFFNESS`, which characterizes the stiffness in the normal direction.
* $`C_{xy}`$: Represents the `INTERFACE_SHEAR_STIFFNESS`, which characterizes the stiffness in the tangential direction.

Both stiffness values have dimension $\mathrm{F/L^3}$.

### 1.1.3 Incremental relation

The relation between the traction and the relative displacement for a given time increment is given by the following incremental equation:

```math
    \tau_{t + \Delta t} = \tau_t + C \cdot \Delta \Delta u
```

Where:
* $`\tau_{t + \Delta t}`$: The traction at the updated time $t + \Delta t$.
* $`\tau_t`$: The traction at the current time $`t`$.
* $`C`$: The elastic constitutive tensor.
* $`\Delta \Delta u`$: The incremental relative displacement vector.

### 1.2 Stress-dependent Young's modulus formulation

The linear elastic law has an option with a stress-dependent Young's modulus. To activate this option, `GEO_YOUNGS_MODULUS_FORMULATION` shall be added to material properties. A constant and a stress dependent formulation according to Schanz & Vermeer [[1]](#1) are implemented and the keyword can have only two values:  `CONSTANT` and `SCHANZ_VERMEER`. This feature is implemented using `std::variant` that combines the flexibility of Strategy with the performance of stack allocation. It avoids both deep inheritance trees and virtual calls during simulation. Another benefit is an easy extension with other formulations.

#### 1.2.1 Purpose

Compared to the standard incremental linear elastic law, this law updates Young's modulus at each increment using
an $E(\sigma')$-type expression. This allows stiffer behavior at higher confinement while keeping a simple elastic incremental formulation.

#### 1.2.2 Required inputs

Required material parameters:

- `GEO_YOUNGS_MODULUS_FORMULATION` with "SCHANZ_VERMEER" value
- `YOUNG_MODULUS`: reference Young's modulus $E^{ref}$
- `POISSON_RATIO`: Poisson's ratio <!--(used if no unloading-reloading Poisson is supplied)-->
- `GEO_PRESSURE_REFERENCE`: reference pressure $p_{ref}$
- `GEO_STRESS_DEPENDENCY_EXPONENT`: stiffness exponent $m$
- `GEO_COHESION` and `GEO_FRICTION_ANGLE`: used to compute the stress shift term. Zero cohesion is allowed, negative is not
- `GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS`: negative (compression is negative) upper limit $\sigma_{3,max}'$ for the minor principal stress used in the formula, see section 1.2.3  
<!--
Optional material parameters:

- `POISSON_UNLOADING_RELOADING`: unloading-reloading Poisson's ratio $\nu_{ur}$ (if present, this is used)
-->

#### 1.2.3 Stress-dependent modulus

The Young's modulus used in the elastic tensor is computed as:

```math
E = E^{ref} \left(\frac{s - \min(\sigma_3', \sigma_{3,max}')}{s + p_{ref}}\right)^m
```

with:

- $\sigma_3'$: minor principal effective stress from the finalized stress state (compression negative)
- $\sigma_{3,max}'$: `GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS`, a negative value
- $p_{ref}$: reference pressure (`GEO_PRESSURE_REFERENCE`)
- $m$: stiffness exponent (`GEO_STRESS_DEPENDENCY_EXPONENT`)
- $s$: stress shift term

The shift term is:

```math
s = c \cot(\phi)
```

where $c$ is `GEO_COHESION` and $\phi$ is `GEO_FRICTION_ANGLE`.

The limit $\sigma_{3,max}'$ regularizes the stiffness near the tensile apex. When the tension cut-off is disabled, a return to the apex gives $\sigma_1' = \sigma_2' = \sigma_3' = s$, so without the limit the base would be zero and the stiffness undefined. Since $\sigma_{3,max}' < 0$, the numerator is always positive, also for zero cohesion ($s = 0$). Stresses that are more compressive than $\sigma_{3,max}'$ are not affected. Choose a small magnitude, compared to $p_{ref}$, to keep the stiffness at the apex small.


## 2. Mohr-Coulomb with tension cutoff

### 2.1 Introduction

The Mohr-Coulomb failure criterion is defined as,
```math
    F_{MC}(\sigma) = \tau + \sigma \sin⁡{\phi} - c \cos⁡{\phi} = 0
```

where,
```math
    \sigma = \frac{\sigma_1 + \sigma_3}{2}
```
```math
    \tau = \frac{\sigma_1 - \sigma_3}{2}
```

Then the Mohr-Coulomb failure criterion can be written in the following form.
```math
    F_{MC}(\sigma) = \frac{\sigma_1 - \sigma_3}{2} + \frac{\sigma_1 + \sigma_3}{2} \sin⁡{\phi} - c \cos⁡{\phi} = 0
```

where:

- $`\sigma_1`$ = maximum principal stress component
- $`\sigma_3`$ = minimum principal stress component
- $`c`$ = cohesion
- $`\phi`$ = Internal friction angle.

This criterion represents a linear envelope in the Mohr stress space, approximating the shear strength of a material under different stress states. For $`F_{MC} \le 0`$ we have elastic behavior, while $`F_{MC} \gt 0`$ corresponds to plastic behavior.


Since the Mohr-Coulomb criterion primarily accounts for shear failure, it does not limit tensile stresses. In geomechanical applications, materials such as rocks and soils have a limited tensile strength . Therefore, the Mohr-Coulomb model in the geomechanics application supports an optional tension cutoff, which is imposed as:

```math
    F_{tc}(\sigma) = \sigma_1 - t_c = 0
```

where $`t_c`$ is the tensile strength. If $`\sigma_1`$ exceeds $`t_c`$, failure occurs regardless of the shear strength condition.

The combination of these two, yields to the following figure:

<img src="documentation_data/mohr-coulomb-with-tension-cutoff-zones.svg" alt="Mohr-Coulomb with tension cutoff" title="Mohr-Coulomb with tension cutoff" width="800">

If the tension cutoff is not active, the figure can be simplified. In that case, the corner return coincides with the apex, resulting in the regular failure zone and the adjacent apex return zone, bound by the $\frac{\partial G_{MC}}{\partial \sigma}$ line and the horizontal $\sigma$ axis.


### 2.2 Implementation Mohr-Coulomb with tension cutoff

To incorporate the Mohr-Coulomb model with tension cutoff in numerical simulations, the following steps are followed:

1. Calculate the trial stress by: 

```math
    \boldsymbol{\sigma}^{trial} = \boldsymbol{\sigma}^0 + \boldsymbol{\mathrm{C}} \Delta \boldsymbol{\epsilon}
```

2. Extract the principal stresses $`\sigma_1 \ge \sigma_2 \ge \sigma_3`$ for the calculated trial stress, and calculate the rotation matrix.

3. Calculate the values of $`F_{MC}`$ and $`F_{tc}`$ for the calculated principal stresses.

4. Evaluate the condition and mapping  
        4.1. If the trial stress falls in the elastic zone, it stays unchanged. No mapping is applied.  
        4.2. If the trial stress falls in the (tensile) apex return zone. The trial stress then needs to be mapped back to the apex.  
        4.3. If the trial stress falls in the tension cutoff zone. The trial stress then needs to be mapped back to the tension cutoff yield surface (optional).  
        4.4. If it falls in the tensile corner return zone, then it needs to be mapped to the corner point (optional).  
        4.5. In the case of regular failure zone, then it is mapped back to the Mohr-Coulomb yield surface along the normal direction of flow function. The flow function is defined by  
```math
    G_{MC}(\sigma) = \frac{\sigma_1 - \sigma_3}{2} + \frac{\sigma_1 + \sigma_3}{2} \sin⁡{\psi}
```
  where $`\psi`$ is the dilatancy angle.

5. If after mapping, the condition $`\sigma_1 \ge \sigma_2 \ge \sigma_3`$ is not valid, average the principal stresses of stage 2 and the direction of the mapping and map the principal stresses again.

- If $`\sigma_1 \le \sigma_2`$ set:
```math
       \sigma_1 = \sigma_2 = \frac{\sigma_1 + \sigma_2}{2}
```
```math
       \frac{\partial G}{\partial \sigma_1} = \frac{\partial G}{\partial \sigma_2} = \frac{1}{2} \left( \frac{\partial G}{\partial \sigma_1} + \frac{\partial G}{\partial \sigma_2} \right)
```

- If $`\sigma_2 \le \sigma_3`$ set:
```math
       \sigma_3 = \sigma_2 = \frac{\sigma_3 + \sigma_2}{2}
```
```math
       \frac{\partial G}{\partial \sigma_3} = \frac{\partial G}{\partial \sigma_2} = \frac{1}{2} \left( \frac{\partial G}{\partial \sigma_3} + \frac{\partial G}{\partial \sigma_2} \right)
```
This mapping is based on a new Mohr-Coulomb diagram with modified zones, based on the averaged of the derivatives of flow functions $`\frac{\partial G}{\partial \boldsymbol{\sigma}}`$.

6. Rotate the mapped stress tensor back, by applying the rotation matrix.
```math
   \boldsymbol{\sigma} = \boldsymbol{R \sigma_p R^{-1}}
```

### Detailed formulations
We define the Coulomb yield surface $`F_{MC}`$ and the tension cut off yield surface $`F_{tc}`$ based on $`(\sigma,\tau)`$ coordinates. as:

```math
    F_{MC} = \tau + \sigma \sin{\phi} - c \cos{\phi} = 0
```
```math
    F_{tc} = \sigma +\tau - t_c = 0
```

Where
```math
    \sigma = \frac{\sigma_1 + \sigma_3}{2}
```
```math
    \tau = \frac{\sigma_1 - \sigma_3}{2}
```

#### Elastic zone
This condition occurs when $`F_{MC} \le 0`$ and $`F_{tc} \le 0`$. Here, the stress state does not violate the Mohr-Coulomb yield surface, nor the tension cutoff. The stress vector stays unchanged and there is no need for return mapping.


#### Tensile apex return zone

First need to find whether there is an intersection between the Mohr-Coulomb yield surface and the tension cutoff yield surface at the region of $`\tau \ge 0`$.

Find the root of $`F_{MC}`$ (apex).
```math
    \sigma_{MC} = \frac{c}{\tan{\phi}}
```

If $`t_c < \sigma_{MC}`$ we find a line perpendicular to the tension cutoff yield surface passing through the apex point. The equation for the tension cutoff yield surface is:
```math
    \tau = - \sigma + t_c
```

Then the perpendicular line passing from the apex point is:
```math
    \tau - \sigma + t_c = 0
```
Any trial stress which falls below this line then belongs to this region. It is namely:
```math
    \tau^{trial} - \sigma^{trial} + t_c < 0
```
If a point falls in this zone, it will be mapped back to the root point of the tension cutoff yield surface, namely to point $`\sigma = t_c`$ and $`\tau = 0`$. Then update the principal stresses based on the mapped values.
```math
    \sigma_1 = \sigma + \tau
```
```math
    \sigma_3 = \sigma - \tau
```
The second principal stress remains unaltered.
They are the corrected principal stresses. They need to be rotated back to the element axes system. We need to use the rotation matrix.
```math
   \boldsymbol{\sigma} = \boldsymbol{R \sigma_p R^{-1}}
```

The rotation matrix is orthogonal
```math
    \boldsymbol{R^T} = \boldsymbol{R^{-1}} \Rightarrow \boldsymbol{\sigma} = \boldsymbol{R \sigma_p R^T}
```

Where
```math
    \boldsymbol{\sigma_p} =
    \begin{bmatrix}
    \sigma_1 & 0 & 0 \\
    0 & \sigma_2 & 0 \\
    0 & 0 & \sigma_3
    \end{bmatrix}
```

The rotation matrix is derived from the eigenvectors of the Cauchy stresses. Having three eigenvectors related to the principal stresses
```math
    \begin{bmatrix} v_1 & v_2 & v_3 \end{bmatrix}
```

Normalizing the vectors, it results in rotation matrix
```math
    \boldsymbol{R} = \begin{bmatrix} \frac{v_1}{\lVert v_1 \rVert} & \frac{v_2}{\lVert v_2 \rVert} & \frac{v_3}{\lVert v_3 \rVert} \end{bmatrix}
```

#### Tension cutoff return zone

We need to find the shear at the intersection point. Setting  $`\sigma_1 = t_c`$ in the yield function (if $`t_c < \sigma_{MC}`$):
```math
    -\sigma + t + \sigma \sin{\phi} - c \cos{\phi} = 0
```

Then 
```math
    \tau_{corner} = \frac{c \cos⁡{\phi} - t_c \sin{\phi}⁡}{1-\sin{\phi}}
```
```math
    \sigma_{corner} = \frac{t_c - c \cos⁡{\phi}}{1 - \sin⁡{ϕ}}
```

Perpendicular to the tension cutoff yield surface, passing through the corner point is:
```math
    \tau - \tau_{corner} = \sigma - \sigma_{corner}
```

Then the condition is:
```math
    \left(\tau^{trial} - \tau_{corner}) - (\sigma^{trial} - \sigma_{corner} \right) < 0
```

Each trial stress which is outside the tensile-apex zone and follows this condition, needs to map back to the tension cutoff yield surface. It means:
```math
    \sigma + \tau = t_c
```

We move perpendicular to the tension cutoff yield surface by using the derivative of the flow function related to the tension cutoff surface.
```math
    \dot{\lambda} = -\frac{\sigma + \tau - t_c}{C_{xx} \frac{\partial G_{tc}}{\partial \sigma} + C_{yy} \frac{\partial G_{tc}}{\partial \tau}}
```
```math
    \frac{\partial G_{tc}}{\partial \boldsymbol{\sigma}} = 
    \begin{bmatrix} 1 \\
    1
    \end{bmatrix}
```

```math
    \sigma^{map} = \sigma^{trial} + \dot{\lambda} C \frac{\partial G_{tc}}{\partial \sigma}
```

Where $`G_{tc}`$ is the flow function related to tension cutoff surface in $`(\sigma, \tau)`$ coordinates. These formulations can be rewritten in the framework of principal stresses as follows.  

```math
    \dot{\lambda} = -\frac{\sigma_1 - t_c}{C_{xx} \frac{\partial G_{tc}}{\partial \sigma_1} + C_{xy} \frac{\partial G_{tc}}{\partial \sigma_2}}
```
```math
    \frac{\partial G_{tc}}{\partial \boldsymbol{\sigma}} = 
    \begin{bmatrix} 1 \\
                    0 \\
                    0
    \end{bmatrix}
```

```math
    \sigma^{map} = \sigma^{trial} + \dot{\lambda} C \frac{\partial G_{tc}}{\partial \sigma}
```

Then update the principal stresses based on the mapped values. The updated principal stresses need to be rotated back to the element axes system.


#### Tensile corner return zone

This zone is located under the line which is perpendicular to the flow function and passes through the intersection point of Mohr-Coulomb yield surface and tension cutoff yield surface. 

First we find the intersection point. The intersection point relates to the point of intersection between the tension cutoff yield surface and the Mohr-Coulomb yield surface. 

- The tension cutoff yield surface intersects the Mohr-Coulomb yield surface:
In this case of intersecting the shear stress can be found like the previous region:
```math
    \tau_{corner} = \frac{c \cos{\phi} - t_c \sin{\phi}}{1 - \sin{\phi}}
```

And the normal stress can be found by
```math
    \sigma_{corner} = \frac{t_c - c \cos{\phi}}{1 - \sin{\phi}}
```

- The tension cutoff is located outside the Mohr-Coulomb yield surface and thus inactive:
Then this point is equal to the root, which was derived in the previous section:
```math
    \tau_{corner} = 0
```
```math
    \sigma_{corner} = \frac{C}{\tan{\phi}}
```

- Flow function:
The flow function is:
```math
    G_{MC}(\boldsymbol{\sigma}) = \tau + \sigma \sin{\psi} = 0
```
```math
    \tau =- \sigma \sin{\psi}
```

The slope of this line is $`-\sin⁡{\psi}`$. The slope of a perpendicular line is then
```math
    m = \frac{1}{\sin{\psi}}
```

If we consider a line as $`\tau = m \sigma + B`$, and substituting the intersection point
```math
    \tau_{corner} =m \sigma_{corner} + B
```
```math
    B = \tau_{corner} -m \sigma_{corner}
```

Then
```math
    g = (\tau - \tau_{corner}) - \frac{1}{\sin{\psi}} (\sigma - \sigma_{corner}) = 0
```

This zone is defined in the region below this function and above the tension cutoff zone (above the shear at intersection).
```math
    g \ge 0 \qquad , \qquad \tau_{trial} > \tau_{corner}
```

Then
```math
    \tau^{map} = \tau_{corner}
```
```math
    \sigma^{map} = \sigma_{corner}
```

Then update the principal stresses based on the mapped values. They updated principal stresses need to be rotated back to the element axes system. We need to use the rotation matrix, similar as done above for other zones. 


#### Regular failure zone
This zone is associated with the region above the Mohr-Coulomb yield surface and above the function g derived in the previous section.
```math
    F_{MC} > 0 \qquad , \qquad g < 0
```

We use the derivative of the flow function to define the direction and find the return point on the yield surface.
```math
    \frac{\partial G_{MC}}{\partial \boldsymbol{\sigma}} = 
    \begin{bmatrix}
    \sin{\psi} \\
    1
    \end{bmatrix}
```

Then a parametrized line can be defined by:
```math
    \boldsymbol{\sigma} = \boldsymbol{\sigma}^{trial} + \dot{\lambda} C \frac{\partial G_{MC}}{\partial \boldsymbol{\sigma}}
```

At yield function,
```math
    F_{MC} = \tau + \sigma \sin{\phi} - c \cos⁡{\phi} = 0
```
```math
    \sigma \sin{\phi} + \tau = c \cos{\phi}
```

Solving this 3 equations:
```math
    \dot{\lambda} = - \frac{\tau^{trial} + \sigma^{trial} \sin{\phi} - c \cos{\phi}}{C_{xx} \frac{\partial G_{MC}}{\partial \sigma} \sin(\phi) + C_{yy} \frac{\partial G_{MC}}{\partial \tau}}
```

Or in the framework of principal stresses:
```math
    \frac{\partial G_{MC}}{\partial \boldsymbol{\sigma}} = 
    \begin{bmatrix}
    \frac{1}{2} (\sin{\psi} + 1) \\
    0                            \\
    \frac{1}{2} (\sin{\psi} - 1)
    \end{bmatrix}
```

```math
    \dot{\lambda} = -2 \frac{\tau^{trial} + \sigma^{trial} \sin{\phi} - c \cos{\phi}}{(C_x - C_z) \cdot \partial G_{MC} / \partial \sigma + \sin{\phi} (C_x + C_z) \cdot \partial G_{MC} / \partial \sigma} 
```
Where $`C_x`$ and $`C_z`$ are the first and third rows of matrix $`C`$.

Then update the principal stresses based on the mapped values. The updated principal stresses need to be rotated back to the element axes system.

### Reordering
It can happen that, after mapping, the roles of the principal stresses change, and the condition $`\sigma_1 \ge \sigma_2 \ge \sigma_3`$ is no longer valid. In such a case, we apply averaging to the principal stresses and their associated mapping directions.

- Case $`\sigma_1 < \sigma_2`$: Then we use averaging on the initial principle trial stresses (principal trial stresses before mapping) as follows:
```math
    \sigma_1 = \sigma_2 = \frac{\sigma_1 + \sigma_2}{2}
```
```math
    \frac{\partial G}{\partial \sigma_1} = \frac{\partial G}{\partial \sigma_2} = \frac{1}{2} \left(\frac{\partial G}{\partial \sigma_1} + \frac{\partial G}{\partial \sigma_2} \right)
```

Where $`G`$ is the flow function. For Mohr-Coulomb, the derivative of flow function is:
```math
    \frac{\partial G_{MC}}{\partial \boldsymbol{\sigma}} =
    \begin{bmatrix}
    \frac{1}{2} \left( 1 + \sin{\psi} \right) \\
    0 \\
    \frac{1}{2} \left( -1 + \sin{\psi} \right)
    \end{bmatrix}
```

Then the averaging leads to:
```math
    \frac{\partial G}{\partial \sigma_1} = \frac{\partial G}{\partial \sigma_2} = \frac{1}{4} \left( 1 + \sin⁡{\psi} \right)
```
```math
    \frac{\partial G}{\partial \sigma_3} = - \frac{1}{2} \left( 1 - \sin⁡{\psi} \right)
```

As we solve our mapping based on $`\sigma`$ and $`\tau`$, we need to convert this to:
```math
    \frac{\partial G}{\partial \sigma} = - \frac{1}{4} \left( 1 - 3 \sin⁡{\psi} \right)
```
```math
    \frac{\partial G}{\partial \tau} = \frac{1}{4} \left( 3 - \sin{\psi} \right)
```

- Case $`\sigma_1 < \sigma_2`$: Then we use averaging on the initial principle trial stresses (principal trial stresses before mapping) as follows:
```math
    \sigma_1 = \sigma_2 = \frac{\sigma_1 + \sigma_2}{2}
```
```math
    \frac{\partial G}{\partial \sigma_1} = \frac{\partial G}{\partial \sigma_2} = \frac{1}{2} \left( \frac{\partial G}{\partial \sigma_1} + \frac{\partial G}{\partial \sigma_2} \right)
```

Then the averaging of the mapping direction leads to:
```math
    \frac{\partial G}{\partial \sigma_3} = \frac{\partial G}{\partial \sigma_2} = - \frac{1}{4} \left( 1 - \sin⁡{\psi} \right)
```
```math
    \frac{\partial G}{\partial \sigma_1} = \frac{1}{2} \left( 1 + \sin⁡{\psi} \right)
```

And based on $`\sigma`$ and $`\tau`$:
```math
    \frac{\partial G}{\partial \sigma} = \frac{1}{4} \left( 1 + 3 \sin⁡{\psi} \right)
```
```math
    \frac{\partial G}{\partial \tau} = \frac{1}{4} \left( 3 + \sin⁡{\psi} \right)
```

Note that after averaging the mapping direction, we modify the direction of the flow function to account for the modified mapping direction. 
The mapping direction for tension cutoff stays unchanged because applying such averaging leads to the same form of mapping. After averaging the mapping for tension cutoff stays unchanged.


### 2.3 Implementation Mohr-Coulomb with hardening/softening
During hardening or softening of a yield surface, the yield surface may change in location, and it will be a function of equivalent plastic strain $`\kappa`$. The increment of equivalent plastic strain is defined by:
```math
    \Delta \kappa = \sqrt{2/3} \lVert \Delta \epsilon^p \rVert
```
```math
    \kappa_{n+1} = \kappa_n + \Delta \kappa
```

Where:
```math
    \Delta \epsilon^p = \dot{\lambda} \frac{\partial G}{\partial \boldsymbol{\sigma}}
```

As the current implementation is based on $`(\sigma,\tau)`$, we must map that 2-vector back to a 3×3 stress tensor. We use the chain rule to get derivatives of $G$ to the principal stresses:
```math
    G,_{\sigma_1} = \frac{\partial G}{\partial \sigma_1} = 
    \frac{\partial G}{\partial \sigma} \frac{\partial \sigma}{\partial \sigma_1}
    + \frac{\partial G}{\partial \tau} \frac{\partial \tau}{\partial \sigma_1} 
    = \frac{1}{2} \frac{\partial G}{\partial \sigma} + \frac{1}{2} \frac{\partial G}{\partial \tau}
```
```math
    G,_{\sigma_2} = \frac{\partial G}{\partial \sigma_2} = 0
```
```math
    G,_{\sigma_3} = \frac{\partial G}{\partial \sigma_3} = \frac{1}{2} \frac{\partial G}{\partial \sigma} - \frac{1}{2} \frac{\partial G}{\partial \tau}
```

We build the flow tensor $`\boldsymbol{m}`$ in principal frame.
```math
    \boldsymbol{m} = 
    \begin{bmatrix}
    G,_{\sigma_1} & 0            & 0           \\
    0            & G,_{\sigma_2} & 0           \\
    0            & 0            & G,_{\sigma_3}
    \end{bmatrix}
```

In principal components, the mean value of the trace is:
```math
    \bar{m} = \frac{1}{3} \left( G,_{\sigma_1} + G,_{\sigma_2} + G,_{\sigma_3} \right)
```

The deviatoric flow tensor is then calculated:
```math
    \boldsymbol{m_{dev}} = \boldsymbol{m} - \bar{m} \boldsymbol{I}
```

Then the second norm of the deviatoric flow tensor is calculated.
```math
    \lVert \boldsymbol{m_{dev}} \rVert = \sqrt{(G,_{\sigma_1} - \bar{m})^2 + (G,_{\sigma_2} - \bar{m})^2 + (G,_{\sigma_3} - \bar{m})^2}
```

If the accumulated hardening variable is the usual equivalent plastic strain
```math
    \kappa = \epsilon_p, \qquad \dot{\epsilon_p} = \sqrt{\frac{2}{3} \dot{\epsilon^p}:\dot{\epsilon^p}}
```

As $`\Delta \epsilon^p = \dot{\lambda} \boldsymbol{m}`$
```math
    \Delta \kappa = \dot{\lambda} \sqrt{\frac{2}{3} \boldsymbol{m:m}}
```

The cohesion, friction angle and dilatancy angle become all functions of $\kappa$.


#### Linear hardening
As it is mentioned above, in hardening process, the material properties for Coulomb yield surface are functions of $`\kappa`$. Here we use the most simple hardening model, namely linear. 
```math
    \phi(\kappa) = \phi_0 + H_\phi \kappa
```
```math
    c(\kappa) = c_0 + H_c \kappa
```
```math
    \psi(\kappa) = \psi_0 + H_\psi \kappa
```

Where $`H_\phi`$, $`H_c`$ and $`H_\psi`$ are hardening modulus for the friction angle, cohesion and dilatancy angle, respectively.

Note: These formulations will be extended for more physics-based form.


#### Iterative process

1. Compute the yield surface and map the trial stresses:
```math
    F_{MC}(\boldsymbol{\sigma}, \kappa_n) = \tau + \sigma \sin{\left( \phi(\kappa_n)\right)} - c(\kappa_n) \cos{\left( \phi(\kappa_n) \right)} = 0
```

2. Compute plastic multiplier increment $`\dot{\lambda}`$

3. Update the plastic strain increment:
```math
    \Delta \boldsymbol{\epsilon^p} = \dot{λ} \frac{\partial G}{\partial \boldsymbol{\sigma}}
```

4. Update the hardening variable:
```math
    \kappa_{n+1} = \kappa_n + \sqrt{2/3} \lVert \Delta \boldsymbol{\epsilon^p} \rVert
```

5. Update the material parameters:
```math
    c_{n+1} = c(\kappa_{n+1})
```
```math
    \phi_{n+1} = \phi(\kappa_{n+1})
```
```math
    \psi_{n+1} = \psi(\kappa_{n+1})
```

6. Recompute yield surface with updated parameters.
```math
    F_{MC}(\boldsymbol{\sigma}, \kappa_{n+1}) = \tau + \sigma \sin{\left( \phi(\kappa_{n+1}) \right)} - c(\kappa_{n+1}) \cos{\left( \phi(\kappa_{n+1}) \right)} = 0
```

7.	Go to 1 until convergence.

The convergence criterion is defined as:
```math
    \lvert F_{MC}(\boldsymbol{\sigma}, \kappa_{n+1}) \rvert < \epsilon_{tol}
```

Where $\epsilon_{tol}$ is a tolerance.

<img src="documentation_data/hardening_flowchart.svg" alt="Hardening flowchart" title="Hardening flowchart" width="400">

## Undrained behaviour

### Undrained effective-stress formulation

#### Definition:
- Effective-stress undrained analysis using effective strength parameters. 

#### Inputs:
- Effective stiffness parameters, e.g. Young’s modulus $E'$ and Poisson’s ratio $\nu'$.
- Effective strength parameters such as cohesion $c'$ and friction angle $\phi'$. 
- Undrained Poisson's ratio $\nu_u$ or Skempton $B$ can be provided or calculated (see Eqs. below).

#### Behaviour:
- Pore pressure and effective stress are kept as separate quantities.
- The resulting effective stress path depends on the constitutive model and may be unrealistic for soft soils.

#### Warnings: 
- This may overestimate the mobilized undrained shear strength. 
- Using a nonzero dilatancy angle $\psi$ can give unrealistic pore pressure response and unrealistic shear strength.

#### Equations: 

Undrained Poisson's ratio

```math
\nu_u = \frac{3 \nu' + \alpha_{Biot} B (1 - 2 \nu')}{3 - \alpha_{Biot} B (1 - 2 \nu')},
```
 where $\nu'$ is the effective Poisson's ratio, $\alpha_{Biot}$ is the Biot coefficient.

Undrained Young's module

```math
E_u = E' \frac{1-2\nu_u} {1-2\nu'}
```

Skempton B coefficient

```math
B = \frac{\alpha_{Biot}}{\alpha_{Biot} + n (K'/K_w + \alpha_{Biot} - 1)},
```
 where $n$ is the porosity, $K'$ is the drained bulk modulus of the soil skeleton, $K_w$ is the water bulk modulus.

Excess pore pressure increment

```math
\Delta u = \frac{\alpha_{Biot}}{ (n /K_w + (\alpha_{Biot} - n) / K')}  \Delta \epsilon_v,
```
 where $\Delta \epsilon_v$ is the volumetric strain increment.

MohrCoulomb64 model uses an ad‑hoc elastic stiffness correction: 
```math
\Delta u = 2G/3 ( \frac{1+\nu_u}{1−2\nu_u} − \frac{1+\nu}{1−2\nu} ) \Delta \epsilon_v,
```
which approximates an undrained − drained bulk modulus difference using an artificial near‑incompressible Poisson ratio $\nu_u = 0.495$. 

## 3. Piecewise-linear moment–capacity (plane-strain) law

Description: This constitutive law provides a piecewise-linear bending backbone $M_b(\kappa)$ for beam/section behaviour in plane‑strain, combined with linear axial and shear stiffness. The backbone is defined for non‑negative curvature values using the list of points $(\kappa,M)$ `GEO_PIECEWISE_LINEAR_MOMENT_LAW`. An implicit origin $(0,0)$ is prepended automatically and, by convention, the backbone is held constant beyond the last provided curvature point.

Backbone interpolation (for $\kappa\ge0$): let the table entries be $(\kappa_i,M_i)$ with $i=0\dots n$ (where $(0,0)$ is included). For $\kappa\in[\kappa_i,\kappa_{i+1}]$ the backbone is piecewise linear:

$$
M_b(\kappa)=M_i + (M_{i+1}-M_i)\frac{\kappa-\kappa_i}{\kappa_{i+1}-\kappa_i}.
$$

The bending tangent modulus (slope) is constant inside each segment:

$$
EI_t(\kappa)=\dfrac{dM_b}{d\kappa}=\frac{M_{i+1}-M_i}{\kappa_{i+1}-\kappa_i}.
$$

Signed moment: the law stores and uses a signed curvature $\kappa$ (positive/negative). The signed bending moment is obtained by applying the backbone to the absolute curvature and reapplying sign:

$$
M(\kappa)=\mathrm{sign}(\kappa)\,M_b(|\kappa|).
$$

Optional unload/reload behaviour: if the property `GEO_UNLOADING_RELOADING_MODULUS` is provided (denoted $E_u$) an elastic window of half‑amplitude $a_{ur}$ is used to model unloading/reloading about a center $\kappa_c$ (internal state). The amplitude is computed from the current accumulated backbone state $\kappa_{acc}$ as:

$$
a_{ur} = \dfrac{M_b(\kappa_{acc})}{E_u}.
$$

Inside the elastic window ($|\kappa-\kappa_c|<a_{ur}$) the response is linear elastic about the center:

$$
M(\kappa)=E_u\,(\kappa-\kappa_c),\qquad |\kappa-\kappa_c|<a_{ur}.
$$

When loading leaves the elastic window the law resumes the backbone using an effective backbone curvature

$$
\kappa_{eff}=\kappa_{acc} + (|\kappa-\kappa_c|-a_{ur}),
$$

and the signed moment is recovered from the backbone: $M(\kappa)=\mathrm{sign}(\kappa-\kappa_c)\,M_b(\kappa_{eff})$. 

If the unloading process is not enabled then the moment follows the backbone curve. This is illustrated with dashed lines on the following picture
<img src="documentation_data/pwlmc1.svg">
If the curvature goes to negative values, then the backbone is mirrored against the coordinate origin. 

When the unloading process is enabled and the curvature is reduced then the moment follows the unloading curve. This case is shown on this figure. 
<img src="documentation_data/pwlmc2.svg">
When the curvature is increased, the moment increases back to the backbone curve by following the unloading curve. In case of the further increase of the curvatue, the moment follows the backbobe curve. 

If the curvature is reduced significantly like it is shown on this picture
<img src="documentation_data/pwlmc3.svg">
then the moment is decreased until point B, which is mirrored point A, then the  moment follows the mirrored backbone curve.

## 4. Hardening Soil

The incremental law describes the effective stress of the soil skeleton
under small strains. Shear hardening follows a hyperbola up to Mohr–Coulomb
failure. An associated compression cap controls irreversible compaction.
The [equations and verification](hardening_soil/README.md) detail the
interpretation of [Schanz, Vermeer and Bonnier (1999)](#1), including
the limited Rowe rule and the definition of the half-strength secant.

### 4.1 Material input

Use `GeoHardeningSoilLawPlaneStrain` for plane strain and axisymmetric
elements and `GeoHardeningSoilLaw3D` in three dimensions. The four-component
vector is $(xx,yy,zz,xy)$ or $(rr,yy,\theta\theta,ry)$ with axial direction
$y$. The six-component vector is $(xx,yy,zz,xy,yz,xz)$. Kratos uses engineering
shear strains and negative normal stresses and strains in compression.
Use one stress unit throughout, for example kPa with metres, tonnes and seconds.

| Property | Meaning | Unit and range |
|---|---|---|
| `GEO_HS_E50_REF` | Reference secant modulus of the ideal triaxial hyperbola | Stress, positive |
| `GEO_HS_EOED_REF` | Tangent constrained modulus at the reference vertical stress | Stress, positive |
| `GEO_HS_EUR_REF` | Unloading and reloading modulus | Stress, greater than $2E_{50}^\mathrm{ref}$ |
| `GEO_HS_FAILURE_RATIO` | Failure deviator divided by the asymptotic deviator | $0<R_f<1$ |
| `GEO_PRESSURE_REFERENCE` | Reference pressure | Stress, positive |
| `GEO_STRESS_DEPENDENCY_EXPONENT` | Pressure exponent | $0<m\le1$ |
| `GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS` | Negative of the minimum confinement used for stiffness only | Stress, negative |
| `POISSON_UNLOADING_RELOADING` | Elastic Poisson ratio | $-1<\nu<0.5$ |
| `K0_NC` | Normal consolidation stress ratio at reference | $0<K_0^\mathrm{NC}<1$ |
| `GEO_COHESION` | Effective cohesion | Stress, nonnegative |
| `GEO_FRICTION_ANGLE` | Peak friction | Degrees, $0<\phi<90$ |
| `GEO_DILATANCY_ANGLE` | Peak dilatancy | Degrees, $-90<\psi\le\phi$ |
| `GEO_PRECONSOLIDATION_STRESS` | Optional initial cap intercept | Stress, positive, enclosing the initial state |
| `GEO_HS_INITIAL_VOID_RATIO`, `GEO_HS_CRITICAL_VOID_RATIO` | Optional pair enabling dilatancy cutoff | $0<e_0\le e_\mathrm{cv}$ |

The constrained calibration must admit positive cap constants. The
reference horizontal stress must exceed the stiffness floor and the
reference stress state must be strictly below failure. The reference moduli
are independent inputs. A general loading path can mobilize both mechanisms.

The following [plane strain material file](../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoil_2d.json)
uses the loose Hostun parameters and an illustrative cutoff. For the
[3D case](../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoil_3d.json)
only the law name changes.

```json
{
    "properties": [{
        "model_part_name": "PorousDomain.Soil",
        "properties_id": 1,
        "Material": {
            "constitutive_law": {"name": "GeoHardeningSoilLawPlaneStrain"},
            "Variables": {
                "GEO_DRAINAGE_TYPE": "CONSTANT_PW_FIELD",
                "DENSITY_SOLID": 2.65,
                "DENSITY_WATER": 1.0,
                "POROSITY": 0.47,
                "BULK_MODULUS_SOLID": 3.6e7,
                "GEO_HS_E50_REF": 20000.0,
                "GEO_HS_EOED_REF": 16000.0,
                "GEO_HS_EUR_REF": 60000.0,
                "GEO_PRESSURE_REFERENCE": 100.0,
                "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS": -0.01,
                "GEO_STRESS_DEPENDENCY_EXPONENT": 0.65,
                "POISSON_UNLOADING_RELOADING": 0.2,
                "K0_NC": 0.4408070965292531,
                "GEO_COHESION": 0.0,
                "GEO_FRICTION_ANGLE": 34.0,
                "GEO_DILATANCY_ANGLE": 0.0,
                "GEO_HS_FAILURE_RATIO": 0.9,
                "GEO_HS_INITIAL_VOID_RATIO": 0.89,
                "GEO_HS_CRITICAL_VOID_RATIO": 1.0
            }
        }
    }]
}
```

### 4.2 Initial conditions, output and restart

Supply the effective Cauchy stress and strain datum to
`InitializeMaterialResponseCauchy`. The law checks compression and strength
and initializes both surfaces to enclose that stress. For a separate
elastic $K_0$ stage, replace the material and reset displacements while
retaining integration-point stresses. The normal UPw initialization passes
the following `STATE_VARIABLES` before the first response.

| Index | Committed quantity | Unit |
|---:|---|---|
| 0 | Accumulated shear hardening $\gamma$ | Strain |
| 1 | Cap intercept $p_c$ | Positive compressive stress, zero at the virgin origin |
| 2 | Void ratio $e$ | Dimensionless, zero when cutoff is disabled |

An empty vector requests virgin initialization. Otherwise supply all
three values. They must be finite, nonnegative and compatible with the
effective stress and cutoff settings. A restored cap supersedes the initial
intercept. Avoid applying an additional preload during transfer.
UPw elements transfer the history saved at the end of a solution step.
The mixed-order element retrieves the finalized effective stress together
with the history. This keeps them consistent when displacement convergence
accepts the last update without recomputing reactions.
After directly setting integration-point history, finalize a solution step
before starting a new stage or the last finalized history will be used.
The law returns the **committed** `CAUCHY_STRESS_VECTOR` (read-only) and
`STATE_VARIABLES` through `GetValue`. Trial stress and tangent are separate
outputs of `CalculateMaterialResponseCauchy`. Only
`FinalizeMaterialResponseCauchy` commits the accepted strain. A binary
restart retains the strain datum. Material constants are reconstructed from
the restored properties, so use the same material card. When calling the
law directly, call `InitializeMaterial` after changing a property, including
before retrying a failed initialization with a corrected card. Clearing
`STATE_VARIABLES` resets the history but retains the material constants.

### 4.3 Element and solver considerations

Use the standard equal-order or mixed-order small-strain UPw elements.
The FIC formulation is outside this scope. Its stabilization divides by
the last diagonal shear entry of the tangent, which can vanish on a
plastic edge. Its archive also omits the UPw material history.

Use `CONSTANT_PW_FIELD` and prescribe pore pressure for drained tests.
For sealed saturated tests use `FULLY_COUPLED` with impermeable boundaries,
fluid and grain bulk moduli, saturation and permeability. Specify the Biot
coefficient explicitly. Pore pressure belongs to the UPw equations. At unit
Biot coefficient and full saturation a compressive pressure rise $\Delta u$
has Kratos water pressure change $-\Delta u$.

Use a nonsymmetric solver. Simultaneous yielding on tied faces can admit
stress-neutral transverse deformation. Impose specimen symmetry for a
homogeneous laboratory test. The local solver rejects an unsupported
tensile return after bounded subdivision unless `GEO_TENSILE_STRENGTH` is
given. That optional property enables the tension cutoff of HS-Small, with
values from 0 to $c\cot\phi$ in stress units. For cohesionless soil that
can lose its confinement, e.g. near a free surface or behind a wall, use 0.
Results are unchanged where the stresses stay compressive. The law has no strength
softening, creep, small-strain stiffness overlay or finite-strain update.

From the GeoMechanics tests directory run `python3 -m unittest test_hardening_soil`.
The tests use an elastic $K_0$ stage, then unload and reload after both
hardening mechanisms have activated. At 0.18% axial compression from
100 kPa the constrained solution gives 131.573042 kPa for all three
formulations. Run `KratosGeoMechanicsCoreTest --gtest_filter='*HardeningSoilLaw*'`
for cloning, restart, output flags, rollback and registration.
See the [laboratory comparisons](../tests/test_element_lab/hardening_soil/laboratory/README.md)
for the element tests and the Hostun and Karlsruhe results.
The [North footing benchmark](../tests/test_hardening_soil_footing/README.md)
uses a fixed Texas sand card in drained triaxial tests and a staged 3D quarter model.

## 5. Hardening Soil with small-strain stiffness

Use `GeoHardeningSoilSmallStrainLawPlaneStrain` for plane strain or
axisymmetry and `GeoHardeningSoilSmallStrainLaw3D` for 3D. These incremental
effective-stress laws implement the Mohr–Coulomb variant of Benz [2].
The application assembles the pore-pressure equations in the UPw elements.

Two additional inputs control stiffness degradation and recovery.
`GEO_HS_G0_REF` is the initial **shear** modulus at reference confinement.
`GEO_HS_GAMMA_0_7` is a strain fraction, e.g. `0.0001` for 0.01%.
Start with the [plane strain and axisymmetric material](../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoilSmallStrain_2d.json)
or the [3D material](../tests/test_element_lab/hardening_soil/MaterialParametersHardeningSoilSmallStrain_3d.json).
For cohesive soils HS-Small treats `K0_NC` as the slope of the virgin line
in shifted pressures. The hardening calibration and flow also change. Conventional HS
and HS-Small have different history vectors. See the [formulation and restart
guide](hardening_soil/HS_SMALL.md) before transferring state between stages.

## 6. Original and Modified Cam Clay

Both laws integrate **effective Cauchy stress** at infinitesimal strain. Original Cam Clay
(CC) has a logarithmic yield surface with a corner. Modified Cam Clay (MCC) has an
elliptical surface. They share [a six-component update](cam_clay.cpp) and
[a U–Pw adapter](cam_clay_law.cpp). The [ModifiedCamClay](modified_cam_clay.h)
material-point interface remains available. The models are isotropic and rate
independent. Hydraulic consolidation is possible in coupled analyses. Neither law
includes intrinsic creep, a tension extension, a separate failure cone or anisotropy.

### 6.1 Selecting a law

| Element kinematics and example | Original Cam Clay | Modified Cam Clay |
| --- | --- | --- |
| [Plane strain, confined compression](../tests/cam_clay_tests/plane_strain) | `GeoOriginalCamClayPlaneStrain2DLaw` | `GeoModifiedCamClayPlaneStrain2DLaw` |
| [Axisymmetric, sealed triaxial](../tests/cam_clay_tests/axisymmetric) | `GeoOriginalCamClayAxisymmetric2DLaw` | `GeoModifiedCamClayAxisymmetric2DLaw` |
| [3D, drained triaxial](../tests/cam_clay_tests/three_dimensional) | `GeoOriginalCamClay3DLaw` | `GeoModifiedCamClay3DLaw` |

Each example contains a mesh, a project and two complete material files. With the
GeoMechanics and LinearSolvers applications available, run this Python snippet
from any of the three example directories. The examples use metres, kPa and seconds.

```python
from pathlib import Path
import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis

for variant in ("CC", "MCC"):
    settings = KM.Parameters(Path("ProjectParameters.json").read_text(encoding="utf-8"))
    materials = settings["solver_settings"]["material_import_settings"]
    materials["materials_filename"].SetString(f"MaterialParameters_{variant}.json")
    model = KM.Model()
    GeoMechanicsAnalysis(model, settings).Run()
    domain = model["PorousDomain"]
    element = domain.GetElement(1)
    for variable in (KM.CAUCHY_STRESS_VECTOR, Geo.GEO_PRECONSOLIDATION_STRESS):
        print(variant, variable.Name(), element.CalculateOnIntegrationPoints(variable, domain.ProcessInfo))
```

### 6.2 Inputs and conventions

Use consistent stress units for stresses, moduli and the cap. Use a small-strain
U–Pw element with `GEO_DRAINAGE_TYPE` set to `FULLY_COUPLED`. Impose drainage by
prescribing water pressure where appropriate. For an undrained test seal the boundaries.
The constitutive law receives effective stress. The element handles water pressure and
the total traction. Kratos uses negative water pressure for positive pore pressure here.

| Property | Meaning and range |
| --- | --- |
| `CRITICAL_STATE_LINE` | Critical slope $M=q/p>0$ at critical state, dimensionless |
| `NORMAL_COMPRESSION_SLOPE` | Virgin compression slope $\lambda^*>0$ |
| `SWELLING_SLOPE` | Elastic slope $0<\kappa^*<\lambda^*$ |
| `SHEAR_MODULUS` or `POISSON_RATIO` | Supply exactly one. Constant $G>0$ or $-1<\nu<0.5$ |
| `PRE_CONSOLIDATION_STRESS` | Initial isotropic cap intercept $p_{c,0}>0$ |
| `INITIAL_STRESS_VECTOR` | Optional initial effective stress in the element's Voigt order. Required if the element supplies zero stress and there is no imported state |
| `GEO_MAX_NUMBER_OF_SUB_STEPS` | Optional positive integer limit per update, default 64 |

Normal stresses and strains are tension positive. Stress shears are tensor components
and strain shears are engineering shears $\gamma_{ij}=2\varepsilon_{ij}$.
Use $(xx,yy,zz,xy,yz,xz)$ in 3D, $(xx,yy,zz,xy)$ in plane strain and
$(rr,zz,\theta\theta,rz)$ for an axis of revolution along the vertical coordinate.
Retain the third normal stress in both 2D cases. Its conjugate strain is zero in
plane strain and the hoop strain in axisymmetry. Define

```math
p=-\mathrm{tr}(\boldsymbol\sigma')/3,\qquad
\mathbf{s}=\boldsymbol\sigma'+p\mathbf{I},\qquad
q=\sqrt{3\mathbf{s}:\mathbf{s}/2},\qquad
\Delta\varepsilon_v=-\mathrm{tr}(\Delta\boldsymbol\varepsilon).
```

Thus $p$ is positive in compression and the tensor contraction counts shears twice.
In conventional triaxial compression $q=\sigma'_r-\sigma'_a$. Start at $p>0$ and
$F\le0$ for the selected surface. At isotropic confinement $p_0$ use
$p_{c,0}=\mathrm{OCR}\,p_0$ for an isotropic overconsolidation ratio. With initial
shear, convert the stress history to an isotropic intercept on the chosen locus.

The slopes measure compressive volume strain per unit **natural log** pressure ratio.
For conventional slopes in specific volume $v=1+e$, take the reference value
$v_0=1+e_0$ and use $\lambda^*=\lambda/v_0$, $\kappa^*=\kappa/v_0$.
Convert an index per $\log_{10}p$ to one per $\ln p$ by dividing by $\ln 10$ first.
Set the element's initial `POROSITY` to $e_0/v_0$. For instance, $e_0=1$,
$\lambda=0.12$ and $\kappa=0.02$ give porosity 0.5 and slopes 0.06 and 0.01.
This small-strain mapping fixes $v_0$. An evolving-volume formulation would need
the changing $v$ in $-dv/v$. The law does not rescale the slopes as porosity changes.

The bulk modulus is $K=p/\kappa^*$. To transfer $\nu$ to a fixed shear modulus,
use $G=3K_{\mathrm{ref}}(1-2\nu)/[2(1+\nu)]$ with $K_{\mathrm{ref}}=p_0/\kappa^*$ the initial **bulk modulus**.
Alternatively `POISSON_RATIO` applies this relation to the mean pressure over the
elastic pressure change of each substep, so the stress stays nearly continuous when the number
of substeps changes. In Chapter 6, Section 6.2, Eq. 6.7, Schofield & Wroth (1968) neglect
recoverable shear strain. Both finite-$G$ options extend that idealization for
displacement-based analysis. They preserve the original CC locus and associated flow.

### 6.3 Yield, normality and hardening

For compressive volume strain and its work-conjugate shear measure, normality gives
$dq/dp=-d\varepsilon_v^p/d\varepsilon_s^p$ along a fixed cap. The CC flow ratio
$M-q/p$ gives $d(q/p)=-M\,d\ln p$. The MCC ratio
$(M^2-(q/p)^2)/(2q/p)$ gives $d(q^2/p)=-M^2\,dp$.
Integrating from $(p_c,0)$ yields the following functions and their gradients
in $(p,q,p_c)$.

```math
\begin{aligned}
 F_\mathrm{CC} &= q+Mp\ln(p/p_c),&
 \nabla F_\mathrm{CC} &= (M[1+\ln(p/p_c)],\,1,\,-Mp/p_c),\\
 F_\mathrm{MCC} &= (q/M)^2+p(p-p_c),&
 \nabla F_\mathrm{MCC} &= (2p-p_c,\,2q/M^2,\,-p).
\end{aligned}
```

On a smooth branch the plastic increments are a nonnegative multiple of
$(F_p,F_q)$. The tensor stress gradients are $-\mathbf I/3$ for $p$ and $3\mathbf s/(2q)$
for $q>0$. Both surfaces meet the pressure axis at $p=p_c$. At $q=Mp$ their
critical pressure ratios $p/p_c$ are $\exp(-1)$ and $1/2$ respectively.
At $p=p_c/2$, $q=0.4Mp_c$ lies outside CC and inside MCC.

For plastic volume increment $x$ the cap evolves as
$p_c=p_{c,n}\exp[x/(\lambda^*-\kappa^*)]$. Wet-side flow hardens the soil,
dry-side flow softens it and critical flow leaves the cap fixed.

### 6.4 Implicit update and tangent

For each piece form $p_t=p_n\exp(\Delta\varepsilon_v/\kappa^*)$ and
$\mathbf s_t=\mathbf s_n+2G\,\mathrm{dev}(\Delta\boldsymbol\varepsilon)$.
An admissible predictor keeps the cap fixed. Otherwise use backward Euler.
With $r=q/(Mp)$, write $p_c=p\exp L(r)$ and
$B x=M A\Delta\varepsilon_s^p$. The surface-specific terms in `flow` are given below.

| Law | $L$ | $A$ | $B$ |
| --- | --- | --- | --- |
| CC | $r$ | $1-r$ | $1$ |
| MCC | $\ln(1+r^2)$ | $1-r^2$ | $2r$ |

Let $z=q_t/M$, $H=3G/M^2$ and $c=\kappa^*(\lambda^*-\kappa^*)/\lambda^*$.
Eliminating $p_c$ and $x$ leaves one scalar consistency equation.

```math
x=c[\ln(p_t/p_{c,n})+L(r)],\quad p=p_t\exp(-x/\kappa^*),\quad
R=(z-pr)A-HBx=0,\qquad \mathbf s=(pr/z)\mathbf s_t.
```

The sign of $x(1)$ selects the hardening or softening bracket. The flow error
uses the component perpendicular to $(B,A)$ scaled by $\max(p_t,z)$.
At the CC corner take $r=0$, $p=p_c$ and $\mathbf s=0$ if $x(0)\ge0$ and
$z\le Hx(0)$. This normal cone includes hydrostatic compression without assigning
a shear direction. At the smooth MCC hydrostatic return the limiting shear
reduction factor is $p/[p+2Hx(0)]$.

The update uses equal pieces, enough to limit $|\Delta\varepsilon_v|/\kappa^*$
to 2 and the equivalent deviatoric strain to $\lambda^*$ per piece. It rejects
an excessive count, invalid state or failed return. Retry from the committed state
with a smaller increment. For each column, implicit differentiation gives
$dr=-dR|_{r\ \mathrm{fixed}}/R_r$. The derivative of stress, cap and any pressure
dependence of $G$ propagates through all pieces. The result is a branch tangent.
Check one-sided responses at yield, the CC corner boundary and changes in piece count.

### 6.5 State and verification

`CalculateMaterialResponseCauchy` evaluates trials from the last finalized strain
and history. `FinalizeMaterialResponseCauchy` recomputes and commits the accepted
increment. At initialization a nonzero element stress takes precedence, followed
by the stress in an imported state and then the card. The preconsolidation
pressure comes from the imported state, or from the card if there is none. The
resulting stress must lie inside or on the yield surface. A new stage can thus
reset displacements while preserving hardening and adopt a stress replaced by
the K0 procedure. A stress written to the element after initialization reaches
the law at the next stage only.

Request `CAUCHY_STRESS_VECTOR` and `GEO_PRECONSOLIDATION_STRESS` at integration
points. `STATE_VARIABLES` packs version 1, surface code (0 CC, 1 MCC), kinematics
(1 plane strain, 2 axisymmetric, 3 3D), $p_c$ and the effective stress vector.
Only import a matching layout before initialization. A serialized law also carries
the finalized strain. Use a compatible build for disk restarts. The restart tests
depend on the condition and axisymmetric integration fixes in
[#15139](https://github.com/KratosMultiphysics/Kratos/pull/15139) and
[#15084](https://github.com/KratosMultiphysics/Kratos/pull/15084).

See the [original MCC controls](../tests/cpp_tests/custom_constitutive/test_modified_cam_clay.cpp),
[family checks](../tests/cpp_tests/custom_constitutive/test_cam_clay.cpp),
[history tests](../tests/cpp_tests/custom_constitutive/test_cam_clay_law.cpp)
and [element and restart examples](../tests/cam_clay_tests/test_cam_clay.py).
The accompanying parameters illustrate the equations and require independent
calibration for a particular soil.

The theory follows Schofield & Wroth, *Critical State Soil Mechanics* (1968),
Chapter 6, and the MCC formulation attributed to [Roscoe & Burland (1968)](https://trid.trb.org/View/124868).
The equation cross-checks use [Tam (1992)](https://openaccess.city.ac.uk/id/eprint/7885/),
Eqs. 2.30–2.31 and Appendices 1–2, and [Brinkgreve (1994)](https://repository.tudelft.nl/record/uuid:6738de62-4dde-45b0-b3bd-3635504767c2),
Section 4.1. The scalar reduction builds on [#15119](https://github.com/KratosMultiphysics/Kratos/pull/15119).

## References
<a id="1">[1]</a> Schanz, T., Vermeer, P.A., and Bonnier, P.G., 1999. The hardening soil model: formulation and verification. Beyond 2000 in computational geotechnics.

<a id="2">[2]</a> Benz, T., 2007. [Small-Strain Stiffness of Soils and its Numerical Consequences](https://bentleysystems.service-now.com/sys_attachment.do?sys_id=a29cb282877fced4abaf2fc6cebb3556). Universität Stuttgart, Mitteilung 55, Chapters 6–8 and Appendices A–D.
