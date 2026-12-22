# GeoMechanicsNewtonRaphsonErosionProcessStrategy class.

This class implements a Newton-Raphson process for the backward erosion piping. The physics of the piping process is
described in

1. van Beek M. Backward erosion piping,initiation and progression. TUDelft PhD. Thesis, 2015.
2. Technisch rapport Zandmeevoerende wellen. Technische Adviescommissie
   voor de Waterkeringen, Delft, The Netherlands, 1999.

## Algorithm

The algorithm is implemented in the FinalizeSolutionStep function that loops over all piping elements until the erosion
growth is finished or all piping elements are checked.

### FinalizeSolutionStep function

![FinalizeSolutionStep.svg](FinalizeSolutionStep.svg)

This function calls other functions that are described below.

### GetPipingElements function

This function returns a list of all piping elements. To create the list, all elements are checked for  
PIPE_START_ELEMENT property that holds Id of the piping starting element.
Then elements on the list are sorted based on X-coordinate of the element begin.
The current limitation is the following. The starting piping element has to have minimum or maximum value of the X
coordinate. This is needed to find a direction for the piping growth.

### InitialiseNumActivePipeElements function

It checks the list of the elements and returns a number of elements with PIPE_ACTIVE property At the beginning the
number is zero.

### CalculateMaxPipeHeight function

It calculates a maximum diameter using CalculateParticleDiameter function then multiplies it by a magic factor of 100 to
get the height value.

### CalculateParticleDiameter

In case of PIPE_MODIFIED_D, the function returns

$$ diameter = factor \Bigg(\frac{D_{70}}{factor}\Bigg)^{0.4}$$

otherwise, $$diameter = D_{70}$$

where \
$D_{70}$ is the particle diameter of 70%-quantile of the grain size distribution by weight [m],\
factor = $2.08\times 10^{-4}$ [m].

### check_pipe_equilibrium function

This function performs an iterative process towards certain equilibrium values of the pipe heights. For each iteration
the modelling is performed. Then a pipe height is corrected by a given increment for each open piping element. The
maximum number of iterations is the user input, "max_piping_iterations".

The typical case is the following. Initially, the equilibrium pipe height is small and quickly the pipe height is
increased above the equilibrium height. At this moment PIPE_EROSION is set to true. Then due to the flow development,
the water pressure gradient decreases, which leads to a higher value of the equilibrium height. As a result the
equilibrium pipe height grows faster than the pipe height. When both of the heights become equal, the iterative process
is stopped.

![check_pipe_equilibrium.svg](check_pipe_equilibrium.svg)

### Recalculate function

This function performs the modeling using prescribed GeoMechanicsNewtonRaphsonStrategy class.

![Recalculate.svg](Recalculate.svg)

### CalculateEquilibriumPipeHeight function

This is a member function of class `GeoSteadyStatePwPipingElement`. It calculates the equilibrium pipe height as

$$F \frac{\pi }{3} D_p \Big(\frac{\rho_s}{\rho_w} - 1\Big) \eta
\frac{\sin(\theta + \alpha)}{\cos(\theta)  \frac{dh}{dx}}$$

where $F$ is the model factor,\
$D_p$ is the particle diameter calculated with CalculateParticleDiameter function,\
$\rho_s$ is the solid density,\
$\rho_w$ is the water density,\
$\eta$ is the packing coefficient,\
$\theta$ is the angle of repose or bedding angle,\
$\alpha$ is the slope of the pipe,\
$\frac{dh}{dx}$ is the head gradient obtained with CalculateHeadGradient function,\
Currently, the pipe is assumed horizontal $\alpha = 0$.

### check_status_tip_element function

This function checks the open piping elements and if their height is larger than a maximum value of the pipe height or
too small then the function changes the pipe properties: PIPE_EROSION and PIPE_ACTIVE to false. In this case the
function sets grow parameter as false. As well the grow is set to false if all piping elements are open.

![check_status_tip_element.svg](check_status_tip_element.svg)

### save_or_reset_pipe_heights function

This function sets values of PREV_PIPE_HEIGHT and PIPE_HEIGHT parameters based on 'grow' input value. If grow is equal
to true which means the piping is growing then PREV_PIPE_HEIGHT value is assigned to PIPE_HEIGHT value. If grow is false
then PIPE_HEIGHT value is assigned to the PREV_PIPE_HEIGHT value.

# Newton-Raphson with Seepage

This strategy is very similar to the Newton-Raphson strategy implemented in Kratos Core (i.e. class `ResidualBasedNewtonRaphsonStrategy`), except that it has been extended with support for seepage boundaries. The seepage boundary is defined as a mixed boundary condition which acts as a no-flow boundary or an atmospheric pressure boundary depending on its nodes and the surrounding elements. The strategy switches from a Dirichlet to a Neumann boundary condition based on the local pressure and flow values. In short, a zero-pressure is applied when outflow is present, while a zero-flux boundary is applied in case of suction ($`p > 0`$). Therefore, at the seepage boundary, the following two conditions hold (where condition 'a' is Neumann and condition 'b' is Dirichlet):

```math
\begin{aligned}
\text{a)    } & Q_n = 0  & \text{ if } p > 0 \\
\text{b)    } & p = 0 & \text{ if } Q_n \ge 0
\end{aligned}
```

where $`p`$ is the pore water pressure, defined negative if a node contains water (and positive in case of suction). $`Q_n`$ is the nodal flow, calculated as the accumulation of the flow contributions (permeability flow, compressibility flow and fluid body flow) of the surrounding elements. $`Q_n`$ is defined as positive when there is a net outflow. Since switching between these two conditions acts on the number of degrees of freedom and has a two-way interaction with the pressure field, the switching of the seepage boundary needs to be done on the level of non-linear iterations. This means that within one solution step, next to the general convergence criteria, the seepage boundary also needs to 'converge' to either a Dirichlet or a Neumann boundary condition for every node with a Pw degree of freedom on the boundary. Note that in each iteration, at most one "seepage node" switches the applied boundary condition. In that case, at least one more iteration is needed.

These conditions are depicted in the following schematic, with hydrostatic boundaries with different reference heights and a seepage boundary on the right side of the model. These lead to the no-flow or "closed" condition (a) above the phreatic line, while it leads to $`p = 0`$ and outflow (b) below the phreatic line (but above the low hydrostatic condition):

![seepage_boundary](seepage_boundary.svg)

To implement the conditions depicted and described above in code, they need to be rewritten into switch conditions. Next to this, a tolerance needs to be introduced to ensure stability. The switch conditions are described as follows:

```math
\begin{aligned}
\text{if Dirichlet condition and } Q_n < -\epsilon_1: & Dirichlet \rightarrow Neumann, &  Q_n=0 \\
\text{if Neumann condition and } p < -\epsilon_2: & Neumann \rightarrow Dirichlet, &  p = 0 &
\end{aligned}
```

Here, $`\epsilon_1`$ and $`\epsilon_2`$ are the aforementioned tolerances to ensure numeric stability and prevent switching of Dirichlet to Neumann (or vice versa) due to numeric noise. At present, $`\epsilon_1 = 1 \times 10^{-11}`$ and $`\epsilon_2 = 0.0`$.

In pseudo-code, these switching conditions have been implemented as follows:
```
iteration loop:
    ...
    solve non linear iteration
    ...

    if seepage nodes with Neumann condition and negative pressure (water present):
        switch node with the most negative pressure to Dirichlet -> p = 0 & p = fixed
        has_switched = true
    else if seepage nodes with Dirichlet condition and negative flow rate (highest inflow):
        switch node with the most negative flow rate to Neumann -> p = free & flow rate = 0
        has_switched = true
    
    if has_switched:
        is_converged = false
        rebuild_system_next_iteration = true
```

# Quasi-Newton

The class `GeoMechanicsQuasiNewtonStrategy` is derived from the Newton-Raphson strategy implemented in Kratos Core (i.e. class `ResidualBasedNewtonRaphsonStrategy`). A full Newton-Raphson process builds and factorizes the stiffness matrix in every iteration. The quasi-Newton strategy builds and factorizes an initial matrix $`A_0`$, and reuses that factorization in the following iterations. The changes of the stiffness during the iterations are approximated with low-rank updates of $`A_0`$, which only require vector operations.

## Types

The updates are based on pairs of the step $`s_k = \Delta x_k`$ and the resulting change of the residual $`y_k = b_k - b_{k+1}`$ of the previous iterations. The following types are available:

- `lbfgs`: the limited-memory BFGS method, which updates the approximation $`H_k`$ of the inverse of the stiffness matrix, starting from $`H_0 = A_0^{-1}`$:

  ```math
  H_{k+1} = \left(I - \rho_k s_k y_k^T\right) H_k \left(I - \rho_k y_k s_k^T\right) + \rho_k s_k s_k^T, \quad \rho_k = \frac{1}{y_k^T s_k}
  ```

  Pairs without a positive curvature (i.e. $`y_k^T s_k \le 0`$, up to round-off) are skipped.

- `broyden`: Broyden's ("good") method, which updates the approximation $`A_k`$ of the stiffness matrix. Unlike BFGS, it does not assume that the stiffness matrix is symmetric:

  ```math
  A_{k+1} = A_k + \frac{\left(y_k - A_k s_k\right) s_k^T}{s_k^T s_k}
  ```

  The updates are stored in the compact representation of Byrd, Nocedal & Schnabel (1994), and are applied with the Sherman-Morrison-Woodbury formula.

- `none`: no low-rank updates. This is the modified Newton-Raphson method. The difference with using the Newton-Raphson strategy with a `rebuild_level` lower than 2, is that the latter does not rebuild the stiffness matrix in every iteration, but still factorizes it in every iteration.

## Algorithm

In pseudo-code, a solution step is performed as follows:
```
iteration loop:
    if first iteration or restart interval is reached:
        remove all low-rank updates
        build A_0 and residual b, apply the constraints, scale A_0 (optional) and factorize A_0

    solve dx, using the factorization of A_0 and the low-rank updates
    update the solution with dx
    build the new residual b
    store the pair (dx, change of b), and drop the oldest pair if the maximum rank is exceeded

    if converged:
        stop
```

The `rebuild_level` determines whether $`A_0`$ is rebuilt at the start of a step:

- `rebuild_level` 1 or 2: $`A_0`$ is rebuilt in the first iteration of each step. There is no difference between these levels, since the rebuilds within a step are determined by `quasi_newton_restart_interval`.
- `rebuild_level` 0: the first iteration of a step reuses $`A_0`$ and its factorization of the previous step, and only builds the residual. The low-rank updates of the previous step are removed in that case as well. This is mainly useful for (almost) linear problems with a constant time step, such as linear elastic dynamic analyses.

With `rebuild_level` 0, $`A_0`$ is still rebuilt at the start of a step if:

- the time step size differs from the one for which $`A_0`$ was built, since $`A_0`$ depends on it in coupled and dynamic analyses. This includes a step that is retried with a smaller time step size.
- `reform_dofs_at_each_step` is true, since the system is then cleared after each step.

A change of the fixed degrees of freedom between steps is not detected: $`A_0`$ then still contains the previous Dirichlet conditions. The residual does take the new conditions into account, but the convergence may be slow. Use `rebuild_level` 1 or 2 if degrees of freedom are fixed or freed during a stage, for example due to a moving phreatic line.

If the model contains master-slave constraints, the system is solved in the reduced space, and the resulting step is expanded to the full space before the solution is updated.

## Settings

The strategy is selected by setting `"strategy_type": "quasi_newton"` in the solver settings. The following solver settings are specific to this strategy:

| Setting | Default | Description |
|---|---|---|
| `quasi_newton_type` | `"lbfgs"` | The type of low-rank updates: `"lbfgs"`, `"broyden"` or `"none"` |
| `quasi_newton_restart_interval` | 100 | The number of iterations after which $`A_0`$ is rebuilt and the low-rank updates are removed |
| `quasi_newton_max_rank` | 10 | The maximum number of stored pairs. If it is exceeded, the oldest pair is dropped |

The systems with $`A_0`$ are solved with the solver that is defined in `linear_solver_settings`. Direct solvers and AMGCL are set up once for each $`A_0`$ (e.g. the factorization). Other solvers solve the full system each time.

## Scaling

In fully coupled U-Pw analyses, the entries of the flow equations can be many orders of magnitude smaller than the entries of the force equations, for example when the permeability is very low. The system can then only be solved accurately if it is scaled. This is enabled by adding `"scaling": true` to the `linear_solver_settings`. The factorized matrix is then:

```math
W^{-1} A_0 W^{-1}, \quad W = \text{diag}(w_i), \quad w_i = \sqrt{\lVert \text{row}_i(A_0) \rVert_2}
```

These are the same weights as used by the `ScalingSolver` in Kratos Core. The `ScalingSolver` itself is not used, since it scales the matrix in place each time it solves a system, which prevents reusing the factorization of $`A_0`$. See the [strip load on low-permeability soil](../../tests/low_permeability_strip_load_tests/README.md) for a benchmark that requires scaling.
