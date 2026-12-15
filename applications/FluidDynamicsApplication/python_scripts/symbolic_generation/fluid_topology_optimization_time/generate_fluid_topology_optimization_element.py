"""Fluid adjoint from the primal ASGS variation. time_coeff switches off all BDF terms in steady flow."""
from pathlib import Path
import sympy
from KratosMultiphysics import *
from KratosMultiphysics.sympy_fe_utilities import *

## Symbolic element generation for the Topology Optimization problems for Fluid Problems
# The following script build both elements for the primal NS problem and the ADJ NS problem
# The element LHS and RHS are than saved  for both problems in the same .cpp element file

## PHYSICS EQUATIONS ASSUMPTIONS
# -DIVIDE BY RHO: the mass conservation equation is considered divided by rho

## Symbolic generation settings
mode = "c"
do_simplifications = False

# Problem Type Definitios: "NS"-> Navier-Stokes, "ADJ_NS"->ADJOINT Navier-Stokes
problem_types = ["NS", "ADJ_NS"] # vector containing the problem types

# Always write beside this generator, even when launched from custom_elements.
directory = Path(__file__).resolve().parent
outstring = (directory / "fluid_topology_optimization_element_template.cpp").read_text()
output_file = directory / "fluid_topology_optimization_element.cpp"

## Problem Settings
convective_term = True # Convection or Not
stabilization   = True # Include Stabilization
include_functionals = True # Include Functional Terms in the Adjoint Forcing Term
transport_coupling = True # Include Transport Coupling Terms in the Adjoint Forcing Term
n_functionals = 20 # Number of implemented functionals

## PROBLEM DIMENSION & N° nodes per element definition
dim_vector    = [2,3]
nnodes_vector = [(dim + 1) for dim in dim_vector]

## ITERATE OVER (dim, nnodes_x_el) couples
for dim, nnodes in zip(dim_vector, nnodes_vector):

    strain_size = dim*(dim+1)//2 # define the strain matrix size

    # Constitutive matrix definition
    C = DefineSymmetricMatrix('C',strain_size,strain_size)

    # Definition of the base functions and derivatives
    impose_partion_of_unity = False
    N,DN = DefineShapeFunctions(nnodes, dim, impose_partion_of_unity)

    ## Gauss weigths definition
    gauss_weight = sympy.Symbol('gauss_weight', positive = True)

    ## Material properties
    rho    = sympy.Symbol('rho', positive = True)   # Density
    mu    = sympy.Symbol('mu', positive = True)     # Dynamic viscosity
    nodal_alpha = DefineVector('alpha', nnodes)           # Resistance term
    alpha_gauss = nodal_alpha.transpose()*N               # Resistance at gauss points
    alpha = alpha_gauss[0]
    dt = sympy.Symbol('dt', positive = True)         # Time increment
    dyn_tau = sympy.Symbol('dyn_tau', positive = True)

    ## Backward differences coefficients
    bdf0 = sympy.Symbol('bdf0')
    bdf1 = sympy.Symbol('bdf1')
    bdf2 = sympy.Symbol('bdf2')
    time_coeff = sympy.Symbol('time_coeff')
    
    ## |-----------------------------------------------|
    ## | START PRIMAL NAVIER-STOKES ELEMENT DEFINITION |
    print("---\n-| NAVIER-STOKES WITH BRINKMAN PENALIZATION ELEMENT\n---")

    ## Unknown fields definition
    v = DefineMatrix('v',nnodes,dim)            # Current step velocity (v(i,j) refers to velocity of node i component j)
    vn = DefineMatrix('vn',nnodes,dim)          # Previous step velocity
    vnn = DefineMatrix('vnn',nnodes,dim)        # 2 previous step velocity
    p = DefineVector('p',nnodes)                # Pressure

    # Forcing definitions
    f = DefineMatrix('f', nnodes, dim)  # Forcing

    # Stress definition
    stress = DefineVector('stress',strain_size)

    # Test functions definition
    w = DefineMatrix('w',nnodes,dim)    # Velocity test function
    q = DefineVector('q',nnodes)        # Pressure test function

    # Compute functions at Gauss points
    v_gauss = v.transpose()*N           # Velocity at gauss points
    p_gauss = p.transpose()*N           # Pressure at gauss points
    f_gauss = f.transpose()*N           # Forcing at gauss points
    w_gauss = w.transpose()*N           # Velocity test function at gauss points
    q_gauss = q.transpose()*N           # Pressure test function at gauss points
    accel_gauss = (bdf0*v + bdf1*vn + bdf2*vnn).transpose()*N # Time derivative term: acceleration at gauss points

    # Derivatives evaluation
    # Gradient
    grad_v = DfiDxj(DN,v)   # Velocity gradient
    grad_p = DfjDxi(DN,p)   # Pressure gradient VERTICAL VECTOR
    grad_w = DfiDxj(DN,w)   # Velocity test function gradient
    grad_q = DfjDxi(DN,q)   # Pressure test function gradient VERTICAL VECTOR

    # Voigt Notation Symmetric Gradient: 1/2*(grad(u)+grad(u)^T)
    grad_sym_voigt_v = grad_sym_voigtform(DN,v)     # Symmetric velocity gradient in Voigt notation
    grad_sym_voigt_w = grad_sym_voigtform(DN,w)     # Symmetric velocity test function gradient of w in Voigt notation

    #Divergence
    div_v = div(DN,v)   # Velocity divergence
    div_w = div(DN,w)   # Velocity test function divergence

    ## BASE GALERKIN FUNCTIONAL RESIDUAL
    rv_galerkin  = -(grad_sym_voigt_w.transpose()*stress) # diffusion term, OBS--> A::B=A_sym::B_sym + A_asym::B_asym, but (grad(u)+grad(u)^T) is sym, so we can use the grad_sym_voigt(w)
    rv_galerkin += -time_coeff*rho*w_gauss.transpose()*accel_gauss
    rv_galerkin +=  div_w*p_gauss # pressure term
    rv_galerkin += -alpha*(w_gauss.transpose()*v_gauss) # resistance (alpha) term
    rv_galerkin +=  rho*w_gauss.transpose()*f_gauss # RHS forcing
    rv_galerkin += -q_gauss*div_v # mass conservation term (divided by rho)
    rv = rv_galerkin # save BASE residual into TOTAL element residual

    ## HANDLE CONVECTION 
    if (convective_term):
        # Definition
        vconv = DefineMatrix('vconv',nnodes,dim)    # Convective velocity 
        # Gauss points
        vconv_gauss = vconv.transpose()*N           # Convective velocity on gauus points
        # Derivatives
        div_vconv = div(DN, vconv)                 # Divergence of the convective velocity
        # CONVECTIVE GALERKIN FUNCTIONAL RESIDUAL
        rv_conv = -rho*w_gauss.transpose()*(grad_v*vconv_gauss) # convection term
        rv += rv_conv # save CONVECTION residual into TOTAL element residual
    # END HANDLE CONVECTION

    ## HANDLE STABILIZATION
    if (stabilization):
        # Parameters definition
        h = sympy.Symbol('h', positive = True)      # Mesh size
        #Stabilization constants definition
        stab_c1 = sympy.Symbol('stab_c1', positive = True) # Diffusion stabilization constant
        stab_c2 = sympy.Symbol('stab_c2', positive = True) # Convection stabilization constant
        stab_c3 = sympy.Symbol('stab_c3', positive = True) # Resistance (alpha) term stabilization constant
        # TAU1 EVALUATION steps
        tau1_denominator = 0.0
        tau1_denominator += time_coeff*rho*dyn_tau/dt # time contribution to tau_1
        tau1_denominator += stab_c1*mu/h**2 # diffusion contribution to tau_1
        tau1_denominator += stab_c3*alpha # resistance contribution to tau_1
        # TAU2 EVALUATION steps
        tau2_factor  = 0.0
        tau2_factor += stab_c3*alpha*h*h # resistance contribution to tau_2
        # Update TAU1 & TAU2 with CONVECTIVE term stabilization
        if (convective_term):
            stab_norm_a = 0.0
            for i in range(0, dim): # evaluate the vconv norm
                stab_norm_a += vconv_gauss[i]**2
            stab_norm_a = sympy.sqrt(stab_norm_a)
            tau1_denominator += stab_c2*rho*stab_norm_a/h # convection contribution to tau_1
            tau2_factor      += stab_c2*rho*stab_norm_a*h # convection contribution to tau_2
        # Definition of TAU1 & TAU2
        tau1 = 1.0/tau1_denominator         # Stabilization parameter 1
        tau2 = mu + tau2_factor/stab_c1     # Stabilization parameter 2
        ##  STABILIZATION functional terms
        # momentum conservation residual
        momentum_residual  =  rho*f_gauss # forcing
        # Keep acceleration independent until the forward or reverse BDF substitution.
        acceleration = DefineMatrix("acceleration", nnodes, dim)
        momentum_residual -= time_coeff*rho*(acceleration.transpose()*N)
        momentum_residual += -grad_p # pressure gradient
        # diffusion eliminates since it involves 2nd order derivatives for 1st order solutions
        momentum_residual += -(alpha)*v_gauss
        if (convective_term):
            momentum_residual += -rho*grad_v*vconv_gauss
        # mass conservation residual
        mass_residual = -div_v
        # Velocity and pressure subscales
        velocity_subscale = tau1*momentum_residual
        pressure_subscale = tau2*mass_residual
        # Integrating primal advection by parts gives both grad(w) * vconv and div(vconv) * w.
        rv_stab  =  velocity_subscale.transpose()*grad_q
        rv_stab += -alpha*velocity_subscale.transpose()*w_gauss # stab resistance residual
        rv_stab +=  pressure_subscale*div_w
        if (convective_term):
            rv_stab += rho*velocity_subscale.transpose()*(grad_w*vconv_gauss) # 1st stab convective residual
            rv_stab += rho*div_vconv*velocity_subscale.transpose()*w_gauss  # 2nd stab convective residual
        rv += rv_stab.xreplace(dict(zip(acceleration, bdf0*v + bdf1*vn + bdf2*vnn)))
    # END HANDLE STABILIZATION

    ## Define DOFs and test function vectors
    dofs = sympy.zeros(nnodes*(dim+1), 1)
    testfunc = sympy.zeros(nnodes*(dim+1), 1)
    for i in range(nnodes):
        # Velocity DOFs and test functions
        for k in range(0,dim):
            dofs[i*(dim+1)+k] = v[i,k]
            testfunc[i*(dim+1)+k] = w[i,k]
        # Pressure DOFs and test functions
        dofs[i*(dim+1)+dim] = p[i,0]
        testfunc[i*(dim+1)+dim] = q[i,0] 

    # COMPUTE RHS AND LHS
    print(f"Computing {dim}D{nnodes}N NS RHS Gauss point contribution\n")
    rhs = Compute_RHS(rv.copy(), testfunc, do_simplifications)
    rhs_out = OutputVector_CollectingFactors(gauss_weight*rhs, "rRHS", mode, assignment_op='+=')
    print(f"Computing {dim}D{nnodes}N NS LHS Gauss point contribution\n")
    SubstituteMatrixValue(rhs, stress, C*grad_sym_voigt_v)
    lhs = Compute_LHS(rhs, testfunc, dofs, do_simplifications) # Compute the LHS (considering stress as C*(B*v) to derive w.r.t. v)
    lhs_out = OutputMatrix_CollectingFactors(gauss_weight*lhs, "rLHS", mode, assignment_op='+=')
    ## Replace the computed RHS and LHS in the template outstring
    outstring = outstring.replace(f"//substitute_lhs_{dim}D{nnodes}N_NS", lhs_out)
    outstring = outstring.replace(f"//substitute_rhs_{dim}D{nnodes}N_NS", rhs_out)
    ## | END PRIMAL NAVIER-STOKES ELEMENT DEFINITION |
    ## |---------------------------------------------|
    
    ## |------------------------------------------------|
    ## | START ADJOINT NAVIER-STOKES ELEMENT DEFINITION |
    print("---\n-| ADJOINT NAVIER-STOKES WITH BRINKMAN PENALIZATION ELEMENT\n---")

    # Unknowns definition
    v_adj   = DefineMatrix('v_adj',nnodes,dim)    # Current step velocity_adj (v_adj(i,j) refers to velocity_adj of node i component j) 
    vn_adj  = DefineMatrix('vn_adj',nnodes,dim)   # Previous step velocity
    vnn_adj = DefineMatrix('vnn_adj',nnodes,dim)  # 2 previous step velocity
    p_adj   = DefineVector('p_adj',nnodes)        # Pressure_adj

    # Forcing_adj definitions
    f_adj = DefineMatrix('f_adj', nnodes, dim)  # Forcing_adj

    # Navier-Stokes convection velocity solution
    v_conv_ns = DefineMatrix('v_conv_ns',nnodes,dim)    # NS velocity solution 

    # NS fucntional derivatives variables
    functional_v = DefineMatrix('functional_v',nnodes,dim)

    # Stress_adj definition
    stress_adj = DefineVector('stress_adj',strain_size)

    # Test functions definition
    w_adj = DefineMatrix('w_adj',nnodes,dim)    # Velocity_adj test function
    q_adj = DefineVector('q_adj',nnodes)        # Pressure_adj test function

    # Compute functions at Gauss points
    v_adj_gauss = v_adj.transpose()*N                       # Velocity_adj at gauss points
    p_adj_gauss = p_adj.transpose()*N                       # Pressure_adj at gauss points
    f_adj_gauss = f_adj.transpose()*N                       # Forcing_adj at gauss points
    functional_v_gauss  = functional_v.transpose()*N        # NS velocity solution at gauss points
    w_adj_gauss = w_adj.transpose()*N                       # Velocity_adj test function at gauss points
    q_adj_gauss = q_adj.transpose()*N                       # Pressure_adj test function at gauss points
    accel_adj_gauss = (bdf0*v_adj + bdf1*vn_adj + bdf2*vnn_adj).transpose()*N # Time derivative term: acceleration at gauss points

    # Derivatives evaluation
    # Gradient
    grad_w_adj = DfiDxj(DN,w_adj)  # Velocity_adj test function gradient
    grad_v_conv_ns  = DfiDxj(DN,v_conv_ns)                # Gradient of the NS velocity solution
    grad_functional_v  = DfiDxj(DN,functional_v)     # Gradient of the NS velocity solution

    # Symmetric Gradient: 1/2*(grad(u)+grad(u)^T)
    grad_sym_functional_v     = 1/2 * (grad_functional_v + grad_functional_v.transpose())
    grad_antisym_functional_v = 1/2 * (grad_functional_v - grad_functional_v.transpose())

    # Voigt Notation Symmetric Gradient: 1/2*(grad(u)+grad(u)^T)
    grad_sym_voigt_v_adj = grad_sym_voigtform(DN,v_adj)   # Symmetric velocity_adj gradient in Voigt notation
    grad_sym_voigt_w_adj = grad_sym_voigtform(DN,w_adj)   # Symmetric velocity_adj test function gradient of w in Voigt notation

    #Divergence
    div_v_adj = div(DN,v_adj)   # Velocity_adj divergence
    div_w_adj = div(DN,w_adj)   # Velocity_adj test function divergence

    ## ADJOINT BASE GALERKIN FUNCTIONAL RESIDUAL
    rv_galerkin_adj  = -(grad_sym_voigt_w_adj.transpose()*stress_adj) # diffusion term, OBS--> A:B=A_sym:B_sym + A_asym:B_asym, but (grad(u)+grad(u)^T) is sym, so we can use the grad_sym_voigt(w)
    rv_galerkin_adj += -time_coeff*rho*w_adj_gauss.transpose()*accel_adj_gauss
    # Use q = +pi (PRESSURE_ADJ) as the primal continuity multiplier.
    # The weak adjoint contains +pi div(w_adj), so the Kratos RHS has a minus sign.
    rv_galerkin_adj -= div_w_adj*p_adj_gauss
    rv_galerkin_adj += -alpha*(w_adj_gauss.transpose()*v_adj_gauss) # resistance (alpha) term
    rv_galerkin_adj +=  rho*w_adj_gauss.transpose()*f_adj_gauss # RHS forcing
    rv_galerkin_adj += -q_adj_gauss*div_v_adj # mass conservation term
    rv_adj = rv_galerkin_adj # save BASE residual into TOTAL element residual

    ## HANDLE ADJOINT FORCING TERMS  
    if (include_functionals):
        # This method is used to evaluate the functional value
        # Functionals Database
        # 0: resistance  : int_{\Omega}{alpha*||u||^2}
        # 1: strain-rate : int_{\Omega}{2*mu*||S||^2} , with S = 1/2*(grad(u)+grad(u)^T) strain-rate tensor
        # 2: vorticity   : int_{\Omega}{2*mu*||R||^2} = int_{\Omega}{mu*||curl(u)||^2} , curl(u) = vorticity vector, R = 1/2*(grad(u)-grad(u)^T) rotation-rate tensor
        # 3: outlet_transport_scalar : int_{\Gamma_{out}}{c}
        # 4: region_transport_scalar: int_{\Omega}{c^2}
        # 5: transport_scalar_diffusion: int_{\Omega}{D\\||grad(u)||^2}
	    # 6: transport_scalar_convection: int_{\Omega}{beta*T*dot(u,grad(T))}
	    # 7: transport_scalar_decay: int_{\Omega}{kT^2}
	    # 8: transport_scalar_source: int_{\Omega}{-Q*T}
        functional_weights = DefineVector('functional_weights', n_functionals) # Weights of the functionals terms
        rv_funct_resistance_adj  = -2.0*alpha*(w_adj_gauss.transpose()*functional_v_gauss)
        rv_funct_strain_rate_adj = -4.0*mu*(sympy.Matrix([DoubleContraction(grad_sym_functional_v, grad_w_adj)]))
        rv_funct_vorticity_adj   = -4.0*mu*(sympy.Matrix([DoubleContraction(grad_antisym_functional_v, grad_w_adj)]))
        rv_adj += functional_weights[0]*rv_funct_resistance_adj + functional_weights[1]*rv_funct_strain_rate_adj + functional_weights[2]*rv_funct_vorticity_adj

    ## HANDLE EVENTUAL TRANSPORT COUPLING TERMS  
    if (transport_coupling):
        # Transport Problem Solution (if only fluid is = 0)
        functional_t     = DefineVector('functional_t',nnodes) # transprot scalar
        functional_t_adj = DefineVector('functional_t_adj',nnodes) # transport scalar
        t_ConvCoeff = DefineVector('t_ConvCoeff', nnodes) # convection coefficient for transport coupling
        # Temperature at gauss points
        functional_t_gauss = functional_t.transpose()*N # t at gauss points
        functional_t_adj_gauss = functional_t_adj.transpose()*N # t_adj at gauss points
        t_ConvCoeff_gauss = t_ConvCoeff.transpose()*N # convection coefficient for transport coupling at gauss points
        # Temperature Gradient
        grad_functional_t     = DfjDxi(DN,functional_t)      # Temperature gradient VERTICAL VECTOR
        # Residual evaluation
        rv_transport_coupling_adj = -t_ConvCoeff_gauss*(w_adj_gauss.transpose()*(grad_functional_t*functional_t_adj_gauss))
        rv_adj += rv_transport_coupling_adj

        # HANDLE ADJOINT FORCING TERMS  
        if (include_functionals):
            rv_funct_transport_convection_adj = -t_ConvCoeff_gauss * functional_t_gauss * (grad_functional_t.transpose()*w_adj_gauss)
            rv_adj += functional_weights[6]*rv_funct_transport_convection_adj
    
    ## HANDLE ADJOINT CONVECTION 
    if (convective_term):
        mesh_velocity = DefineMatrix("mesh_velocity", nnodes, dim)
        relative_velocity = v_conv_ns - mesh_velocity
        relative_gauss = relative_velocity.transpose()*N
        # Keep the derivative on the test function in the weak adjoint advection term.
        rv_conv_adj   = -rho*(v_adj_gauss.transpose()*(grad_w_adj*relative_gauss))
        # Linearizing the advecting velocity gives the reaction term rho * grad(U)^T * v_adj.
        rv_conv_adj  += -rho*(w_adj_gauss.transpose()*(grad_v_conv_ns.transpose()*v_adj_gauss))
        rv_adj += rv_conv_adj # save CONVECTION residual into TOTAL element residual
    # END HANDLE CONVECTION

    # Differentiate the original ASGS weak residual, not the Picard LHS.
    # Use the same q = +pi in ASGS, giving +grad(pi) in the primal test operator.
    # The pressure variation dp = -q_adj independently sets the continuity row sign.
    # The objective load already appears in the Galerkin part above.
    if stabilization:
        eps = sympy.Symbol("eps")
        # At time n, only bdf0*u_n varies in the current acceleration.
        perturb = dict(zip(acceleration, acceleration + eps*bdf0*w_adj))
        perturb.update(zip(w, v_adj))
        perturb.update(zip(q, p_adj))
        perturb.update(zip(p, p - eps*q_adj))
        perturb.update(zip(v, v_conv_ns + eps*w_adj))
        if convective_term:
            perturb.update(zip(vconv, relative_velocity + eps*w_adj))
            # Differentiate the norm separately to handle stagnation without
            # regularizing the primal. Use the zero subgradient at zero speed.
            speed = sympy.Symbol("speed", nonnegative=True)
            inverse_speed = sympy.Symbol("inverse_speed", nonnegative=True)
            d_speed = inverse_speed * (relative_gauss.dot(w_adj_gauss))
            perturb[stab_norm_a] = speed + eps*d_speed

        varied_stab = rv_stab.xreplace(perturb)
        rv_adj += varied_stab.diff(eps).subs(eps, 0)

        # The same variation enters the accelerations at n+1 and n+2.
        # In reverse time their primal velocities and multipliers are in buffer 1 and 2.
        # The Galerkin mass terms are already in accel_adj_gauss above.
        for coeff, future_u, future_z, future_pi in (
            (bdf1, vn, vn_adj, DefineVector("pn_adj", nnodes)),
            (bdf2, vnn, vnn_adj, DefineVector("pnn_adj", nnodes)),
        ):
            history = dict(zip(acceleration, acceleration + eps*coeff*w_adj))
            history.update(zip(w, future_z))
            history.update(zip(q, future_pi))
            if convective_term:
                history.update(zip(vconv, future_u - mesh_velocity))
            rv_adj += rv_stab.xreplace(history).diff(eps).subs(eps, 0)

        # At zero variation the adjoint-weighted ASGS form is the negative
        # of S (Kratos RHS convention). Differentiate after interpolation,
        # holding the state, adjoint and quadrature fixed. Each column includes N_i.
        stabilization_form = -varied_stab[0].subs(eps, 0)
        sensitivity = sympy.Matrix([stabilization_form.diff(ai) for ai in nodal_alpha])
        sensitivity_out = OutputVector_CollectingFactors(
            gauss_weight*sensitivity, "rOutput", mode, assignment_op="+=")
    else:
        sensitivity_out = ""
    outstring = outstring.replace(
        f"//substitute_sensitivity_{dim}D{nnodes}N", sensitivity_out)

    ## Define DOFs and test function vectors
    dofs = sympy.zeros(nnodes*(dim+1), 1)
    testfunc = sympy.zeros(nnodes*(dim+1), 1)
    for i in range(nnodes):
        # Velocity DOFs and test functions
        for k in range(0,dim):
            dofs[i*(dim+1)+k] = v_adj[i,k]
            testfunc[i*(dim+1)+k] = w_adj[i,k]
        # Pressure DOFs and test functions
        dofs[i*(dim+1)+dim] = p_adj[i,0]
        testfunc[i*(dim+1)+dim] = q_adj[i,0] 

    # COMPUTE RHS AND LHS
    print(f"Computing {dim}D{nnodes}N ADJ-NS RHS Gauss point contribution\n")
    rhs_adj = Compute_RHS(rv_adj.copy(), testfunc, do_simplifications)
    rhs_adj_out = OutputVector_CollectingFactors(gauss_weight*rhs_adj, "rRHS", mode, assignment_op='+=')
    print(f"Computing {dim}D{nnodes}N ADJ-NS LHS Gauss point contribution\n")
    SubstituteMatrixValue(rhs_adj, stress_adj, C*grad_sym_voigt_v_adj)
    lhs_adj = Compute_LHS(rhs_adj, testfunc, dofs, do_simplifications) # Compute the LHS (considering stress as C*(B*v) to derive w.r.t. v)
    lhs_adj_out = OutputMatrix_CollectingFactors(gauss_weight*lhs_adj, "rLHS", mode, assignment_op='+=')
    ## Replace the computed RHS and LHS in the template outstring
    outstring = outstring.replace(f"//substitute_lhs_{dim}D{nnodes}N_ADJ_NS", lhs_adj_out)
    outstring = outstring.replace(f"//substitute_rhs_{dim}D{nnodes}N_ADJ_NS", rhs_adj_out)
    ## | END ADJOINT NAVIER-STOKES ELEMENT DEFINITION |
    ## |----------------------------------------------|

if "//substitute_" in outstring:
    raise RuntimeError("Unresolved element kernels")
output_file.write_text(outstring)
