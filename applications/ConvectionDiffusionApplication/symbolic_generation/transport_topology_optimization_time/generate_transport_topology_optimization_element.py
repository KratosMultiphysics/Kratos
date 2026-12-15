from pathlib import Path
import sympy
from KratosMultiphysics import *
from KratosMultiphysics.sympy_fe_utilities import *

# One primal transport form generates the theta-method residual, its
# variational adjoint and the nodal design and velocity derivatives.
mode = "c"
do_simplifications = False

directory = Path(__file__).resolve().parent
outstring = (directory / "transport_topology_optimization_element_template.cpp").read_text()
output_filename = directory / "transport_topology_optimization_element.cpp"

convective_term = True # Convective Term
stabilization   = True # Include Stabilization
include_functionals = True # Include Functional Terms in the Adjoint Source Term Term
n_functionals = 20 # Number of implemented functionals

## PROBLEM DIMENSION & N° nodes per element definition
# dim_vector    = [2,3]
# nnodes_vector = [(dim + 1) for dim in dim_vector]
dim_vector = [2, 2, 3]
nnodes_vector = [3, 4, 4] # tria, quad, tet

## ITERATE OVER (dim, nnodes_x_el) couples
for dim, nnodes in zip(dim_vector, nnodes_vector):

    # Definition of the base functions and derivatives
    impose_partion_of_unity = False
    N,DN = DefineShapeFunctions(nnodes, dim, impose_partion_of_unity)

    ## Gauss weigths definition
    gauss_weight = sympy.Symbol('gauss_weight', positive = True)

    ## Material properties
    Conductivity       = DefineVector('D',nnodes)    # Conductivity
    Conductivity_gauss = Conductivity.transpose()*N  # Conductivity at gauss points

    Decay        = DefineVector('k',nnodes)    # Decay Factor
    Decay_gauss  = Decay.transpose()*N  # Decay Factor at gauss points

    ConvCoeff        = DefineVector('c',nnodes)    # convection coefficient
    ConvCoeff_gauss  = ConvCoeff.transpose()*N  # convection coefficient at gauss points

    dt = sympy.Symbol('dt', positive = True)         # Time increment
    dyn_tau = sympy.Symbol('dyn_tau', positive = True)

    ## Time Inntegration coefficients
    theta = sympy.Symbol('theta')
    time_coeff = sympy.Symbol('time_coeff')
    
    ## |-----------------------------------------------|
    ## | START PRIMAL TOP. OPT. TRANSPORT ELEMENT DEFINITION |
    print("---\n-| FLUID TOPOLOGY OPTIMIZATION TRANSPORT ELEMENT\n---")

    # Unknowns definition
    t  = DefineVector('t',nnodes)       # transport_scalar
    tn = DefineVector('tn',nnodes)      # Previous step transport_scalar
    time_der_t = 1.0/dt*(t-tn)          # transport scalar time derivative
    theta_t = theta*t + (1.0-theta)*tn  # transport scalar at theta time

    # Source Term definitions
    f  = DefineVector('source', nnodes)  # Source Term
    fn = DefineVector('sourcen', nnodes) # Previous step Source Term
    theta_f = theta*f + (1.0-theta)*fn   # Source term at theta time

    # Test functions definition
    q = DefineVector('q',nnodes)        # transport_scalar test function

    # Compute functions at Gauss points
    t_gauss  = t.transpose()*N                  # transport_scalar at gauss points
    tn_gauss = tn.transpose()*N                 # transport_scalar at gauss points
    f_gauss  = f.transpose()*N                  # Source Term at gauss points
    fn_gauss = fn.transpose()*N                 # Source Term at gauss points
    q_gauss  = q.transpose()*N                  # transport_scalar test function at gauss points
    time_der_t_gauss = time_der_t.transpose()*N # transport scalar time derivative at gauss points
    theta_t_gauss = theta_t.transpose()*N       # transport scalar at theta time at gauss points
    theta_f_gauss = theta_f.transpose()*N       # source term at theta time at gauss points

    # Derivatives evaluation
    # Gradient
    grad_t = DfjDxi(DN,t)   # transport_scalar gradient VERTICAL VECTOR
    grad_q = DfjDxi(DN,q)   # transport_scalar test function gradient VERTICAL VECTOR
    grad_theta_t = DfjDxi(DN,theta_t)     # transport_scalar at theta time test function gradient VERTICAL VECTOR

    ## BASE GALERKIN FUNCTIONAL RESIDUAL
    rv_time_derivative = -time_coeff*ConvCoeff_gauss*(q_gauss.transpose()*time_der_t_gauss)
    rv_conductivity  = -Conductivity_gauss*(grad_q.transpose()*grad_theta_t)  # diffusion term
    rv_source =  q_gauss.transpose()*theta_f_gauss # RHS Source Term
    rv_decay = -Decay_gauss*(q_gauss.transpose()*theta_t_gauss) # reaction term
    rv = rv_time_derivative + rv_conductivity + rv_source + rv_decay # save BASE residual into TOTAL element residual

    ## HANDLE CONVECTION 
    if (convective_term):
        # Definition
        vconv = DefineMatrix('vconv',nnodes,dim)    # Convective velocity 
        # Gauss points
        vconv_gauss = vconv.transpose()*N           # Convective velocity on gauss points
        # CONVECTIVE GALERKIN FUNCTIONAL RESIDUAL
        rv_conv = -ConvCoeff_gauss*(q_gauss.transpose()*(vconv_gauss.transpose()*grad_theta_t)) # convective term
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
        tau1_denominator += time_coeff*ConvCoeff_gauss[0]*dyn_tau/dt # time contribution to tau_1
        tau1_denominator += stab_c1*Conductivity_gauss[0]/h**2 # diffusion contribution to tau_1
        tau1_denominator += stab_c3*Decay_gauss[0] # decay contribution to tau_1
        # Update TAU1 with CONVECTIVE term stabilization
        if (convective_term):
            stab_norm_a = 0.0
            for i in range(0, dim): # evaluate the vconv norm
                stab_norm_a += vconv_gauss[i]**2
            stab_norm_a = sympy.sqrt(stab_norm_a)
            tau1_denominator += stab_c2*abs(ConvCoeff_gauss[0])*stab_norm_a/h # convection contribution to tau_1
        # Definition of TAU1 & TAU2
        tau1 = 1.0/tau1_denominator         # Stabilization parameter 1
        ##  STABILIZATION functional terms
        # mass conservation residual
        mass_residual  = theta_f_gauss # Source Term
        mass_residual += -time_coeff*ConvCoeff_gauss*time_der_t_gauss # time derivative factor
        mass_residual += -Decay_gauss*theta_t_gauss # Decay_gauss factor
        # eliminates diffusion involving 2nd order derivatives for 1st order solutions
        if (convective_term):
            mass_residual += -ConvCoeff_gauss*vconv_gauss.transpose()*grad_theta_t # convective term
        # transport_scalar subscales
        transport_scalar_subscale = tau1*mass_residual
        # ASGS stabilization
        # some of the terms in rv_stab are taken with sign (+) since they derive from an integration by parts 
        rv_stab = -Decay_gauss*q_gauss.transpose()*transport_scalar_subscale # stab decay residual
        if (convective_term):
            rv_stab += ConvCoeff_gauss*transport_scalar_subscale*vconv_gauss.transpose()*grad_q # stab convection
        rv += rv_stab # save STABILIZATION residual into TOTAL element residual
    # END HANDLE STABILIZATION

    ## Define DOFs and test function vectors
    dofs = sympy.zeros(nnodes, 1)
    testfunc = sympy.zeros(nnodes, 1)
    for i in range(nnodes):
        # transport_scalar DOFs and test functions
        dofs[i] = t[i,0]
        testfunc[i] = q[i,0]

    # COMPUTE RHS AND LHS
    print(f"Computing {dim}D{nnodes}N T RHS Gauss point contribution\n")
    rhs = Compute_RHS(rv.copy(), testfunc, do_simplifications)
    rhs_out = OutputVector_CollectingFactors(gauss_weight*rhs, "rRHS", mode, assignment_op='+=')
    print(f"Computing {dim}D{nnodes}N T LHS Gauss point contribution\n")
    lhs = Compute_LHS(rhs, testfunc, dofs, do_simplifications) # Compute the LHS (considering stress as C*(B*v) to derive w.r.t. v)
    lhs_out = OutputMatrix_CollectingFactors(gauss_weight*lhs, "rLHS", mode, assignment_op='+=')
    # print(OutputMatrix_CollectingFactors(lhs,"lhs",mode))
    ## Replace the computed RHS and LHS in the template outstring
    outstring = outstring.replace(f"//substitute_lhs_{dim}D{nnodes}N_T", lhs_out)
    outstring = outstring.replace(f"//substitute_rhs_{dim}D{nnodes}N_T", rhs_out)
    ## | END PRIMAL TOP. OPT. TRANSPORT ELEMENT DEFINITION |
    ## |---------------------------------------------|
    
    ## |------------------------------------------------|
    ## | START ADJOINT TOP. OPT. TRANSPORT ELEMENT DEFINITION |
    print("---\n-| ADJOINT FLUID TOPOLOGY OPTIMIZATION TRANSPORT ELEMENT\n---")

    # Unknowns definition
    t_adj = DefineVector("t_adj", nnodes)
    tn_adj = DefineVector("tn_adj", nnodes)
    q_adj = DefineVector("q_adj", nnodes)
    q_adj_gauss = q_adj.transpose()*N
    grad_q_adj = DfjDxi(DN, q_adj)
    vconv_adj = DefineMatrix("vconv_adj", nnodes, dim)
    next_velocity = DefineMatrix("next_velocity", nnodes, dim)
    next_weight = sympy.Symbol("next_weight")
    eps = sympy.Symbol("eps")

    # Differentiate the primal weak form, including ASGS, with its test
    # function set to the multiplier. T_n enters R_n and R_(n+1).
    def variation(state, multiplier, velocity):
        substitutions = dict(zip(q, multiplier))
        substitutions.update(zip(state, state + eps*q_adj))
        if convective_term:
            substitutions.update(zip(vconv, velocity))
        return rv.xreplace(substitutions).diff(eps).subs(eps, 0)

    rv_adj = variation(t, t_adj, vconv_adj)
    rv_adj += time_coeff * next_weight * variation(tn, tn_adj, next_velocity)
    rv_adj += q_adj_gauss * (DefineVector("source_adj", nnodes).transpose()*N)

    # The objective load is outside the primal stabilization.
    if (include_functionals):
        # Functionals Database
        # 0: resistance  : int_{\Omega}{alpha*||u||^2}
        # 1: strain-rate : int_{\Omega}{2*mu*||S||^2} , with S = 1/2*(grad(u)+grad(u)^T) strain-rate tensor
        # 2: vorticity   : int_{\Omega}{2*mu*||R||^2} = int_{\Omega}{mu*||curl(u)||^2} , curl(u) = vorticity vector, R = 1/2*(grad(u)-grad(u)^T) rotation-rate tensor
        # 3: outlet_transport_scalar : int_{\Gamma_{out}}{c}
        # 4: focus region integral of (T - target)^2
        # 5: transport_scalar_diffusion: int_{\Omega}{D\\||grad(u)||^2}
	    # 6: transport_scalar_convection: int_{\Omega}{beta*T*dot(u,grad(T))}
	    # 7: transport_scalar_decay: int_{\Omega}{kT^2}
	    # 8: transport_scalar_source: int_{\Omega}{-Q*T}
        # Source Term definitions
        functional_weights = DefineVector('functional_weights', n_functionals) # Weights of the functionals terms

        # Differentiate the same interpolated fields as the objective processes.
        # The source functional uses the current source, not its theta average.
        opt_t = DefineVector("opt_t", nnodes)
        focus = DefineVector("focus", nnodes)
        functional_t = DefineVector("functional_t", nnodes)
        functional_v = DefineMatrix("functional_v", nnodes, dim)
        functional_t_gauss = functional_t.transpose()*N
        functional_v_gauss = functional_v.transpose()*N
        grad_functional_t = DfjDxi(DN, functional_t)

        rv_funct_region_transport_scalar = -2*(focus.transpose()*N)*(opt_t.transpose()*N)*q_adj_gauss
        rv_funct_transport_scalar_diffusion = -2*Conductivity_gauss*(grad_q_adj.transpose()*grad_functional_t)
        rv_funct_transport_scalar_convection = -ConvCoeff_gauss*(
            q_adj_gauss*(functional_v_gauss.transpose()*grad_functional_t)
            + functional_t_gauss*(functional_v_gauss.transpose()*grad_q_adj))
        rv_funct_transport_scalar_decay = -2*Decay_gauss*q_adj_gauss*functional_t_gauss
        rv_funct_transport_scalar_source = f_gauss*q_adj_gauss
        rv_funct_transport_scalar_1st_order_decay = -Decay_gauss*q_adj_gauss

        rv_adj += functional_weights[4]*rv_funct_region_transport_scalar
        rv_adj += functional_weights[5]*rv_funct_transport_scalar_diffusion
        rv_adj += functional_weights[6]*rv_funct_transport_scalar_convection
        rv_adj += functional_weights[7]*rv_funct_transport_scalar_decay
        rv_adj += functional_weights[8]*rv_funct_transport_scalar_source
        rv_adj += functional_weights[9]*rv_funct_transport_scalar_1st_order_decay
    
    # Integrate the four partials of the adjoint-weighted primal residual.
    # Galerkin and ASGS share the same theta state and quadrature. The design
    # source is set before the first clone, so both source levels vary.
    form = rv[0].xreplace(dict(zip(q, t_adj)))
    if stabilization and convective_term:
        # Keep |c| and |u| independent during differentiation, then apply
        # their chain rules with the zero subgradient at stagnation.
        abs_c, sign_c, speed, inverse_speed = sympy.symbols("abs_c sign_c speed inverse_speed")
        form = form.xreplace({abs(ConvCoeff_gauss[0]): abs_c, stab_norm_a: speed})
    partials = sympy.zeros(nnodes, 4)
    for i in range(nnodes):
        partials[i,0] = -form.diff(Conductivity[i])
        partials[i,1] = -form.diff(Decay[i])
        partials[i,2] = -form.diff(ConvCoeff[i])
        if stabilization and convective_term:
            partials[i,2] -= form.diff(abs_c)*sign_c*N[i]
        partials[i,3] = -form.diff(f[i]) - form.diff(fn[i])
    outstring = outstring.replace(f"//substitute_partials_{dim}D{nnodes}N",
        OutputMatrix_CollectingFactors(gauss_weight*partials, "rPartials", mode, assignment_op="+="))

    # The fluid element already contains the current Galerkin convection
    # term and the Gauss-point velocity derivative of the convection
    # objective. Only the theta correction and ASGS variation are missing.
    correction = sympy.zeros(nnodes, dim)
    if convective_term:
        current = rv_conv[0].xreplace(dict(zip(q, t_adj))).subs(theta, 1)
        for i in range(nnodes):
            for d in range(dim):
                correction[i,d] = (form-current).diff(vconv[i,d])
                if stabilization:
                    correction[i,d] += form.diff(speed)*inverse_speed*vconv_gauss[d]*N[i]
    outstring = outstring.replace(f"//substitute_velocity_{dim}D{nnodes}N",
        OutputMatrix_CollectingFactors(gauss_weight*correction, "rVelocity", mode, assignment_op="+="))

    ## Define DOFs and test function vectors
    dofs = sympy.zeros(nnodes, 1)
    testfunc = sympy.zeros(nnodes, 1)
    for i in range(nnodes):
        # transport_scalar adj DOFs and test functions
        dofs[i] = t_adj[i,0]
        testfunc[i] = q_adj[i,0] 

    # COMPUTE RHS AND LHS
    print(f"Computing {dim}D{nnodes}N ADJ-T RHS Gauss point contribution\n")
    rhs_adj = Compute_RHS(rv_adj.copy(), testfunc, do_simplifications)
    rhs_adj_out = OutputVector_CollectingFactors(gauss_weight*rhs_adj, "rRHS", mode, assignment_op='+=')
    print(f"Computing {dim}D{nnodes}N ADJ-T LHS Gauss point contribution\n")
    lhs_adj = Compute_LHS(rhs_adj, testfunc, dofs, do_simplifications) # Compute the LHS
    lhs_adj_out = OutputMatrix_CollectingFactors(gauss_weight*lhs_adj, "rLHS", mode, assignment_op='+=')
    # print(OutputMatrix_CollectingFactors(lhs,"lhs",mode))
    ## Replace the computed RHS and LHS in the template outstring
    outstring = outstring.replace(f"//substitute_lhs_{dim}D{nnodes}N_ADJ_T", lhs_adj_out)
    outstring = outstring.replace(f"//substitute_rhs_{dim}D{nnodes}N_ADJ_T", rhs_adj_out)
    ## | END ADJOINT TOP. OPT. TRANSPORT ELEMENT DEFINITION |
    ## |----------------------------------------------|

## Write the modified template
output_filename.write_text(outstring)
