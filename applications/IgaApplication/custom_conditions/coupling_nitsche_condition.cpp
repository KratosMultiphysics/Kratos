//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ricky Aristio
//                   

// System includes

// External includes

// Project includes
#include "custom_conditions/coupling_nitsche_condition.h"

namespace Kratos
{
    ///@name Initialize Functions
    ///@{

    void CouplingNitscheCondition::CalculateKinematics(
        IndexType IntegrationPointIndex,
        KinematicVariables& rKinematicVariables,
        const Matrix& rShapeFunctionGradientValues,
        const ConfigurationType& rConfiguration,
        const PatchType& rPatch
    )
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        // pass/call this ShapeFunctionsLocalGradients[pnt]
        const SizeType dimension = r_geometry.WorkingSpaceDimension();
        const SizeType number_of_nodes = r_geometry.size();
        Vector g1 = ZeroVector(dimension);
        Vector g2 = ZeroVector(dimension);

        Vector current_displacement_total = ZeroVector(dimension*(GetGeometry().GetGeometryPart(0).size()+GetGeometry().GetGeometryPart(1).size()));
        Vector current_displacement = ZeroVector(dimension*number_of_nodes);

        if (rConfiguration==ConfigurationType::Current) GetValuesVector(current_displacement_total);

        if (rPatch==PatchType::Master)
        {
            for (SizeType i=0;i<dimension*number_of_nodes;++i){
                current_displacement[i] = current_displacement_total[i];
            }
        }
        else
        {
            for (SizeType i=0;i<dimension*number_of_nodes;++i){
                current_displacement[i] = current_displacement_total[i+GetGeometry().GetGeometryPart(0).size()*3];
            }
        }

        for (SizeType i=0;i<number_of_nodes;++i){
            g1[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*dimension]) * rShapeFunctionGradientValues(i, 0);
            g1[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[(i*dimension)+1]) * rShapeFunctionGradientValues(i, 0);
            g1[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[(i*dimension)+2]) * rShapeFunctionGradientValues(i, 0);

            g2[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*dimension]) * rShapeFunctionGradientValues(i, 1);
            g2[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[(i*dimension)+1]) * rShapeFunctionGradientValues(i, 1);
            g2[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[(i*dimension)+2]) * rShapeFunctionGradientValues(i, 1);
        }

        rKinematicVariables.a1 = g1;
        rKinematicVariables.a2 = g2;

        //not-normalized base vector 3
        MathUtils<double>::CrossProduct(rKinematicVariables.a3_tilde, rKinematicVariables.a1, rKinematicVariables.a2);

        //differential area dA
        rKinematicVariables.dA = norm_2(rKinematicVariables.a3_tilde);

        //base vector 3 normalized
        noalias(rKinematicVariables.a3) = rKinematicVariables.a3_tilde / rKinematicVariables.dA;

        //GetCovariantMetric
        rKinematicVariables.a_ab_covariant[0] = pow(rKinematicVariables.a1[0], 2) + pow(rKinematicVariables.a1[1], 2) + pow(rKinematicVariables.a1[2], 2);
        rKinematicVariables.a_ab_covariant[1] = pow(rKinematicVariables.a2[0], 2) + pow(rKinematicVariables.a2[1], 2) + pow(rKinematicVariables.a2[2], 2);
        rKinematicVariables.a_ab_covariant[2] = rKinematicVariables.a1[0] * rKinematicVariables.a2[0] + rKinematicVariables.a1[1] * rKinematicVariables.a2[1] + rKinematicVariables.a1[2] * rKinematicVariables.a2[2];

        //Compute the tangent and  the normal to the boundary vector
        array_1d<double, 3> local_tangent;
        GetGeometry().GetGeometryPart(GeometryPart).Calculate(LOCAL_TANGENT, local_tangent);

        rKinematicVariables.t = local_tangent[0]*g1 + local_tangent[1]*g2;
        MathUtils<double>::CrossProduct(rKinematicVariables.n, rKinematicVariables.t, rKinematicVariables.a3_tilde);

        // transform the normal into the contavariant basis
        rKinematicVariables.n_covariant[0] = rKinematicVariables.a1[0]*rKinematicVariables.n[0]/norm_2(rKinematicVariables.n) + rKinematicVariables.a1[1]*rKinematicVariables.n[1]/norm_2(rKinematicVariables.n) + rKinematicVariables.a1[2]*rKinematicVariables.n[2]/norm_2(rKinematicVariables.n);
        rKinematicVariables.n_covariant[1] = rKinematicVariables.a2[0]*rKinematicVariables.n[0]/norm_2(rKinematicVariables.n) + rKinematicVariables.a2[1]*rKinematicVariables.n[1]/norm_2(rKinematicVariables.n) + rKinematicVariables.a2[2]*rKinematicVariables.n[2]/norm_2(rKinematicVariables.n);

        // tangent components, normalized by the physical tangent norm |t|
        const double t_physical_norm = norm_2(rKinematicVariables.t);
        rKinematicVariables.t_contravariant[0] = local_tangent[0] / t_physical_norm;
        rKinematicVariables.t_contravariant[1] = local_tangent[1] / t_physical_norm;
        rKinematicVariables.t_covariant[0] = (rKinematicVariables.a_ab_covariant[0] * local_tangent[0] + rKinematicVariables.a_ab_covariant[2] * local_tangent[1]) / t_physical_norm;
        rKinematicVariables.t_covariant[1] = (rKinematicVariables.a_ab_covariant[2] * local_tangent[0] + rKinematicVariables.a_ab_covariant[1] * local_tangent[1]) / t_physical_norm;

        if (Is(IgaFlags::FIX_ROTATION_X))
        {
            Matrix H = ZeroMatrix(3, 3);
            CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod()), rConfiguration, rPatch);

            rKinematicVariables.b_ab_covariant[0] = H(0, 0) * rKinematicVariables.a3[0] + H(1, 0) * rKinematicVariables.a3[1] + H(2, 0) * rKinematicVariables.a3[2];
            rKinematicVariables.b_ab_covariant[1] = H(0, 1) * rKinematicVariables.a3[0] + H(1, 1) * rKinematicVariables.a3[1] + H(2, 1) * rKinematicVariables.a3[2];
            rKinematicVariables.b_ab_covariant[2] = H(0, 2) * rKinematicVariables.a3[0] + H(1, 2) * rKinematicVariables.a3[1] + H(2, 2) * rKinematicVariables.a3[2];
        }
    }

    void CouplingNitscheCondition::CalculateDerivativesTangentNormal(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rDerivativeTangent,
        array_1d<double, 2>& rDerivativeNormal, 
        const KinematicVariables& rReferenceKinematic,
        const PatchType& rPatch
    )
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        // pass/call this ShapeFunctionsLocalGradients[pnt]
        const SizeType number_of_nodes = r_geometry.size();

        // local tangent ds^a/dtau and its derivative (tau: parameter of the trimming curve)
        array_1d<double, 3> local_tangent = ZeroVector(3); //s^alpha
        GetGeometry().GetGeometryPart(GeometryPart).Calculate(LOCAL_TANGENT, local_tangent);

        array_1d<double, 3> derivative_local_tangent = ZeroVector(3);
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry.IntegrationPoints();
        derivative_local_tangent[0] = integration_points[IntegrationPointIndex][0];
        GetGeometry().GetGeometryPart(GeometryPart).Calculate(DERIVATIVE_LOCAL_TANGENT, derivative_local_tangent);

        // second derivatives of the reference position
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);
        for (SizeType i = 0; i < number_of_nodes; ++i)
        {
            A1_1[0] += (r_geometry.GetPoint(i).X0()) * r_DDN_DDe(i, 0);
            A1_1[1] += (r_geometry.GetPoint(i).Y0()) * r_DDN_DDe(i, 0);
            A1_1[2] += (r_geometry.GetPoint(i).Z0()) * r_DDN_DDe(i, 0);

            A1_2[0] += (r_geometry.GetPoint(i).X0()) * r_DDN_DDe(i, 1);
            A1_2[1] += (r_geometry.GetPoint(i).Y0()) * r_DDN_DDe(i, 1);
            A1_2[2] += (r_geometry.GetPoint(i).Z0()) * r_DDN_DDe(i, 1);

            A2_2[0] += (r_geometry.GetPoint(i).X0()) * r_DDN_DDe(i, 2);
            A2_2[1] += (r_geometry.GetPoint(i).Y0()) * r_DDN_DDe(i, 2);
            A2_2[2] += (r_geometry.GetPoint(i).Z0()) * r_DDN_DDe(i, 2);
        }

        // dt/dtau with t = s^a a_a
        array_1d<double,3> dt_dtau = derivative_local_tangent[0]*rReferenceKinematic.a1 + derivative_local_tangent[1]*rReferenceKinematic.a2
            + local_tangent[0]*local_tangent[0]*A1_1
            + 2.0*local_tangent[0]*local_tangent[1]*A1_2
            + local_tangent[1]*local_tangent[1]*A2_2;

        // derivative of the unit tangent
        array_1d<double,3> y_tau = rReferenceKinematic.t; // physical curve first derivative
        array_1d<double,3> y_tautau = dt_dtau; // physical curve second derivative

        double y_tau_norm = norm_2(y_tau);
        array_1d<double,3> t_hat = y_tau / y_tau_norm; // physical unit tangent

        double t_dot_ytt = inner_prod(t_hat, y_tautau);
        array_1d<double,3> t_tau = (y_tautau - t_dot_ytt * t_hat) / y_tau_norm; //tau is an auxiliary curvlinear direction

        // d(a3_tilde)/dtau with a3_tilde = a1 x a2
        array_1d<double,3> da1_dtau = local_tangent[0]*A1_1 + local_tangent[1]*A1_2;
        array_1d<double,3> da2_dtau = local_tangent[0]*A1_2 + local_tangent[1]*A2_2;
        array_1d<double,3> da3_tilde_dtau_1, da3_tilde_dtau_2;
        MathUtils<double>::CrossProduct(da3_tilde_dtau_1, da1_dtau, rReferenceKinematic.a2);
        MathUtils<double>::CrossProduct(da3_tilde_dtau_2, rReferenceKinematic.a1, da2_dtau);
        array_1d<double,3> da3_tilde_dtau = da3_tilde_dtau_1 + da3_tilde_dtau_2;

        double a3_dot_da3_tilde_dtau = inner_prod(rReferenceKinematic.a3, da3_tilde_dtau);
        array_1d<double,3> a3_tau = (da3_tilde_dtau - a3_dot_da3_tilde_dtau * rReferenceKinematic.a3) / norm_2(rReferenceKinematic.a3_tilde);

        // (t),_arclength or (t),t and (n),_arclength or (n),t
        array_1d<double,3> dt_arclen = t_tau / y_tau_norm;
        array_1d<double,3> da3_arclen = a3_tau / y_tau_norm; // d/ds = (d/dtau) / |dX/dtau|
        array_1d<double,3> dn_arclen = ZeroVector(3);
        array_1d<double,3> term1, term2;
        MathUtils<double>::CrossProduct(term1, dt_arclen, rReferenceKinematic.a3);
        MathUtils<double>::CrossProduct(term2, t_hat, da3_arclen); 
        dn_arclen = term1 + term2;

        // covariant components: project onto a1, a2
        rDerivativeTangent[0] = inner_prod(dt_arclen, rReferenceKinematic.a1); // (t_1),t
        rDerivativeTangent[1] = inner_prod(dt_arclen, rReferenceKinematic.a2); // (t_2),t
        rDerivativeNormal[0] = inner_prod(dn_arclen, rReferenceKinematic.a1); // (n_1),t
        rDerivativeNormal[1] = inner_prod(dn_arclen, rReferenceKinematic.a2); // (n_2),t
    }

    void CouplingNitscheCondition::CalculateFirstVariationT1(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,
        const KinematicVariables& rKinematicVariables,   
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> local_tangent;
        GetGeometry().GetGeometryPart(GeometryPart).Calculate(LOCAL_TANGENT, local_tangent); //CHECK THIS nonlinear

        // T1 = n_tilde / |n_tilde| with n_tilde = t x a3_tilde (rT1 is already normalized)
        array_1d<double, 3> n_tilde_cross;
        MathUtils<double>::CrossProduct(n_tilde_cross, rKinematicVariables.t, rKinematicVariables.a3_tilde);
        double line_tangent = norm_2(n_tilde_cross);
        array_1d<double, 3> tangent = rT1;

        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> first_variation_tangent_tilde_t2;
            first_variation_tangent_tilde_t2.clear();
            array_1d<double, 3> first_variation_tangent_tilde_t3;
            first_variation_tangent_tilde_t3.clear();
            array_1d<double, 3> first_variation_tangent_tilde;
            first_variation_tangent_tilde.clear();
            double line_first_variation_tangent;

            array_1d<double, 3> a1_r;
            array_1d<double, 3> a2_r;
            a1_r.clear();
            a2_r.clear();
            a1_r[dirr] = r_DN_De(kr, 0);
            a2_r[dirr] = r_DN_De(kr, 1);

            array_1d<double, 3> term_1_t3;
            MathUtils<double>::CrossProduct(term_1_t3, a1_r, rKinematicVariables.a2);
            array_1d<double, 3> term_2_t3;
            MathUtils<double>::CrossProduct(term_2_t3, rKinematicVariables.a1, a2_r);
            first_variation_tangent_tilde_t3 = term_1_t3 + term_2_t3;

            first_variation_tangent_tilde_t2 = local_tangent[0]*a1_r + local_tangent[1]*a2_r; 

            array_1d<double, 3> term_1;
            MathUtils<double>::CrossProduct(term_1, first_variation_tangent_tilde_t2, rKinematicVariables.a3_tilde);
            array_1d<double, 3> term_2;
            MathUtils<double>::CrossProduct(term_2, rKinematicVariables.t, first_variation_tangent_tilde_t3);
            first_variation_tangent_tilde = term_1 + term_2;
            
            line_first_variation_tangent = inner_prod(first_variation_tangent_tilde, tangent);

            rFirstVariationT1(0, r) = first_variation_tangent_tilde[0] / line_tangent
                                         - line_first_variation_tangent * tangent[0] / line_tangent;
            rFirstVariationT1(1, r) = first_variation_tangent_tilde[1] / line_tangent 
                                         - line_first_variation_tangent * tangent[1] / line_tangent;
            rFirstVariationT1(2, r) = first_variation_tangent_tilde[2] / line_tangent
                                         - line_first_variation_tangent * tangent[2] / line_tangent;                    
        }
    }

    void CouplingNitscheCondition::CalculateSecondVariationT1( 
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT1,
        const Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,  
        const KinematicVariables& rKinematicVariables,  
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const Matrix& r_DN_De   = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> local_tangent;
        GetGeometry().GetGeometryPart(GeometryPart).Calculate(LOCAL_TANGENT, local_tangent);
 
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        std::vector<array_1d<double,3>> first_variation_tangent_tilde(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent_tilde_t2(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent_tilde_t3(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent(mat_size);
        std::vector<double> line_first_variation_tangent(mat_size);

        // |n_tilde|, see CalculateFirstVariationT1
        array_1d<double, 3> n_tilde_cross;
        MathUtils<double>::CrossProduct(n_tilde_cross, rKinematicVariables.t, rKinematicVariables.a3_tilde);
        double line_tangent = norm_2(n_tilde_cross);
        array_1d<double, 3> tangent = rT1;

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> a1_r;
            array_1d<double, 3> a2_r;
            a1_r.clear();
            a2_r.clear();
            a1_r[dirr] = r_DN_De(kr, 0);
            a2_r[dirr] = r_DN_De(kr, 1);

            array_1d<double, 3> term_1_t3;
            MathUtils<double>::CrossProduct(term_1_t3, a1_r, rKinematicVariables.a2);
            array_1d<double, 3> term_2_t3;
            MathUtils<double>::CrossProduct(term_2_t3, rKinematicVariables.a1, a2_r);
            first_variation_tangent_tilde_t3[r] = term_1_t3 + term_2_t3;

            first_variation_tangent_tilde_t2[r] = local_tangent[0]*a1_r + local_tangent[1]*a2_r; 

            array_1d<double, 3> term_1;
            MathUtils<double>::CrossProduct(term_1, first_variation_tangent_tilde_t2[r], rKinematicVariables.a3_tilde);
            array_1d<double, 3> term_2;
            MathUtils<double>::CrossProduct(term_2, rKinematicVariables.t, first_variation_tangent_tilde_t3[r]);

            first_variation_tangent_tilde[r].clear();
            first_variation_tangent_tilde[r] = term_1 + term_2;
            line_first_variation_tangent[r] = inner_prod(tangent, first_variation_tangent_tilde[r]);

            first_variation_tangent[r][0] = first_variation_tangent_tilde[r][0] / line_tangent
                                         - line_first_variation_tangent[r] * tangent[0] / line_tangent;
            first_variation_tangent[r][1] = first_variation_tangent_tilde[r][1] / line_tangent 
                                         - line_first_variation_tangent[r] * tangent[1] / line_tangent;
            first_variation_tangent[r][2] = first_variation_tangent_tilde[r][2] / line_tangent
                                         - line_first_variation_tangent[r] * tangent[2] / line_tangent; 
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            for (IndexType s = 0; s < mat_size; s++)
            {
                // local node number ks and dof direction dirs
                IndexType ks = s / 3;
                IndexType dirs = s % 3;

                array_1d<double, 3> a1_r;
                array_1d<double, 3> a2_r;
                a1_r.clear();
                a2_r.clear();
                a1_r[dirr] = r_DN_De(kr, 0);
                a2_r[dirr] = r_DN_De(kr, 1);

                array_1d<double, 3> a1_s;
                array_1d<double, 3> a2_s;
                a1_s.clear();
                a2_s.clear();
                a1_s[dirs] = r_DN_De(ks, 0);
                a2_s[dirs] = r_DN_De(ks, 1);

                array_1d<double, 3> tilde_t3_rs;
                tilde_t3_rs.clear();
                array_1d<double, 3> tilde_t1_rs;
                tilde_t1_rs.clear();

                array_1d<double, 3> term_1_tilde_t3_rs;
                MathUtils<double>::CrossProduct(term_1_tilde_t3_rs, a1_r, a2_s);
                array_1d<double, 3> term_2_tilde_t3_rs;
                MathUtils<double>::CrossProduct(term_2_tilde_t3_rs, a1_s, a2_r);
                tilde_t3_rs = term_1_tilde_t3_rs + term_2_tilde_t3_rs;

                array_1d<double, 3> term_1_tilde_t1_rs;
                MathUtils<double>::CrossProduct(term_1_tilde_t1_rs, first_variation_tangent_tilde_t2[r], first_variation_tangent_tilde_t3[s]);
                array_1d<double, 3> term_2_tilde_t1_rs;
                MathUtils<double>::CrossProduct(term_2_tilde_t1_rs, first_variation_tangent_tilde_t2[s], first_variation_tangent_tilde_t3[r]);
                array_1d<double, 3> term_3_tilde_t1_rs;
                MathUtils<double>::CrossProduct(term_3_tilde_t1_rs, rKinematicVariables.t, tilde_t3_rs);
                tilde_t1_rs = term_1_tilde_t1_rs + term_2_tilde_t1_rs + term_3_tilde_t1_rs;


                double line_t1_rs = inner_prod(first_variation_tangent[s], first_variation_tangent_tilde[r])
                                  + inner_prod(tangent, tilde_t1_rs);

                for (IndexType d = 0; d < 3; d++)
                {
                     rSecondVariationT1[r][s][d] =
                            (tilde_t1_rs[d] * line_tangent - line_first_variation_tangent[s] * first_variation_tangent_tilde[r][d]) / pow(line_tangent, 2)
                            - line_t1_rs * tangent[d] / line_tangent 
                            - line_first_variation_tangent[r] * (first_variation_tangent[s][d] * line_tangent - line_first_variation_tangent[s]*tangent[d]) / pow(line_tangent, 2);
                }
            }
        }
    }

    /* Computes the transformation matrix T from the contravariant curvilinear basis to
    *  the local cartesian basis.
    *  ε_curvilinear is defined: [ε_11, ε_22, ε_12]
    *  The transformation matrix T transforms to voigt notation:
    *  ε_local_cartesian = [ε_11, ε_22, 2*ε_12]
    *
    *  The transformation from ε_12_cu to 2*ε_12_ca is included in T.
    */
    void CouplingNitscheCondition::CalculateTransformation(
        const KinematicVariables& rKinematicVariables,
        Matrix& rT, Matrix& rT_hat, array_1d<array_1d<double, 3>,2>& rReferenceContraVariantBase
    )
    {
        //Contravariant metric g_ab_con
        double inv_det_g_ab = 1.0 /
            (rKinematicVariables.a_ab_covariant[0] * rKinematicVariables.a_ab_covariant[1]
                - rKinematicVariables.a_ab_covariant[2] * rKinematicVariables.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rKinematicVariables.a_ab_covariant[2];

        //Contravariant base vectors
        array_1d<double, 3> a_contravariant_1 = rKinematicVariables.a1*a_ab_contravariant[0] + rKinematicVariables.a2*a_ab_contravariant[2];
        array_1d<double, 3> a_contravariant_2 = rKinematicVariables.a1*a_ab_contravariant[2] + rKinematicVariables.a2*a_ab_contravariant[1];

        rReferenceContraVariantBase[0] = a_contravariant_1;
        rReferenceContraVariantBase[1] = a_contravariant_2;

        //Local cartesian coordinates
        double l_a1 = norm_2(rKinematicVariables.a1);
        array_1d<double, 3> e1 = rKinematicVariables.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        //Transformation matrix T from contravariant to local cartesian basis
        // e * a_contravariant
        Matrix G = ZeroMatrix(2, 2);
        G(0, 0) = inner_prod(e1, a_contravariant_1);
        G(0, 1) = inner_prod(e1, a_contravariant_2);
        G(1, 0) = inner_prod(e2, a_contravariant_1);
        G(1, 1) = inner_prod(e2, a_contravariant_2);

        //Transformation matrix T
        if (rT.size1() != 3 && rT.size2() != 3)
            rT.resize(3, 3);
        noalias(rT) = ZeroMatrix(3, 3);

        rT(0, 0) = pow(G(0, 0), 2);
        rT(0, 1) = pow(G(0, 1), 2);
        rT(0, 2) = 2 * G(0, 0) * G(0, 1);

        rT(1, 0) = pow(G(1, 0), 2);
        rT(1, 1) = pow(G(1, 1), 2);
        rT(1, 2) = 2 * G(1, 0) * G(1, 1);

        rT(2, 0) = 2 * G(0, 0) * G(1, 0);
        rT(2, 1) = 2 * G(0, 1) * G(1, 1);
        rT(2, 2) = 2 * (G(0, 0) * G(1, 1) + G(0, 1) * G(1, 0));

        //Transformation matrix T from local cartesian basis to covariant basis
        if (rT_hat.size1() != 3 && rT_hat.size2() != 3)
            rT_hat.resize(3, 3);
        noalias(rT_hat) = ZeroMatrix(3, 3);

        rT_hat(0, 0) = pow(G(0, 0), 2);
        rT_hat(0, 1) = pow(G(1, 0), 2);
        rT_hat(0, 2) = 2*G(0, 0) * G(1, 0);

        rT_hat(1, 0) = pow(G(0, 1), 2);
        rT_hat(1, 1) = pow(G(1, 1), 2);
        rT_hat(1, 2) = 2*G(0, 1) * G(1, 1);

        rT_hat(2, 0) = G(0, 0) * G(0, 1);
        rT_hat(2, 1) = G(1, 0) * G(1, 1);
        rT_hat(2, 2) = (G(0, 0) * G(1, 1) + G(1, 0) * G(0, 1));
    }

    void CouplingNitscheCondition::CalculateVariationTransformation(
        IndexType IntegrationPointIndex,
        const KinematicVariables& rKinematicVariables,
        array_1d<Matrix, 2>& rT, array_1d<Matrix, 2>& rT_hat, 
        const PatchType& rPatch
    )
    {
        // Transformation and it's variation are computed at the reference configuration

        //Contravariant metric g_ab_con
        double inv_det_g_ab = 1.0 /
            (rKinematicVariables.a_ab_covariant[0] * rKinematicVariables.a_ab_covariant[1]
                - rKinematicVariables.a_ab_covariant[2] * rKinematicVariables.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rKinematicVariables.a_ab_covariant[2];

        //Contravariant base vectors
        array_1d<double, 3> a_contravariant_1 = rKinematicVariables.a1*a_ab_contravariant[0] + rKinematicVariables.a2*a_ab_contravariant[2];
        array_1d<double, 3> a_contravariant_2 = rKinematicVariables.a1*a_ab_contravariant[2] + rKinematicVariables.a2*a_ab_contravariant[1];

        //Local cartesian coordinates
        double l_a1 = norm_2(rKinematicVariables.a1);
        array_1d<double, 3> e1 = rKinematicVariables.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        //Transformation matrix T from contravariant to local cartesian basis
        // e * a_contravariant
        Matrix G = ZeroMatrix(2, 2);
        G(0, 0) = inner_prod(e1, a_contravariant_1);
        G(0, 1) = inner_prod(e1, a_contravariant_2);
        G(1, 0) = inner_prod(e2, a_contravariant_1);
        G(1, 1) = inner_prod(e2, a_contravariant_2);

        // necessary metric to compute the problem
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
                
        const SizeType number_of_control_points = r_geometry.size();
        
        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);

        for (SizeType i = 0; i < number_of_control_points; ++i)
        {
            A1_1[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 0);
            A1_1[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 0);
            A1_1[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 0);

            A1_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 1);
            A1_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 1);
            A1_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 1);

            A2_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 2);
            A2_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 2);
            A2_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 2);
        }

        // Parametric derivatives of G_ij = e_i . a^j (unified for both directions):
        // a^a = C^{ab} a_b  ->  d a^a = dC^{ab} a_b + C^{ab} d a_b,  dC = -C dg C,
        // e1 = a1/|a1|      ->  d e1 = (d a1 - e1 (e1.d a1)) / |a1|,
        // e2 = a^2/|a^2|    ->  d e2 = (d a^2 - e2 (e2.d a^2)) / |a^2|.
        auto compute_G_derivative = [&](const array_1d<double, 3>& da1, const array_1d<double, 3>& da2) {
            const double c11 = a_ab_contravariant[0], c22 = a_ab_contravariant[1], c12 = a_ab_contravariant[2];
            const double dg11 = 2.0 * inner_prod(rKinematicVariables.a1, da1);
            const double dg22 = 2.0 * inner_prod(rKinematicVariables.a2, da2);
            const double dg12 = inner_prod(da1, rKinematicVariables.a2) + inner_prod(rKinematicVariables.a1, da2);
            const double dc11 = -(c11*dg11*c11 + c11*dg12*c12 + c12*dg12*c11 + c12*dg22*c12);
            const double dc22 = -(c12*dg11*c12 + c12*dg12*c22 + c22*dg12*c12 + c22*dg22*c22);
            const double dc12 = -(c11*dg11*c12 + c11*dg12*c22 + c12*dg12*c12 + c12*dg22*c22);
            const array_1d<double, 3> d_a_con_1 = dc11 * rKinematicVariables.a1 + dc12 * rKinematicVariables.a2 + c11 * da1 + c12 * da2;
            const array_1d<double, 3> d_a_con_2 = dc12 * rKinematicVariables.a1 + dc22 * rKinematicVariables.a2 + c12 * da1 + c22 * da2;
            const array_1d<double, 3> d_e1 = (da1 - e1 * inner_prod(e1, da1)) / l_a1;
            const array_1d<double, 3> d_e2 = (d_a_con_2 - e2 * inner_prod(e2, d_a_con_2)) / l_a_contravariant_2;
            Matrix G_d = ZeroMatrix(2, 2);
            G_d(0, 0) = inner_prod(d_e1, a_contravariant_1) + inner_prod(e1, d_a_con_1);
            G_d(0, 1) = inner_prod(d_e1, a_contravariant_2) + inner_prod(e1, d_a_con_2);
            G_d(1, 0) = inner_prod(d_e2, a_contravariant_1) + inner_prod(e2, d_a_con_1);
            G_d(1, 1) = inner_prod(d_e2, a_contravariant_2) + inner_prod(e2, d_a_con_2);
            return G_d;
        };

        const Matrix G_d1 = compute_G_derivative(A1_1, A1_2);

        //Transformation matrix T
        if (rT[0].size1() != 3 && rT[0].size2() != 3)
            rT[0].resize(3, 3);
        noalias(rT[0]) = ZeroMatrix(3, 3);

        rT[0](0, 0) = G(0, 0) * G_d1(0, 0) + G_d1(0, 0) * G(0, 0);
        rT[0](0, 1) = G(0, 1) * G_d1(0, 1) + G_d1(0, 1) * G(0, 1);
        rT[0](0, 2) = 2 * (G(0, 0) * G_d1(0, 1) + G_d1(0, 0) * G(0, 1));

        rT[0](1, 0) = G(1, 0) * G_d1(1, 0) + G_d1(1, 0) * G(1, 0);
        rT[0](1, 1) = G(1, 1) * G_d1(1, 1) + G_d1(1, 1) * G(1, 1);
        rT[0](1, 2) = 2 * (G(1, 0) * G_d1(1, 1) + G_d1(1, 0) * G(1, 1));

        rT[0](2, 0) = 2 * (G(0, 0) * G_d1(1, 0) + G_d1(0, 0) * G(1, 0));
        rT[0](2, 1) = 2 * (G(0, 1) * G_d1(1, 1) + G_d1(0, 1) * G(1, 1));
        rT[0](2, 2) = 2 * (G(0, 0) * G_d1(1, 1) + G(0, 1) * G_d1(1, 0) + G_d1(0, 0) * G(1, 1) + G_d1(0, 1) * G(1, 0));

        // Transformation matrix T from local cartesian basis to covariant basis
        if (rT_hat[0].size1() != 3 && rT_hat[0].size2() != 3)
            rT_hat[0].resize(3, 3);
        noalias(rT_hat[0]) = ZeroMatrix(3, 3);

        rT_hat[0](0, 0) = G(0, 0) * G_d1(0, 0) + G_d1(0, 0) * G(0, 0);
        rT_hat[0](0, 1) = G(1, 0) * G_d1(1, 0) + G_d1(1, 0) * G(1, 0);
        rT_hat[0](0, 2) = 2 * (G(0, 0) * G_d1(1, 0) + G_d1(0, 0) * G(1, 0));

        rT_hat[0](1, 0) = G(0, 1) * G_d1(0, 1) + G_d1(0, 1) * G(0, 1);
        rT_hat[0](1, 1) = G(1, 1) * G_d1(1, 1) + G_d1(1, 1) * G(1, 1);
        rT_hat[0](1, 2) = 2 * (G(0, 1) * G_d1(1, 1) + G_d1(0, 1) * G(1, 1));

        rT_hat[0](2, 0) = G(0, 0) * G_d1(0, 1) + G_d1(0, 0) * G(0, 1);
        rT_hat[0](2, 1) = G(1, 0) * G_d1(1, 1) + G_d1(1, 0) * G(1, 1);
        rT_hat[0](2, 2) = (G(0, 0) * G_d1(1, 1) + G(1, 0) * G_d1(0, 1) + G_d1(0, 0) * G(1, 1) + G_d1(1, 0) * G(0, 1));

        const Matrix G_d2 = compute_G_derivative(A1_2, A2_2);

        //Transformation matrix T
        if (rT[1].size1() != 3 && rT[1].size2() != 3)
            rT[1].resize(3, 3);
        noalias(rT[1]) = ZeroMatrix(3, 3);

        rT[1](0, 0) = G(0, 0) * G_d2(0, 0) + G_d2(0, 0) * G(0, 0);
        rT[1](0, 1) = G(0, 1) * G_d2(0, 1) + G_d2(0, 1) * G(0, 1);
        rT[1](0, 2) = 2 * (G(0, 0) * G_d2(0, 1) + G_d2(0, 0) * G(0, 1));

        rT[1](1, 0) = G(1, 0) * G_d2(1, 0) + G_d2(1, 0) * G(1, 0);
        rT[1](1, 1) = G(1, 1) * G_d2(1, 1) + G_d2(1, 1) * G(1, 1);
        rT[1](1, 2) = 2 * (G(1, 0) * G_d2(1, 1) + G_d2(1, 0) * G(1, 1));

        rT[1](2, 0) = 2 * (G(0, 0) * G_d2(1, 0) + G_d2(0, 0) * G(1, 0));
        rT[1](2, 1) = 2 * (G(0, 1) * G_d2(1, 1) + G_d2(0, 1) * G(1, 1));
        rT[1](2, 2) = 2 * (G(0, 0) * G_d2(1, 1) + G(0, 1) * G_d2(1, 0) + G_d2(0, 0) * G(1, 1) + G_d2(0, 1) * G(1, 0));

        // Transformation matrix T from local cartesian basis to covariant basis
        if (rT_hat[1].size1() != 3 && rT_hat[1].size2() != 3)
            rT_hat[1].resize(3, 3);
        noalias(rT_hat[1]) = ZeroMatrix(3, 3);

        rT_hat[1](0, 0) = G(0, 0) * G_d2(0, 0) + G_d2(0, 0) * G(0, 0);
        rT_hat[1](0, 1) = G(1, 0) * G_d2(1, 0) + G_d2(1, 0) * G(1, 0);
        rT_hat[1](0, 2) = 2 * (G(0, 0) * G_d2(1, 0) + G_d2(0, 0) * G(1, 0));

        rT_hat[1](1, 0) = G(0, 1) * G_d2(0, 1) + G_d2(0, 1) * G(0, 1);
        rT_hat[1](1, 1) = G(1, 1) * G_d2(1, 1) + G_d2(1, 1) * G(1, 1);
        rT_hat[1](1, 2) = 2 * (G(0, 1) * G_d2(1, 1) + G_d2(0, 1) * G(1, 1));

        rT_hat[1](2, 0) = G(0, 0) * G_d2(0, 1) + G_d2(0, 0) * G(0, 1);
        rT_hat[1](2, 1) = G(1, 0) * G_d2(1, 1) + G_d2(1, 0) * G(1, 1);
        rT_hat[1](2, 2) = (G(0, 0) * G_d2(1, 1) + G(1, 0) * G_d2(0, 1) + G_d2(0, 0) * G(1, 1) + G_d2(1, 0) * G(0, 1));
    }

    void CouplingNitscheCondition::CalculateConstitutiveVariables(
        IndexType IntegrationPointIndex,
        KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        ConstitutiveLaw::Parameters& rValues,
        const ConstitutiveLaw::StressMeasure ThisStressMeasure,
        const PatchType& rPatch
    )
    {
        rValues.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS);
        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

        if (rPatch==PatchType::Master)
        {
            array_1d<double, 3> strain_vector = 0.5 * (rActualKinematic.a_ab_covariant - m_A_ab_covariant_vector_master[IntegrationPointIndex]);
            noalias(rThisConstitutiveVariablesMembrane.StrainVector) = prod(m_T_vector_master[IntegrationPointIndex], strain_vector);

            // Constitive Matrices DMembrane
            rValues.SetStrainVector(rThisConstitutiveVariablesMembrane.StrainVector); //this is the input parameter
            rValues.SetStressVector(rThisConstitutiveVariablesMembrane.StressVector);    //this is an ouput parameter
            rValues.SetConstitutiveMatrix(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix); //this is an ouput parameter

            ConstitutiveLaw::Pointer constitutive_law_master = GetProperties().GetSubProperties().front()[CONSTITUTIVE_LAW];
            constitutive_law_master->InitializeMaterial(GetProperties(), GetGeometry().GetGeometryPart(0), row(GetGeometry().GetGeometryPart(0).ShapeFunctionsValues(), IntegrationPointIndex));

            constitutive_law_master->CalculateMaterialResponse(rValues, ThisStressMeasure);
            rThisConstitutiveVariablesMembrane.ConstitutiveMatrix *= GetProperties().GetSubProperties().front()[THICKNESS];

            if (Is(IgaFlags::FIX_ROTATION_X))
            {
                array_1d<double, 3> curvature_vector = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector_master[IntegrationPointIndex];
                noalias(rThisConstitutiveVariablesCurvature.StrainVector) = prod(m_T_vector_master[IntegrationPointIndex], curvature_vector);
                noalias(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix) = rThisConstitutiveVariablesMembrane.ConstitutiveMatrix * (pow(GetProperties().GetSubProperties().front()[THICKNESS], 2) / 12);
            }
        }
        else
        {
            array_1d<double, 3> strain_vector = 0.5 * (rActualKinematic.a_ab_covariant - m_A_ab_covariant_vector_slave[IntegrationPointIndex]);
            noalias(rThisConstitutiveVariablesMembrane.StrainVector) = prod(m_T_vector_slave[IntegrationPointIndex], strain_vector);

            // Constitive Matrices DMembrane
            rValues.SetStrainVector(rThisConstitutiveVariablesMembrane.StrainVector); //this is the input parameter
            rValues.SetStressVector(rThisConstitutiveVariablesMembrane.StressVector);    //this is an ouput parameter
            rValues.SetConstitutiveMatrix(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix); //this is an ouput parameter

            ConstitutiveLaw::Pointer constitutive_law_slave = GetProperties().GetSubProperties().back()[CONSTITUTIVE_LAW];
            constitutive_law_slave->InitializeMaterial(GetProperties(), GetGeometry().GetGeometryPart(1), row(GetGeometry().GetGeometryPart(1).ShapeFunctionsValues(), IntegrationPointIndex));

            constitutive_law_slave->CalculateMaterialResponse(rValues, ThisStressMeasure);
            rThisConstitutiveVariablesMembrane.ConstitutiveMatrix *= GetProperties().GetSubProperties().back()[THICKNESS];

            if (Is(IgaFlags::FIX_ROTATION_X))
            {
                array_1d<double, 3> curvature_vector = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector_slave[IntegrationPointIndex];
                noalias(rThisConstitutiveVariablesCurvature.StrainVector) = prod(m_T_vector_slave[IntegrationPointIndex], curvature_vector);
                noalias(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix) = rThisConstitutiveVariablesMembrane.ConstitutiveMatrix * (pow(GetProperties().GetSubProperties().back()[THICKNESS], 2) / 12);
            }
        }

        //Local Cartesian Forces and Moments
        noalias(rThisConstitutiveVariablesMembrane.StressVector) = prod(
            trans(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix), rThisConstitutiveVariablesMembrane.StrainVector);
        
        if (Is(IgaFlags::FIX_ROTATION_X))
        {
            noalias(rThisConstitutiveVariablesCurvature.StressVector) = prod(
                trans(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix), rThisConstitutiveVariablesCurvature.StrainVector);
        }
    }

    //Prestress Transformation Matrix
    void CouplingNitscheCondition::CalculateTransformationPrestress(
        Matrix& rTransformationPrestress,
        const KinematicVariables& rActualKinematic
    )
    {
        //define base vector in reference plane
        array_1d<double, 3> t1;
        array_1d<double, 3> t2;
        
        if (Has(LOCAL_PRESTRESS_AXIS_1))
        {
            t1 = GetValue(LOCAL_PRESTRESS_AXIS_1);
            MathUtils<double>::CrossProduct(t2, rActualKinematic.a3, t1);
        }
        else if (Has(LOCAL_PRESTRESS_AXIS_1) && Has(LOCAL_PRESTRESS_AXIS_2))
        {
            t1 = GetValue(LOCAL_PRESTRESS_AXIS_1);
            t2 = GetValue(LOCAL_PRESTRESS_AXIS_2); 
        }

        array_1d<double, 3> t1_n = t1/norm_2(t1);
        array_1d<double, 3> t2_n = t2/norm_2(t2);

        //Contravariant metric g_ab_con
        double inv_det_g_ab = 1.0 /
            (rActualKinematic.a_ab_covariant[0] * rActualKinematic.a_ab_covariant[1]
                - rActualKinematic.a_ab_covariant[2] * rActualKinematic.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rActualKinematic.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rActualKinematic.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rActualKinematic.a_ab_covariant[2];

        array_1d<double, 3> a_contravariant_2 = rActualKinematic.a1*a_ab_contravariant[2] + rActualKinematic.a2*a_ab_contravariant[1]; 

        //local cartesian coordinates oriented along the 1st base vector in the ref. config.
        double l_a1 = norm_2(rActualKinematic.a1);
        array_1d<double, 3> e1 = rActualKinematic.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        //Transformation matrix from the projected basis T to the local cartesian basis
        double eG11 = inner_prod(e1,t1_n);
        double eG12 = inner_prod(e1,t2_n);
        double eG21 = inner_prod(e2,t1_n);
        double eG22 = inner_prod(e2,t2_n);
    
        rTransformationPrestress(0,0) = eG11*eG11;
        rTransformationPrestress(0,1) = eG12*eG12;
        rTransformationPrestress(0,2) = 2.0*eG11*eG12;

        rTransformationPrestress(1,0) = eG21*eG21;
        rTransformationPrestress(1,1) = eG22*eG22;
        rTransformationPrestress(1,2) = 2.0*eG21*eG22;

        rTransformationPrestress(2,0) = eG11*eG21;
        rTransformationPrestress(2,1) = eG12*eG22;
        rTransformationPrestress(2,2) = eG11*eG22+eG12*eG21;      
    }

    void CouplingNitscheCondition::CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag)
    {
        KRATOS_TRY

        // factors stored on the condition (element-wise stabilization) take precedence
        const bool element_wise_stabilization = this->Has(NITSCHE_STABILIZATION_FACTOR);
        const double stabilization_parameter = element_wise_stabilization
            ? this->GetValue(NITSCHE_STABILIZATION_FACTOR) : GetProperties()[NITSCHE_STABILIZATION_FACTOR];
        double stabilization_rotation_parameter = 0.0;

        if (Is(IgaFlags::FIX_ROTATION_X))
        {
            stabilization_rotation_parameter = element_wise_stabilization
                ? this->GetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR) : GetProperties()[NITSCHE_STABILIZATION_ROTATION_FACTOR];
        }

        const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

        // Size definitions
        const SizeType number_of_nodes_master = r_geometry_master.size();
        const SizeType number_of_nodes_slave = r_geometry_slave.size();

        const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);

        // Memory allocation
        if (CalculateStiffnessMatrixFlag) {
            if (rLeftHandSideMatrix.size1() != mat_size) {
                rLeftHandSideMatrix.resize(mat_size, mat_size, false);
            }
            noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);
        }
        if (CalculateResidualVectorFlag) {
            if (rRightHandSideVector.size() != mat_size) {
                rRightHandSideVector.resize(mat_size, false);
            }
            rRightHandSideVector = ZeroVector(mat_size);
        }

        // Integration
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry_master.IntegrationPoints();

        // initial determinant of jacobian 
        Vector determinant_jacobian_vector_initial(integration_points.size());
        DeterminantOfJacobianInitial(r_geometry_master, determinant_jacobian_vector_initial);

        const IntegrationMethod integration_method_master = r_geometry_master.GetDefaultIntegrationMethod();
        const IntegrationMethod integration_method_slave = r_geometry_slave.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_master = r_geometry_master.ShapeFunctionsLocalGradients(integration_method_master);
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_slave = r_geometry_slave.ShapeFunctionsLocalGradients(integration_method_slave);

        const SizeType r_number_of_integration_points_master = r_geometry_master.IntegrationPointsNumber();
        const SizeType r_number_of_integration_points_slave = r_geometry_slave.IntegrationPointsNumber();
        
        // Prepare memory
        if (m_A_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_A_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_A_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_A_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_dA_vector_master.size() != r_number_of_integration_points_master)
            m_dA_vector_master.resize(r_number_of_integration_points_master);
        if (m_dA_vector_slave.size() != r_number_of_integration_points_slave)
            m_dA_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_vector_master.size() != r_number_of_integration_points_master)
            m_T_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_hat_vector_master.size() != r_number_of_integration_points_master)
            m_T_hat_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_hat_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_hat_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_reference_contravariant_base_master.size() != r_number_of_integration_points_master)
            m_reference_contravariant_base_master.resize(r_number_of_integration_points_master);
        if (m_reference_contravariant_base_slave.size() != r_number_of_integration_points_slave)
            m_reference_contravariant_base_slave.resize(r_number_of_integration_points_slave);
        if (m_n_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_n_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_n_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_n_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_t_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_t_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_t_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_t_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_t_contravariant_vector_master.size() != r_number_of_integration_points_master)
            m_t_contravariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_t_contravariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_t_contravariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_B_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_B_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_B_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_B_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);

        for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
        {
            const Matrix& shape_functions_gradients_i_master = r_shape_functions_gradients_master[point_number];
            const Matrix& shape_functions_gradients_i_slave = r_shape_functions_gradients_slave[point_number];
        
            //Compute Kinematics Reference
            KinematicVariables kinematic_variables_reference_master(
                r_geometry_master.WorkingSpaceDimension());
            
            KinematicVariables kinematic_variables_reference_slave(
                r_geometry_slave.WorkingSpaceDimension());

            CalculateKinematics(
                point_number,
                kinematic_variables_reference_master,shape_functions_gradients_i_master, ConfigurationType::Reference, PatchType::Master);           
            
            CalculateKinematics(
                point_number,
                kinematic_variables_reference_slave,shape_functions_gradients_i_slave, ConfigurationType::Reference, PatchType::Slave);

            m_A_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.a_ab_covariant;
            m_A_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.a_ab_covariant;

            m_B_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.b_ab_covariant;
            m_B_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.b_ab_covariant;

            m_dA_vector_master[point_number] = kinematic_variables_reference_master.dA;
            m_dA_vector_slave[point_number] = kinematic_variables_reference_slave.dA;

            m_n_covariant_vector_master[point_number] = kinematic_variables_reference_master.n_covariant;
            m_n_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.n_covariant;

            m_t_covariant_vector_master[point_number] = kinematic_variables_reference_master.t_covariant;
            m_t_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.t_covariant;

            m_t_contravariant_vector_master[point_number] = kinematic_variables_reference_master.t_contravariant;
            m_t_contravariant_vector_slave[point_number] = kinematic_variables_reference_slave.t_contravariant;

            CalculateTransformation(kinematic_variables_reference_master, m_T_vector_master[point_number], m_T_hat_vector_master[point_number], m_reference_contravariant_base_master[point_number]);
            CalculateTransformation(kinematic_variables_reference_slave, m_T_vector_slave[point_number], m_T_hat_vector_slave[point_number], m_reference_contravariant_base_slave[point_number]);

            // Compute Kinematics 
            KinematicVariables kinematic_variables_master(
                r_geometry_master.WorkingSpaceDimension());
            KinematicVariables kinematic_variables_slave(
                r_geometry_slave.WorkingSpaceDimension());
            CalculateKinematics(
                point_number,
                kinematic_variables_master,shape_functions_gradients_i_master, ConfigurationType::Current, PatchType::Master);
            CalculateKinematics(
                point_number,
                kinematic_variables_slave,shape_functions_gradients_i_slave, ConfigurationType::Current, PatchType::Slave);

            // Create constitutive law parameters:
            ConstitutiveLaw::Parameters constitutive_law_parameters_master(
                r_geometry_master, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
            ConstitutiveLaw::Parameters constitutive_law_parameters_slave(
                r_geometry_slave, GetProperties().GetSubProperties().back(), rCurrentProcessInfo);

            ConstitutiveVariables constitutive_variables_membrane_master(3);
            ConstitutiveVariables constitutive_variables_membrane_slave(3);
            ConstitutiveVariables constitutive_variables_curvature_master(3);
            ConstitutiveVariables constitutive_variables_curvature_slave(3);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_master,
                constitutive_variables_membrane_master,
                constitutive_variables_curvature_master,
                constitutive_law_parameters_master,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Master);
            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_slave,
                constitutive_variables_membrane_slave,
                constitutive_variables_curvature_slave,
                constitutive_law_parameters_slave,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Slave);

            //Prestress component
            array_1d<double, 3> prestress_master = ZeroVector(3);
            array_1d<double, 3> prestress_slave = ZeroVector(3);

            if(this->GetProperties().Has(PRESTRESS))
            {
                prestress_master = GetProperties().GetSubProperties().front()[PRESTRESS]*GetProperties().GetSubProperties().front()[THICKNESS];
                prestress_slave = GetProperties().GetSubProperties().back()[PRESTRESS]*GetProperties().GetSubProperties().back()[THICKNESS];
            }
            array_1d<double, 3> transformed_prestress_master, transformed_prestress_slave;

            Matrix T_pre_master = ZeroMatrix(3, 3);
            Matrix T_pre_slave = ZeroMatrix(3, 3);

            if (Has(LOCAL_PRESTRESS_AXIS_1)) //for anisotropic prestress case
            {
                CalculateTransformationPrestress(T_pre_master, kinematic_variables_master);
                CalculateTransformationPrestress(T_pre_slave, kinematic_variables_slave);
                transformed_prestress_master = prod(T_pre_master, prestress_master);
                transformed_prestress_slave = prod(T_pre_slave, prestress_slave);
            }
            else //for isotropic prestress case
            {
                transformed_prestress_master = prestress_master;
                transformed_prestress_slave = prestress_slave;
            }
            
            constitutive_variables_membrane_master.StressVector += transformed_prestress_master;
            constitutive_variables_membrane_slave.StressVector += transformed_prestress_slave;

            // Compute Variation Shear PK2
            array_1d<double, 2> shear_curvilinear_master = ZeroVector(2);
            array_1d<double, 2> shear_curvilinear_slave = ZeroVector(2);
            std::vector<array_1d<double, 2>> first_variation_shear_curvilinear_master;
            std::vector<array_1d<double, 2>> first_variation_shear_curvilinear_slave;
            std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear_master;
            std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear_slave;
            first_variation_shear_curvilinear_master.resize(mat_size);
            first_variation_shear_curvilinear_slave.resize(mat_size);
            second_variation_shear_curvilinear_master.resize(mat_size);
            second_variation_shear_curvilinear_slave.resize(mat_size);
            for(IndexType i = 0; i < number_of_nodes_master * 3; i++)
            {
                second_variation_shear_curvilinear_master[i].resize(mat_size);
                first_variation_shear_curvilinear_master[i] = ZeroVector(2);
                for(IndexType j = 0; j < number_of_nodes_master * 3; j++)
                {
                    second_variation_shear_curvilinear_master[i][j] = ZeroVector(2);
                }
            }
            for(IndexType i = 0; i < number_of_nodes_slave * 3; i++)
            {
                second_variation_shear_curvilinear_slave[i].resize(mat_size);
                first_variation_shear_curvilinear_slave[i] = ZeroVector(2);

                for(IndexType j = 0; j < number_of_nodes_slave * 3; j++)
                {
                    second_variation_shear_curvilinear_slave[i][j] = ZeroVector(2);
                }
            }
            double twisting_moment_gradient_master = 0.0;
            double twisting_moment_gradient_slave = 0.0;
            Vector first_variation_twisting_moment_gradient_master;
            Vector first_variation_twisting_moment_gradient_slave;
            Matrix second_variation_twisting_moment_gradient_master;
            Matrix second_variation_twisting_moment_gradient_slave;
            CalculateVariationShearPK2(point_number, shear_curvilinear_master, first_variation_shear_curvilinear_master, second_variation_shear_curvilinear_master,
                                    twisting_moment_gradient_master, first_variation_twisting_moment_gradient_master, second_variation_twisting_moment_gradient_master,
                                    kinematic_variables_reference_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateVariationShearPK2(point_number, shear_curvilinear_slave, first_variation_shear_curvilinear_slave, second_variation_shear_curvilinear_slave,
                                    twisting_moment_gradient_slave, first_variation_twisting_moment_gradient_slave, second_variation_twisting_moment_gradient_slave,
                                    kinematic_variables_reference_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            // Compute Variation Mixed Curvature
            array_1d<double, 4> mixed_curvature_master = ZeroVector(4);
            array_1d<double, 4> mixed_curvature_slave = ZeroVector(4);
            std::vector<array_1d<double, 4>> first_variation_mixed_curvature_master;
            std::vector<array_1d<double, 4>> first_variation_mixed_curvature_slave;
            std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature_master;
            std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature_slave;
            first_variation_mixed_curvature_master.resize(mat_size);
            first_variation_mixed_curvature_slave.resize(mat_size);
            second_variation_mixed_curvature_master.resize(mat_size);
            second_variation_mixed_curvature_slave.resize(mat_size);
            for(IndexType i = 0; i < number_of_nodes_master * 3; i++)
            {
                second_variation_mixed_curvature_master[i].resize(mat_size);
                first_variation_mixed_curvature_master[i] = ZeroVector(4);
                for(IndexType j = 0; j < number_of_nodes_master * 3; j++)
                {
                    second_variation_mixed_curvature_master[i][j] = ZeroVector(4);
                }
            }
            for(IndexType i = 0; i < number_of_nodes_slave * 3; i++)
            {
                second_variation_mixed_curvature_slave[i].resize(mat_size);
                first_variation_mixed_curvature_slave[i] = ZeroVector(4);

                for(IndexType j = 0; j < number_of_nodes_slave * 3; j++)
                {
                    second_variation_mixed_curvature_slave[i][j] = ZeroVector(4);
                }
            }
            CalculateVariationMixedCurvature(point_number, mixed_curvature_master, first_variation_mixed_curvature_master, second_variation_mixed_curvature_master,
                                            kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateVariationMixedCurvature(point_number, mixed_curvature_slave, first_variation_mixed_curvature_slave, second_variation_mixed_curvature_slave,
                                            kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            // calculate traction vectors
            array_1d<double, 3> traction_vector_master;
            array_1d<double, 3> traction_vector_slave;
            double traction2_master;
            double traction2_slave;

            CalculateTraction(point_number, traction_vector_master, traction2_master, shear_curvilinear_master, twisting_moment_gradient_master, mixed_curvature_master, kinematic_variables_master, constitutive_variables_membrane_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateTraction(point_number, traction_vector_slave, traction2_slave, shear_curvilinear_slave, twisting_moment_gradient_slave, mixed_curvature_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            // calculate the first variations of the 2nd Piola-Kichhoff stresses at the covariant bases
            Matrix first_variations_stress_covariant_master = ZeroMatrix(3, 3 * number_of_nodes_master);
            Matrix first_variations_stress_covariant_slave = ZeroMatrix(3, 3 * number_of_nodes_slave);

            CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant_master, kinematic_variables_master, constitutive_variables_membrane_master, PatchType::Master);
            CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, PatchType::Slave);

            // calculate first variation of traction vectors
            Matrix first_variations_traction_master = ZeroMatrix(3, 3 * number_of_nodes_master);
            Matrix first_variations_traction_slave = ZeroMatrix(3, 3 * number_of_nodes_slave);
            Vector first_variations_traction2_master;
            Vector first_variations_traction2_slave;

            CalculateFirstVariationTraction(point_number, first_variations_traction_master, first_variations_traction2_master, traction2_master, first_variations_stress_covariant_master, first_variation_shear_curvilinear_master, first_variation_twisting_moment_gradient_master, mixed_curvature_master, first_variation_mixed_curvature_master, kinematic_variables_master, constitutive_variables_membrane_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateFirstVariationTraction(point_number, first_variations_traction_slave, first_variations_traction2_slave, traction2_slave, first_variations_stress_covariant_slave, first_variation_shear_curvilinear_slave, first_variation_twisting_moment_gradient_slave, mixed_curvature_slave, first_variation_mixed_curvature_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            Matrix first_variations_traction = ZeroMatrix(3, mat_size);
            for (SizeType i=0;i<3 * number_of_nodes_master;++i){
                first_variations_traction(0, i) = first_variations_traction_master(0, i);
                first_variations_traction(1, i) = first_variations_traction_master(1, i);
                first_variations_traction(2, i) = first_variations_traction_master(2, i);
            }
            for (SizeType i=0;i<3 * number_of_nodes_slave;++i){
                first_variations_traction(0, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(0, i);
                first_variations_traction(1, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(1, i);
                first_variations_traction(2, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(2, i);
            }

            //Compute the NURBS basis functions
            Matrix N_master = r_geometry_master.ShapeFunctionsValues();
            Matrix N_slave = r_geometry_slave.ShapeFunctionsValues();

            Matrix r_N_master = ZeroMatrix(3, 3 * number_of_nodes_master);
            Matrix r_N_slave = ZeroMatrix(3, 3 * number_of_nodes_slave);

            for (IndexType r = 0; r < number_of_nodes_master; r++)
            {
                r_N_master(0, 3 * r) = N_master(0, r);
                r_N_master(1, 3 * r + 1) = N_master(0, r);
                r_N_master(2, 3 * r + 2) = N_master(0, r);
            }
            for (IndexType r = 0; r < number_of_nodes_slave; r++)
            {
                r_N_slave(0, 3 * r) = N_slave(0, r);
                r_N_slave(1, 3 * r + 1) = N_slave(0, r);
                r_N_slave(2, 3 * r + 2) = N_slave(0, r);
            }

            //Get the displacement vectors of the previous iteration step
            Vector current_displacement_total = ZeroVector(mat_size);
            Vector current_displacement_master = ZeroVector(3 * number_of_nodes_master);
            Vector current_displacement_slave = ZeroVector(3 * number_of_nodes_slave);

            GetValuesVector(current_displacement_total);

            for (SizeType i=0;i<3 * number_of_nodes_master;++i){
                current_displacement_master[i] = current_displacement_total[i];
            }
            for (SizeType i=0;i<3 * number_of_nodes_slave;++i){
                current_displacement_slave[i] = current_displacement_total[i + 3 * number_of_nodes_master];
            }

            array_1d<double, 3> displacement_vector_master;
            array_1d<double, 3> displacement_vector_slave;

            displacement_vector_master = prod(r_N_master, current_displacement_master);
            displacement_vector_slave = prod(r_N_slave, current_displacement_slave);

            //Compute the necessary products needed for the second variations of the traction vectors
            Matrix Pi_master = ZeroMatrix(3, 3);
            Matrix Pi_slave = ZeroMatrix(3, 3);

            CalculateSecondVariationTractionProduct(point_number, Pi_master, kinematic_variables_master, constitutive_variables_membrane_master, PatchType::Master);
            CalculateSecondVariationTractionProduct(point_number, Pi_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, PatchType::Slave);

            array_1d<double, 3> second_variations_traction_product_vector_master = prod(trans(Pi_master), displacement_vector_master);
            array_1d<double, 3> second_variations_traction_product_vector_slave = prod(trans(Pi_slave), displacement_vector_slave);
            array_1d<double, 3> second_variations_traction_product_vector_master_slave = prod(trans(Pi_slave), displacement_vector_master);
            array_1d<double, 3> second_variations_traction_product_vector_slave_master = prod(trans(Pi_master), displacement_vector_slave);

            // calculate second variation of traction vectors
            Matrix second_variations_traction_master = ZeroMatrix(3 * number_of_nodes_master, 3 * number_of_nodes_master);
            Matrix second_variations_traction_slave = ZeroMatrix(3 * number_of_nodes_slave, 3 * number_of_nodes_slave);

            CalculateSecondVariationTraction(point_number, second_variations_traction_master, traction2_master, first_variations_traction2_master, second_variation_shear_curvilinear_master, second_variation_twisting_moment_gradient_master, mixed_curvature_master, first_variation_mixed_curvature_master, second_variation_mixed_curvature_master, kinematic_variables_master, first_variations_stress_covariant_master, constitutive_variables_curvature_master, displacement_vector_master, displacement_vector_slave,
                                             second_variations_traction_product_vector_master, second_variations_traction_product_vector_slave_master, PatchType::Master);
            CalculateSecondVariationTraction(point_number, second_variations_traction_slave, traction2_slave, first_variations_traction2_slave, second_variation_shear_curvilinear_slave, second_variation_twisting_moment_gradient_slave, mixed_curvature_slave, first_variation_mixed_curvature_slave, second_variation_mixed_curvature_slave, kinematic_variables_slave, first_variations_stress_covariant_slave, constitutive_variables_curvature_slave, displacement_vector_master, displacement_vector_slave,
                                             second_variations_traction_product_vector_slave, second_variations_traction_product_vector_master_slave, PatchType::Slave);

            //Penalty part & RHS
            Matrix H = ZeroMatrix(3, mat_size);
            for (IndexType i = 0; i < number_of_nodes_master; i++)
            {
                IndexType index = 3 * i;
                    H(0, index) = N_master(point_number, i);
                    H(1, index + 1) = N_master(point_number, i);
                    H(2, index + 2) = N_master(point_number, i);
            }
            for (IndexType i = 0; i < number_of_nodes_slave; i++)
            {
                IndexType index = 3 * (i + number_of_nodes_master);
                    H(0, index) = -N_slave(point_number, i);
                    H(1, index + 1) = -N_slave(point_number, i);
                    H(2, index + 2) = -N_slave(point_number, i);
            }

            // Differential area
            const double integration_weight = integration_points[point_number].Weight();
            double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
            const double gammaTilde = 0.5;

            // Rotation coupling
            if (Is(IgaFlags::FIX_ROTATION_X))
            {
                Vector phi_r = ZeroVector(mat_size);
                Matrix phi_rs = ZeroMatrix(mat_size, mat_size);
                array_1d<double, 2> diff_phi;

                CalculateRotationalShapeFunctions(point_number, phi_r, phi_rs, diff_phi);

                // Consistency term <M_ref> [[theta]] with the conjugate pair M_ref = M^{ab} n_a n_b, theta_r = -a3 . (du/dn)_r
                double m_ref_master = 0.0, m_ref_slave = 0.0;
                Vector dm_master, dm_slave, th_master, th_slave;
                Matrix ddm_master, ddm_slave, dth_master, dth_slave;
                CalculateConjugateMomentRotation(point_number, m_ref_master, dm_master, ddm_master, th_master, dth_master,
                                                 kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
                CalculateConjugateMomentRotation(point_number, m_ref_slave, dm_slave, ddm_slave, th_slave, dth_slave,
                                                 kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);
                const bool opposite_direction_of_trims = inner_prod(kinematic_variables_master.t, kinematic_variables_slave.t) <= 0.0;
                const double slave_sign = opposite_direction_of_trims ? 1.0 : -1.0;
                const double m_sum = m_ref_master + slave_sign * m_ref_slave;
                const SizeType nm = 3 * number_of_nodes_master, ns = 3 * number_of_nodes_slave;
                Vector dm_sum = ZeroVector(mat_size), th_jump = ZeroVector(mat_size);
                for (IndexType i = 0; i < nm; ++i) { dm_sum(i) = dm_master(i); th_jump(i) = th_master(i); }
                for (IndexType i = 0; i < ns; ++i) { dm_sum(i + nm) = slave_sign * dm_slave(i); th_jump(i + nm) = slave_sign * th_slave(i); }
                const double c = integration_weight * determinant_jacobian * -gammaTilde;
                if (CalculateStiffnessMatrixFlag) {
                    for (IndexType i = 0; i < mat_size; ++i) {
                        for (IndexType j = 0; j < mat_size; ++j) {
                            rLeftHandSideMatrix(i, j) += (phi_r(j) * dm_sum(i) + dm_sum(j) * th_jump(i)) * c;
                            rLeftHandSideMatrix(i, j) += (phi_r(i) * phi_r(j) + diff_phi(0) * phi_rs(i, j)) * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
                        }
                    }
                    for (IndexType i = 0; i < nm; ++i)
                        for (IndexType j = 0; j < nm; ++j)
                            rLeftHandSideMatrix(i, j) += (diff_phi(0) * ddm_master(i, j) + m_sum * dth_master(i, j)) * c;
                    for (IndexType i = 0; i < ns; ++i)
                        for (IndexType j = 0; j < ns; ++j)
                            rLeftHandSideMatrix(i + nm, j + nm) += slave_sign * (diff_phi(0) * ddm_slave(i, j) + m_sum * dth_slave(i, j)) * c;
                }
                if (CalculateResidualVectorFlag) {
                    for (IndexType i = 0; i < mat_size; ++i) {
                        rRightHandSideVector[i] -= (diff_phi(0) * dm_sum(i) + m_sum * th_jump(i)) * c;
                        rRightHandSideVector[i] -= (diff_phi(0) * phi_r(i)) * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
                    }
                }
            }

            // Assembly
             if (CalculateStiffnessMatrixFlag) {

                noalias(rLeftHandSideMatrix) += (prod(trans(first_variations_traction), H) + prod(trans(H), first_variations_traction))
                    * integration_weight * determinant_jacobian * -gammaTilde;

                for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
                {
                    for (IndexType j = 0; j < 3 * number_of_nodes_master; j++)
                    {
                        rLeftHandSideMatrix(i, j) += second_variations_traction_master(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                    }
                }

                for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
                {
                    for (IndexType j = 0; j < 3 * number_of_nodes_slave; j++)
                    {
                        rLeftHandSideMatrix(i + 3 * number_of_nodes_master, j + 3 * number_of_nodes_master) += second_variations_traction_slave(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                    }
                }

                noalias(rLeftHandSideMatrix) += prod(trans(H), H)
                    * integration_weight * determinant_jacobian * stabilization_parameter;
             }

            if (CalculateResidualVectorFlag) {

                Vector u(mat_size);
                for (IndexType i = 0; i < number_of_nodes_master; i++)
                {
                    const array_1d<double, 3> disp = r_geometry_master[i].FastGetSolutionStepValue(DISPLACEMENT);
                    IndexType index = 3 * i;
                    u[index]     = disp[0];
                    u[index + 1] = disp[1];
                    u[index + 2] = disp[2];
                }
                for (IndexType i = 0; i < number_of_nodes_slave; i++)
                {
                    const array_1d<double, 3> disp = r_geometry_slave[i].FastGetSolutionStepValue(DISPLACEMENT);
                    IndexType index = 3 * (i + number_of_nodes_master);
                    u[index]     = disp[0];
                    u[index + 1] = disp[1];
                    u[index + 2] = disp[2];
                }
                
                noalias(rRightHandSideVector) -= (prod(trans(H), traction_vector_master) - prod(trans(H), traction_vector_slave))
                    * integration_weight * determinant_jacobian * -gammaTilde;
                noalias(rRightHandSideVector) -= (prod(trans(first_variations_traction), displacement_vector_master) - prod(trans(first_variations_traction), displacement_vector_slave))
                    * integration_weight * determinant_jacobian * -gammaTilde;
                noalias(rRightHandSideVector) -= prod(prod(trans(H), H), u)
                    * integration_weight * determinant_jacobian * stabilization_parameter;
            }

            // current unit normal a3 of a patch and its variation (d a3)_q = -a3[dir_q] (N_kq,g a^g)
            auto current_normal_variation = [&](const KinematicVariables& rKin, const Matrix& rDN, const SizeType nnodes,
                                                const SizeType offset, const SizeType size, std::vector<array_1d<double, 3>>& rDa3) {
                const array_1d<double, 3>& b1 = rKin.a1; const array_1d<double, 3>& b2 = rKin.a2;
                const double h11 = inner_prod(b1, b1), h12 = inner_prod(b1, b2), h22 = inner_prod(b2, b2), hd = h11 * h22 - h12 * h12;
                const array_1d<double, 3> bc1 = (h22 * b1 - h12 * b2) / hd, bc2 = (h11 * b2 - h12 * b1) / hd;
                rDa3.assign(size, ZeroVector(3));
                for (IndexType q = 0; q < 3 * nnodes; ++q) {
                    const IndexType kq = q / 3, dq = q % 3;
                    rDa3[offset + q] = -rKin.a3[dq] * (rDN(kq, 0) * bc1 + rDN(kq, 1) * bc2);
                }
            };
            // Corner force [[M_nt]] [[u3]] at a corner of the coupling curve (point term, no integration weight).
            // Only the condition of the pair with the smaller Id assembles it, to avoid double counting.
            if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0 && use_corner_terms)
            {
                const auto* p_neighbour_const = dynamic_cast<const CouplingNitscheCondition*>(
                    &GetValue(NEIGHBOUR_CONDITIONS)[0]);
                KRATOS_ERROR_IF(p_neighbour_const == nullptr)
                    << "CouplingNitscheCondition " << Id()
                    << ": NEIGHBOUR_CONDITIONS[0] is not a CouplingNitscheCondition." << std::endl;
                auto* p_neighbour = const_cast<CouplingNitscheCondition*>(p_neighbour_const);

                const auto& r_geometry_neighbour_master = p_neighbour->GetGeometry().GetGeometryPart(0);
                const auto& r_geometry_neighbour_slave = p_neighbour->GetGeometry().GetGeometryPart(1);
                const SizeType neighbour_mat_size = 3 * (r_geometry_neighbour_master.size() + r_geometry_neighbour_slave.size());
                const SizeType extended_mat_size = mat_size + neighbour_mat_size;

                if (CalculateStiffnessMatrixFlag) {
                    rLeftHandSideMatrix.resize(extended_mat_size, extended_mat_size, true);
                    for (IndexType i = 0; i < extended_mat_size; ++i)
                        for (IndexType j = 0; j < extended_mat_size; ++j)
                            if (i >= mat_size || j >= mat_size) rLeftHandSideMatrix(i, j) = 0.0;
                }
                if (CalculateResidualVectorFlag) {
                    rRightHandSideVector.resize(extended_mat_size, true);
                    for (IndexType i = mat_size; i < extended_mat_size; ++i) rRightHandSideVector[i] = 0.0;
                }

                if (Id() < p_neighbour->Id())
                {
                    double mnt_own, mnt_neighbour;
                    Vector d_mnt_own, d_mnt_neighbour;
                    Matrix dd_mnt_own, dd_mnt_neighbour;
                    this->CalculatePatchTwistingMoment(0, mnt_own, d_mnt_own, dd_mnt_own, rCurrentProcessInfo, PatchType::Master, nullptr);
                    p_neighbour->CalculatePatchTwistingMoment(0, mnt_neighbour, d_mnt_neighbour, dd_mnt_neighbour, rCurrentProcessInfo, PatchType::Master, nullptr);

                    const double R = mnt_own - mnt_neighbour;
                    const SizeType mat_size_master_own = 3 * number_of_nodes_master;
                    const SizeType mat_size_master_neighbour = 3 * r_geometry_neighbour_master.size();

                    Vector dR = ZeroVector(extended_mat_size);
                    for (IndexType r = 0; r < mat_size_master_own; ++r) dR[r] = d_mnt_own[r];
                    for (IndexType r = 0; r < mat_size_master_neighbour; ++r) dR[mat_size + r] = -d_mnt_neighbour[r];

                    Matrix ddR = ZeroMatrix(extended_mat_size, extended_mat_size);
                    for (IndexType r = 0; r < mat_size_master_own; ++r)
                        for (IndexType s = 0; s < mat_size_master_own; ++s)
                            ddR(r, s) = dd_mnt_own(r, s);
                    for (IndexType r = 0; r < mat_size_master_neighbour; ++r)
                        for (IndexType s = 0; s < mat_size_master_neighbour; ++s)
                            ddR(mat_size + r, mat_size + s) = -dd_mnt_neighbour(r, s);

                    // [[u3]] is linear in the DOFs
                    const double u3_master = inner_prod(displacement_vector_master, kinematic_variables_reference_master.a3);
                    const double u3_slave = inner_prod(displacement_vector_slave, kinematic_variables_reference_slave.a3);
                    const double Ju3K = u3_master - u3_slave;

                    Vector dJu3K = ZeroVector(extended_mat_size);
                    for (IndexType i = 0; i < number_of_nodes_master; ++i)
                        for (IndexType d = 0; d < 3; ++d)
                            dJu3K[3 * i + d] = r_N_master(d, 3 * i + d) * kinematic_variables_reference_master.a3[d];
                    for (IndexType i = 0; i < number_of_nodes_slave; ++i)
                        for (IndexType d = 0; d < 3; ++d)
                            dJu3K[3 * number_of_nodes_master + 3 * i + d] = -r_N_slave(d, 3 * i + d) * kinematic_variables_reference_slave.a3[d];

                    // consistency term with the current normals, symmetric and penalty terms with the reference normals
                    std::vector<array_1d<double, 3>> da3m, da3s;
                    current_normal_variation(kinematic_variables_master, r_geometry_master.ShapeFunctionLocalGradient(point_number),
                                             number_of_nodes_master, 0, extended_mat_size, da3m);
                    current_normal_variation(kinematic_variables_slave, r_geometry_slave.ShapeFunctionLocalGradient(point_number),
                                             number_of_nodes_slave, 3 * number_of_nodes_master, extended_mat_size, da3s);
                    Vector dJu3Kc = ZeroVector(extended_mat_size);
                    for (IndexType i = 0; i < number_of_nodes_master; ++i)
                        for (IndexType d = 0; d < 3; ++d)
                            dJu3Kc[3 * i + d] = r_N_master(d, 3 * i + d) * kinematic_variables_master.a3[d];
                    for (IndexType i = 0; i < number_of_nodes_slave; ++i)
                        for (IndexType d = 0; d < 3; ++d)
                            dJu3Kc[3 * number_of_nodes_master + 3 * i + d] = -r_N_slave(d, 3 * i + d) * kinematic_variables_slave.a3[d];
                    if (CalculateResidualVectorFlag) {
                        for (IndexType r = 0; r < extended_mat_size; ++r)
                            rRightHandSideVector[r] -= (dR[r] * Ju3K + R * dJu3Kc[r]);
                    }
                    if (CalculateStiffnessMatrixFlag) {
                        for (IndexType r = 0; r < extended_mat_size; ++r)
                            for (IndexType s = 0; s < extended_mat_size; ++s) {
                                double dd = 0.0;   // d(dJu3Kc_r)/du_s: own-patch normal variation times N
                                if (r < 3 * number_of_nodes_master)
                                    dd = r_N_master(r % 3, r) * da3m[s][r % 3];
                                else if (r < 3 * (number_of_nodes_master + number_of_nodes_slave))
                                    dd = -r_N_slave(r % 3, r - 3 * number_of_nodes_master) * da3s[s][r % 3];
                                rLeftHandSideMatrix(r, s) += ddR(r, s) * Ju3K + dR[r] * dJu3K[s] + dR[s] * dJu3Kc[r] + R * dd;
                            }
                    }
                }
            }
            else if (Has(TANGENT_XI) && Has(TANGENT_ETA) && use_interface_end_terms)
            {
                // Interface end on a free edge (TANGENT_XI / TANGENT_ETA: tangents of the adjacent free edge on master / slave):
                // R . [[v]] with R = 1/2 (R_A A3_A - R_B A3_B), R_X = jump of M_nt at the corner of patch X, and a point penalty
                // on [[u]]. The vector form also holds at kinks, where the patch normals are not parallel.

                const array_1d<double, 3> free_tangent_master = GetValue(TANGENT_XI);
                const array_1d<double, 3> free_tangent_slave = GetValue(TANGENT_ETA);
                double mi_m, mf_m, mi_s, mf_s;
                Vector dmi_m, dmf_m, dmi_s, dmf_s;
                Matrix ddmi_m, ddmf_m, ddmi_s, ddmf_s;
                CalculatePatchTwistingMoment(0, mi_m, dmi_m, ddmi_m, rCurrentProcessInfo, PatchType::Master, nullptr);
                CalculatePatchTwistingMoment(0, mf_m, dmf_m, ddmf_m, rCurrentProcessInfo, PatchType::Master, &free_tangent_master);
                CalculatePatchTwistingMoment(0, mi_s, dmi_s, ddmi_s, rCurrentProcessInfo, PatchType::Slave, nullptr);
                CalculatePatchTwistingMoment(0, mf_s, dmf_s, ddmf_s, rCurrentProcessInfo, PatchType::Slave, &free_tangent_slave);

                const double sign_m = CornerOrientationSign(0);
                const double sign_s = CornerOrientationSign(1);
                const array_1d<double, 3>& A3_m = kinematic_variables_reference_master.a3;
                const array_1d<double, 3>& A3_s = kinematic_variables_reference_slave.a3;

                const SizeType mat_size_m = 3 * number_of_nodes_master;
                const SizeType mat_size_s = 3 * number_of_nodes_slave;
                // Interior junction of N = JUNCTION_VALENCE patches: each pair of patches carries the weight 1/N
                const double valence = Has(JUNCTION_VALENCE) ? static_cast<double>(GetValue(JUNCTION_VALENCE)) : 2.0;
                const double c_m = sign_m / valence, c_s = -sign_s / valence;   // R = c_m R_A A3_A + c_s R_B A3_B
                const array_1d<double, 3> R_vec = c_m * (mi_m - mf_m) * A3_m + c_s * (mi_s - mf_s) * A3_s;
                array_1d<double, 3> a3_m = kinematic_variables_master.a3;
                array_1d<double, 3> a3_s = kinematic_variables_slave.a3;
                // consistency vector with the current normals
                const array_1d<double, 3> R_vec_c = c_m * (mi_m - mf_m) * a3_m + c_s * (mi_s - mf_s) * a3_s;

                // vector jump [[u]] = u^A - u^B at C and its (constant) derivative dJ(d, r)
                array_1d<double, 3> J = displacement_vector_master - displacement_vector_slave;
                Matrix dJ = ZeroMatrix(3, mat_size);
                for (IndexType i = 0; i < number_of_nodes_master; ++i)
                    for (IndexType d = 0; d < 3; ++d)
                        dJ(d, 3 * i + d) = r_N_master(d, 3 * i + d);
                for (IndexType i = 0; i < number_of_nodes_slave; ++i)
                    for (IndexType d = 0; d < 3; ++d)
                        dJ(d, mat_size_m + 3 * i + d) = -r_N_slave(d, 3 * i + d);
                double J_m = inner_prod(A3_m, J), J_s = inner_prod(A3_s, J);   // A3_X . [[u]]
                Vector dJ_m = ZeroVector(mat_size), dJ_s = ZeroVector(mat_size), RdJ = ZeroVector(mat_size);
                for (IndexType q = 0; q < mat_size; ++q)
                    for (IndexType d = 0; d < 3; ++d) {
                        dJ_m[q] += A3_m[d] * dJ(d, q);
                        dJ_s[q] += A3_s[d] * dJ(d, q);
                        RdJ[q] += R_vec_c[d] * dJ(d, q);
                    }
                // first-order factors of the consistency term R_c . d[[u]] (current normals) and the normal variations
                Vector dJ_mc = ZeroVector(mat_size), dJ_sc = ZeroVector(mat_size);
                for (IndexType q = 0; q < mat_size; ++q)
                    for (IndexType d = 0; d < 3; ++d) { dJ_mc[q] += a3_m[d] * dJ(d, q); dJ_sc[q] += a3_s[d] * dJ(d, q); }
                std::vector<array_1d<double, 3>> da3_m, da3_s;
                current_normal_variation(kinematic_variables_master, r_geometry_master.ShapeFunctionLocalGradient(point_number),
                                         number_of_nodes_master, 0, mat_size, da3_m);
                current_normal_variation(kinematic_variables_slave, r_geometry_slave.ShapeFunctionLocalGradient(point_number),
                                         number_of_nodes_slave, 3 * number_of_nodes_master, mat_size, da3_s);
                if (reference_end_normal) {
                    da3_m.assign(mat_size, ZeroVector(3));
                    da3_s.assign(mat_size, ZeroVector(3));
                // dR . [[u]]
                Vector dRm = ZeroVector(mat_size), dRs = ZeroVector(mat_size);
                for (IndexType r = 0; r < mat_size_m; ++r) dRm[r] = c_m * (dmi_m[r] - dmf_m[r]);
                for (IndexType r = 0; r < mat_size_s; ++r) dRs[mat_size_m + r] = c_s * (dmi_s[r] - dmf_s[r]);

                // h_C: reference length of the master knot span containing C
                double h_corner = 0.0;
                {
                    const auto& r_part = GetGeometry().GetGeometryPart(0);
                    std::vector<double> spans;
                    r_part.GetGeometryParent(0).SpansLocalSpace(spans, 0);
                    const double t_c = r_part.IntegrationPoints()[0][0];
                    IndexType k = 0;
                    while (k + 2 < spans.size() && t_c > spans[k + 1]) ++k;
                    h_corner = determinant_jacobian * (spans[k + 1] - spans[k]);
                }
                // bending scaling E t^3 / h^2 of the point penalty (Benzaken et al. 2021)
                const double penalty_corner = (stabilization_rotation_parameter > 0.0)
                    ? stabilization_rotation_parameter / h_corner : stabilization_parameter / h_corner;

                // functional R(u) . [[u]] + 1/2 penalty |[[u]]|^2 ([[u]] linear in the DOFs)
                if (CalculateResidualVectorFlag) {
                    for (IndexType r = 0; r < mat_size; ++r) {
                        double pen_r = 0.0;
                        for (IndexType d = 0; d < 3; ++d) pen_r += J[d] * dJ(d, r);
                        rRightHandSideVector[r] -= dRm[r] * J_m + dRs[r] * J_s + RdJ[r] + penalty_corner * pen_r;
                    }
                }
                if (CalculateStiffnessMatrixFlag) {
                    for (IndexType r = 0; r < mat_size_m; ++r)
                        for (IndexType q = 0; q < mat_size_m; ++q)
                            rLeftHandSideMatrix(r, q) += c_m * (ddmi_m(r, q) - ddmf_m(r, q)) * J_m;
                    for (IndexType r = 0; r < mat_size_s; ++r)
                        for (IndexType q = 0; q < mat_size_s; ++q)
                            rLeftHandSideMatrix(mat_size_m + r, mat_size_m + q) += c_s * (ddmi_s(r, q) - ddmf_s(r, q)) * J_s;
                    for (IndexType r = 0; r < mat_size; ++r)
                        for (IndexType q = 0; q < mat_size; ++q) {
                            double pen_rq = 0.0;
                            for (IndexType d = 0; d < 3; ++d) pen_rq += dJ(d, r) * dJ(d, q);
                            // symmetric part dR . [[u]] (reference gap) and consistency part R_c . d[[u]] (current normals)
                            double dnorm = 0.0;
                            for (IndexType d = 0; d < 3; ++d)
                                dnorm += (c_m * (mi_m - mf_m) * da3_m[q][d] + c_s * (mi_s - mf_s) * da3_s[q][d]) * dJ(d, r);
                            rLeftHandSideMatrix(r, q) += dRm[r] * dJ_m[q] + dRm[q] * dJ_mc[r]
                                + dRs[r] * dJ_s[q] + dRs[q] * dJ_sc[r] + dnorm + penalty_corner * pen_rq;
                        }
                }
            }
        }
        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::DeterminantOfJacobianInitial(
        const GeometryType& rGeometry,
        Vector& rDeterminantOfJacobian)
    {
        const IndexType nb_integration_points = rGeometry.IntegrationPointsNumber();
        if (rDeterminantOfJacobian.size() != nb_integration_points) {
            rDeterminantOfJacobian.resize(nb_integration_points, false);
        }

        const SizeType working_space_dimension = rGeometry.WorkingSpaceDimension();
        const SizeType local_space_dimension = rGeometry.LocalSpaceDimension();
        const SizeType nb_nodes = rGeometry.PointsNumber();

        Matrix J = ZeroMatrix(working_space_dimension, local_space_dimension);
        for (IndexType pnt = 0; pnt < nb_integration_points; pnt++)
        {
            const Matrix& r_DN_De = rGeometry.ShapeFunctionsLocalGradients()[pnt];
            J.clear();
            for (IndexType i = 0; i < nb_nodes; ++i) {
                const array_1d<double, 3>& r_coordinates = rGeometry[i].GetInitialPosition();
                for (IndexType k = 0; k < working_space_dimension; ++k) {
                    const double value = r_coordinates[k];
                    for (IndexType m = 0; m < local_space_dimension; ++m) {
                        J(k, m) += value * r_DN_De(i, m);
                    }
                }
            }

            //Compute the tangent and  the normal to the boundary vector
            array_1d<double, 3> local_tangent;
            GetGeometry().GetGeometryPart(0).Calculate(LOCAL_TANGENT, local_tangent);

            array_1d<double, 3> a_1 = column(J, 0);
            array_1d<double, 3> a_2 = column(J, 1);

            rDeterminantOfJacobian[pnt] = norm_2(a_1 * local_tangent[0] + a_2 * local_tangent[1]);
        }
    }

    void CouplingNitscheCondition::CalculatePatchTwistingMoment(
        IndexType IntegrationPointIndex,
        double& rMnt,
        Vector& rFirstVariationMnt,
        Matrix& rSecondVariationMnt,
        const ProcessInfo& rCurrentProcessInfo,
        const PatchType& rPatch,
        const array_1d<double, 3>* pLocalTangent)
    {
        KRATOS_TRY

        const bool is_master = (rPatch == PatchType::Master);
        const auto& r_geometry = GetGeometry().GetGeometryPart(is_master ? 0 : 1);
        const SizeType mat_size_patch = 3 * r_geometry.size();
        const SizeType n_points = r_geometry.IntegrationPointsNumber();

        auto& r_A_ab = is_master ? m_A_ab_covariant_vector_master : m_A_ab_covariant_vector_slave;
        auto& r_B_ab = is_master ? m_B_ab_covariant_vector_master : m_B_ab_covariant_vector_slave;
        auto& r_dA = is_master ? m_dA_vector_master : m_dA_vector_slave;
        auto& r_T = is_master ? m_T_vector_master : m_T_vector_slave;
        auto& r_T_hat = is_master ? m_T_hat_vector_master : m_T_hat_vector_slave;
        auto& r_base = is_master ? m_reference_contravariant_base_master : m_reference_contravariant_base_slave;
        auto& r_n_cov = is_master ? m_n_covariant_vector_master : m_n_covariant_vector_slave;
        auto& r_t_cov = is_master ? m_t_covariant_vector_master : m_t_covariant_vector_slave;
        auto& r_t_con = is_master ? m_t_contravariant_vector_master : m_t_contravariant_vector_slave;
        if (r_A_ab.size() != n_points) r_A_ab.resize(n_points);
        if (r_B_ab.size() != n_points) r_B_ab.resize(n_points);
        if (r_dA.size() != n_points) r_dA.resize(n_points);
        if (r_T.size() != n_points) r_T.resize(n_points);
        if (r_T_hat.size() != n_points) r_T_hat.resize(n_points);
        if (r_base.size() != n_points) r_base.resize(n_points);
        if (r_n_cov.size() != n_points) r_n_cov.resize(n_points);
        if (r_t_cov.size() != n_points) r_t_cov.resize(n_points);
        if (r_t_con.size() != n_points) r_t_con.resize(n_points);

        const Matrix& r_DN = r_geometry.ShapeFunctionsLocalGradients(r_geometry.GetDefaultIntegrationMethod())[IntegrationPointIndex];

        KinematicVariables kinematic_reference(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_reference, r_DN, ConfigurationType::Reference, rPatch);
        r_A_ab[IntegrationPointIndex] = kinematic_reference.a_ab_covariant;
        r_B_ab[IntegrationPointIndex] = kinematic_reference.b_ab_covariant;
        r_dA[IntegrationPointIndex] = kinematic_reference.dA;
        r_n_cov[IntegrationPointIndex] = kinematic_reference.n_covariant;
        r_t_cov[IntegrationPointIndex] = kinematic_reference.t_covariant;
        r_t_con[IntegrationPointIndex] = kinematic_reference.t_contravariant;
        CalculateTransformation(kinematic_reference, r_T[IntegrationPointIndex],
            r_T_hat[IntegrationPointIndex], r_base[IntegrationPointIndex]);

        KinematicVariables kinematic_current(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_current, r_DN, ConfigurationType::Current, rPatch);

        ConstitutiveLaw::Parameters constitutive_law_parameters(
            r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
        ConstitutiveVariables constitutive_membrane(3);
        ConstitutiveVariables constitutive_curvature(3);
        CalculateConstitutiveVariables(IntegrationPointIndex, kinematic_current, constitutive_membrane,
            constitutive_curvature, constitutive_law_parameters, ConstitutiveLaw::StressMeasure_PK2, rPatch);

        // unit reference tangent/conormal of the requested edge direction
        array_1d<double, 3> local_tangent;
        if (pLocalTangent != nullptr) local_tangent = *pLocalTangent;
        else r_geometry.Calculate(LOCAL_TANGENT, local_tangent);
        const array_1d<double, 3> t_vec = local_tangent[0] * kinematic_reference.a1 + local_tangent[1] * kinematic_reference.a2;
        const double t_norm = norm_2(t_vec);
        array_1d<double, 3> n_vec;
        MathUtils<double>::CrossProduct(n_vec, t_vec / t_norm, kinematic_reference.a3);
        const double n1 = inner_prod(kinematic_reference.a1, n_vec), n2 = inner_prod(kinematic_reference.a2, n_vec);
        const double t1 = inner_prod(kinematic_reference.a1, t_vec) / t_norm, t2 = inner_prod(kinematic_reference.a2, t_vec) / t_norm;
        auto mnt = [&](const double m11, const double m22, const double m12) {
            return n1 * (m11 * t1 + m12 * t2) + n2 * (m12 * t1 + m22 * t2);
        };

        const array_1d<double, 3> moment = prod(r_T_hat[IntegrationPointIndex], constitutive_curvature.StressVector);
        rMnt = mnt(moment[0], moment[1], moment[2]);

        Matrix dM = ZeroMatrix(3, mat_size_patch);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, dM, kinematic_current, constitutive_curvature, rPatch);
        std::vector<std::vector<array_1d<double, 3>>> ddM;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, ddM, kinematic_current, constitutive_curvature, rPatch);

        rFirstVariationMnt.resize(mat_size_patch, false);
        rSecondVariationMnt.resize(mat_size_patch, mat_size_patch, false);
        for (IndexType r = 0; r < mat_size_patch; ++r) {
            rFirstVariationMnt[r] = mnt(dM(0, r), dM(1, r), dM(2, r));
            for (IndexType q = 0; q < mat_size_patch; ++q)
                rSecondVariationMnt(r, q) = mnt(ddM[r][q][0], ddM[r][q][1], ddM[r][q][2]);
        }

        KRATOS_CATCH("")
    }

    double CouplingNitscheCondition::CornerOrientationSign(const IndexType GeometryPart) const
    {
        const auto& r_part = GetGeometry().GetGeometryPart(GeometryPart);
        std::vector<double> spans;
        r_part.GetGeometryParent(0).SpansLocalSpace(spans, 0);
        const double t = r_part.IntegrationPoints()[0][0];
        return (std::abs(t - spans.front()) < std::abs(t - spans.back())) ? -1.0 : 1.0;
    }

    void CouplingNitscheCondition::CalculateNitscheStabilizationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

        // Size definitions
        const SizeType number_of_nodes_master = r_geometry_master.size();
        const SizeType number_of_nodes_slave = r_geometry_slave.size();

        const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);

        // Memory allocation
        if (rLeftHandSideMatrix.size1() != mat_size) {
            rLeftHandSideMatrix.resize(mat_size, mat_size, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);

        if (rRightHandSideVector.size() != mat_size) {
                rRightHandSideVector.resize(mat_size, false);
            }
        rRightHandSideVector = ZeroVector(mat_size);
     
        // Integration
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry_master.IntegrationPoints();

        // initial determinant of jacobian 
        Vector determinant_jacobian_vector_initial(integration_points.size());
        DeterminantOfJacobianInitial(r_geometry_master, determinant_jacobian_vector_initial);

        const IntegrationMethod integration_method_master = r_geometry_master.GetDefaultIntegrationMethod();
        const IntegrationMethod integration_method_slave = r_geometry_slave.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_master = r_geometry_master.ShapeFunctionsLocalGradients(integration_method_master);
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_slave = r_geometry_slave.ShapeFunctionsLocalGradients(integration_method_slave);

        const SizeType r_number_of_integration_points_master = r_geometry_master.IntegrationPointsNumber();
        const SizeType r_number_of_integration_points_slave = r_geometry_slave.IntegrationPointsNumber();
        
        // Prepare memory
        if (m_A_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_A_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_A_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_A_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_dA_vector_master.size() != r_number_of_integration_points_master)
            m_dA_vector_master.resize(r_number_of_integration_points_master);
        if (m_dA_vector_slave.size() != r_number_of_integration_points_slave)
            m_dA_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_vector_master.size() != r_number_of_integration_points_master)
            m_T_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_hat_vector_master.size() != r_number_of_integration_points_master)
            m_T_hat_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_hat_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_hat_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_reference_contravariant_base_master.size() != r_number_of_integration_points_master)
            m_reference_contravariant_base_master.resize(r_number_of_integration_points_master);
        if (m_reference_contravariant_base_slave.size() != r_number_of_integration_points_slave)
            m_reference_contravariant_base_slave.resize(r_number_of_integration_points_slave);
        if (m_n_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_n_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_n_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_n_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_t_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_t_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_t_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_t_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_t_contravariant_vector_master.size() != r_number_of_integration_points_master)
            m_t_contravariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_t_contravariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_t_contravariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_B_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_B_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_B_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_B_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);

        //check wheter the size of the element larger than tolerance or not
        array_1d<double, 3> characteristic_length_master;
        array_1d<double, 3> characteristic_length_slave;
        r_geometry_master.GetGeometryParent(0).pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)->Calculate(CHARACTERISTIC_GEOMETRY_LENGTH, characteristic_length_master);
        r_geometry_slave.GetGeometryParent(0).pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)->Calculate(CHARACTERISTIC_GEOMETRY_LENGTH, characteristic_length_slave);

        const double tol_basic = 0.01;
        double characteristic_length = std::max(norm_2(characteristic_length_master), norm_2(characteristic_length_slave));
        double characteristic_area = characteristic_length*characteristic_length;
        double tol_surface_normal = tol_basic*characteristic_area;

        for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
        {
            const Matrix& shape_functions_gradients_i_master = r_shape_functions_gradients_master[point_number];
            const Matrix& shape_functions_gradients_i_slave = r_shape_functions_gradients_slave[point_number];
        
            //Compute Kinematics Reference
            KinematicVariables kinematic_variables_reference_master(
                r_geometry_master.WorkingSpaceDimension());
            
            KinematicVariables kinematic_variables_reference_slave(
                r_geometry_slave.WorkingSpaceDimension());

            CalculateKinematics(
                point_number,
                kinematic_variables_reference_master,shape_functions_gradients_i_master, ConfigurationType::Reference, PatchType::Master);           
            
            CalculateKinematics(
                point_number,
                kinematic_variables_reference_slave,shape_functions_gradients_i_slave, ConfigurationType::Reference, PatchType::Slave);

            m_A_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.a_ab_covariant;
            m_A_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.a_ab_covariant;

            m_B_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.b_ab_covariant;
            m_B_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.b_ab_covariant;

            m_dA_vector_master[point_number] = kinematic_variables_reference_master.dA;
            m_dA_vector_slave[point_number] = kinematic_variables_reference_slave.dA;

            m_n_covariant_vector_master[point_number] = kinematic_variables_reference_master.n_covariant;
            m_n_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.n_covariant;

            m_t_covariant_vector_master[point_number] = kinematic_variables_reference_master.t_covariant;
            m_t_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.t_covariant;

            m_t_contravariant_vector_master[point_number] = kinematic_variables_reference_master.t_contravariant;
            m_t_contravariant_vector_slave[point_number] = kinematic_variables_reference_slave.t_contravariant;

            CalculateTransformation(kinematic_variables_reference_master, m_T_vector_master[point_number], m_T_hat_vector_master[point_number], m_reference_contravariant_base_master[point_number]);
            CalculateTransformation(kinematic_variables_reference_slave, m_T_vector_slave[point_number], m_T_hat_vector_slave[point_number], m_reference_contravariant_base_slave[point_number]);

            // Compute Kinematics Actual
            KinematicVariables kinematic_variables_master(
                r_geometry_master.WorkingSpaceDimension());
            KinematicVariables kinematic_variables_slave(
                r_geometry_slave.WorkingSpaceDimension());
            CalculateKinematics(
                point_number,
                kinematic_variables_master,shape_functions_gradients_i_master, ConfigurationType::Current, PatchType::Master);
            CalculateKinematics(
                point_number,
                kinematic_variables_slave,shape_functions_gradients_i_slave, ConfigurationType::Current, PatchType::Slave);

            // Create constitutive law parameters:
            ConstitutiveLaw::Parameters constitutive_law_parameters_master(
                r_geometry_master, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
            ConstitutiveLaw::Parameters constitutive_law_parameters_slave(
                r_geometry_slave, GetProperties().GetSubProperties().back(), rCurrentProcessInfo);

            ConstitutiveVariables constitutive_variables_membrane_master(3);
            ConstitutiveVariables constitutive_variables_membrane_slave(3);
            ConstitutiveVariables constitutive_variables_curvature_master(3);
            ConstitutiveVariables constitutive_variables_curvature_slave(3);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_master,
                constitutive_variables_membrane_master,
                constitutive_variables_curvature_master,
                constitutive_law_parameters_master,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Master);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_slave,
                constitutive_variables_membrane_slave,
                constitutive_variables_curvature_slave,
                constitutive_law_parameters_slave,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Slave);

            //Prestress component
            array_1d<double, 3> prestress_master = ZeroVector(3);
            array_1d<double, 3> prestress_slave = ZeroVector(3);

            if(this->GetProperties().Has(PRESTRESS))
            {
                prestress_master = GetProperties().GetSubProperties().front()[PRESTRESS]*GetProperties().GetSubProperties().front()[THICKNESS];
                prestress_slave = GetProperties().GetSubProperties().back()[PRESTRESS]*GetProperties().GetSubProperties().back()[THICKNESS];
            }
            array_1d<double, 3> transformed_prestress_master, transformed_prestress_slave;

            Matrix T_pre_master = ZeroMatrix(3, 3);
            Matrix T_pre_slave = ZeroMatrix(3, 3);

            if (Has(LOCAL_PRESTRESS_AXIS_1)) //for anisotropic prestress case
            {
                CalculateTransformationPrestress(T_pre_master, kinematic_variables_master);
                CalculateTransformationPrestress(T_pre_slave, kinematic_variables_slave);
                transformed_prestress_master = prod(T_pre_master, prestress_master);
                transformed_prestress_slave = prod(T_pre_slave, prestress_slave);
            }
            else //for isotropic prestress case
            {
                transformed_prestress_master = prestress_master;
                transformed_prestress_slave = prestress_slave;
            }
            
            constitutive_variables_membrane_master.StressVector += transformed_prestress_master;
            constitutive_variables_membrane_slave.StressVector += transformed_prestress_slave;

            // Compute Variation Shear PK2
            array_1d<double, 2> shear_curvilinear_master = ZeroVector(2);
            array_1d<double, 2> shear_curvilinear_slave = ZeroVector(2);
            std::vector<array_1d<double, 2>> first_variation_shear_curvilinear_master;
            std::vector<array_1d<double, 2>> first_variation_shear_curvilinear_slave;
            std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear_master;
            std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear_slave;
            first_variation_shear_curvilinear_master.resize(mat_size);
            first_variation_shear_curvilinear_slave.resize(mat_size);
            second_variation_shear_curvilinear_master.resize(mat_size);
            second_variation_shear_curvilinear_slave.resize(mat_size);
            for(IndexType i = 0; i < number_of_nodes_master * 3; i++)
            {
                second_variation_shear_curvilinear_master[i].resize(mat_size);
                first_variation_shear_curvilinear_master[i] = ZeroVector(2);
                for(IndexType j = 0; j < number_of_nodes_master * 3; j++)
                {
                    second_variation_shear_curvilinear_master[i][j] = ZeroVector(2);
                }
            }
            for(IndexType i = 0; i < number_of_nodes_slave * 3; i++)
            {
                second_variation_shear_curvilinear_slave[i].resize(mat_size);
                first_variation_shear_curvilinear_slave[i] = ZeroVector(2);

                for(IndexType j = 0; j < number_of_nodes_slave * 3; j++)
                {
                    second_variation_shear_curvilinear_slave[i][j] = ZeroVector(2);
                }
            }
            double twisting_moment_gradient_master = 0.0;
            double twisting_moment_gradient_slave = 0.0;
            Vector first_variation_twisting_moment_gradient_master;
            Vector first_variation_twisting_moment_gradient_slave;
            Matrix second_variation_twisting_moment_gradient_master;
            Matrix second_variation_twisting_moment_gradient_slave;
            CalculateVariationShearPK2(point_number, shear_curvilinear_master, first_variation_shear_curvilinear_master, second_variation_shear_curvilinear_master,
                                    twisting_moment_gradient_master, first_variation_twisting_moment_gradient_master, second_variation_twisting_moment_gradient_master,
                                    kinematic_variables_reference_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateVariationShearPK2(point_number, shear_curvilinear_slave, first_variation_shear_curvilinear_slave, second_variation_shear_curvilinear_slave,
                                    twisting_moment_gradient_slave, first_variation_twisting_moment_gradient_slave, second_variation_twisting_moment_gradient_slave,
                                    kinematic_variables_reference_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);
            // Compute Variation Mixed Curvature
            array_1d<double, 4> mixed_curvature_master = ZeroVector(4);
            array_1d<double, 4> mixed_curvature_slave = ZeroVector(4);
            std::vector<array_1d<double, 4>> first_variation_mixed_curvature_master;
            std::vector<array_1d<double, 4>> first_variation_mixed_curvature_slave;
            std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature_master;
            std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature_slave;
            first_variation_mixed_curvature_master.resize(mat_size);
            first_variation_mixed_curvature_slave.resize(mat_size);
            second_variation_mixed_curvature_master.resize(mat_size);
            second_variation_mixed_curvature_slave.resize(mat_size);
            for(IndexType i = 0; i < number_of_nodes_master * 3; i++)
            {
                second_variation_mixed_curvature_master[i].resize(mat_size);
                first_variation_mixed_curvature_master[i] = ZeroVector(4);
                for(IndexType j = 0; j < number_of_nodes_master * 3; j++)
                {
                    second_variation_mixed_curvature_master[i][j] = ZeroVector(4);
                }
            }
            for(IndexType i = 0; i < number_of_nodes_slave * 3; i++)
            {
                second_variation_mixed_curvature_slave[i].resize(mat_size);
                first_variation_mixed_curvature_slave[i] = ZeroVector(4);

                for(IndexType j = 0; j < number_of_nodes_slave * 3; j++)
                {
                    second_variation_mixed_curvature_slave[i][j] = ZeroVector(4);
                }
            }
            CalculateVariationMixedCurvature(point_number, mixed_curvature_master, first_variation_mixed_curvature_master, second_variation_mixed_curvature_master,
                                            kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateVariationMixedCurvature(point_number, mixed_curvature_slave, first_variation_mixed_curvature_slave, second_variation_mixed_curvature_slave,
                                            kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            // calculate traction vectors
            array_1d<double, 3> traction_vector_master;
            array_1d<double, 3> traction_vector_slave;
            double traction2_master;
            double traction2_slave;

            CalculateTraction(point_number, traction_vector_master, traction2_master, shear_curvilinear_master, twisting_moment_gradient_master, mixed_curvature_master, kinematic_variables_master, constitutive_variables_membrane_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateTraction(point_number, traction_vector_slave, traction2_slave, shear_curvilinear_slave, twisting_moment_gradient_slave, mixed_curvature_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            // calculate the first variations of the 2nd Piola-Kichhoff stresses at the covariant bases
            Matrix first_variations_stress_covariant_master = ZeroMatrix(3, 3*number_of_nodes_master);
            Matrix first_variations_stress_covariant_slave = ZeroMatrix(3, 3*number_of_nodes_slave);

            CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant_master, kinematic_variables_master, constitutive_variables_membrane_master, PatchType::Master);
            CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, PatchType::Slave);

            // calculate first variation of traction vectors
            Matrix first_variations_traction_master = ZeroMatrix(3, 3*number_of_nodes_master);
            Matrix first_variations_traction_slave = ZeroMatrix(3, 3*number_of_nodes_slave);
            Vector first_variations_traction2_master;
            Vector first_variations_traction2_slave;

            CalculateFirstVariationTraction(point_number, first_variations_traction_master, first_variations_traction2_master, traction2_master, first_variations_stress_covariant_master, first_variation_shear_curvilinear_master, first_variation_twisting_moment_gradient_master, mixed_curvature_master, first_variation_mixed_curvature_master, kinematic_variables_master, constitutive_variables_membrane_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateFirstVariationTraction(point_number, first_variations_traction_slave, first_variations_traction2_slave, traction2_slave, first_variations_stress_covariant_slave, first_variation_shear_curvilinear_slave, first_variation_twisting_moment_gradient_slave, mixed_curvature_slave, first_variation_mixed_curvature_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            Matrix first_variations_traction = ZeroMatrix(3, mat_size);
            for (SizeType i=0;i<3 * number_of_nodes_master;++i){
                first_variations_traction(0, i) = first_variations_traction_master(0, i);
                first_variations_traction(1, i) = first_variations_traction_master(1, i);
                first_variations_traction(2, i) = first_variations_traction_master(2, i);
            }
            for (SizeType i=0;i<3 * number_of_nodes_slave;++i){
                first_variations_traction(0, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(0, i);
                first_variations_traction(1, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(1, i);
                first_variations_traction(2, i + 3 * number_of_nodes_master) = -first_variations_traction_slave(2, i);
            }

            //Compute the NURBS basis functions
            Matrix N_master = r_geometry_master.ShapeFunctionsValues();
            Matrix N_slave = r_geometry_slave.ShapeFunctionsValues();

            Matrix r_N_master = ZeroMatrix(3, 3*number_of_nodes_master);
            Matrix r_N_slave = ZeroMatrix(3, 3*number_of_nodes_slave);

            for (IndexType r = 0; r < number_of_nodes_master; r++)
            {
                r_N_master(0, 3 * r) = N_master(0, r);
                r_N_master(1, 3 * r + 1) = N_master(0, r);
                r_N_master(2, 3 * r + 2) = N_master(0, r);
            }

            for (IndexType r = 0; r < number_of_nodes_slave; r++)
            {
                r_N_slave(0, 3 * r) = N_slave(0, r);
                r_N_slave(1, 3 * r + 1) = N_slave(0, r);
                r_N_slave(2, 3 * r + 2) = N_slave(0, r);
            }

            //Compute the necessary products needed for the second variations of the traction vectors
            Matrix Pi_master = ZeroMatrix(3, 3);
            Matrix Pi_slave = ZeroMatrix(3, 3);

            CalculateSecondVariationTractionProduct(point_number, Pi_master, kinematic_variables_master, constitutive_variables_membrane_master, PatchType::Master);
            CalculateSecondVariationTractionProduct(point_number, Pi_slave, kinematic_variables_slave, constitutive_variables_membrane_slave, PatchType::Slave);

            array_1d<double, 3> second_variations_traction_product_vector_master = prod(trans(Pi_master), traction_vector_master);
            array_1d<double, 3> second_variations_traction_product_vector_slave = prod(trans(Pi_slave), traction_vector_slave);
            array_1d<double, 3> second_variations_traction_product_vector_master_slave = prod(trans(Pi_slave), traction_vector_master);
            array_1d<double, 3> second_variations_traction_product_vector_slave_master = prod(trans(Pi_master), traction_vector_slave);

            // calculate second variation of traction vectors
            Matrix second_variations_traction_master = ZeroMatrix(3 * number_of_nodes_master, 3 * number_of_nodes_master);
            Matrix second_variations_traction_slave = ZeroMatrix(3 * number_of_nodes_slave, 3 * number_of_nodes_slave);

            if(norm_2(kinematic_variables_reference_master.a3_tilde) > tol_surface_normal && norm_2(kinematic_variables_reference_slave.a3_tilde) > tol_surface_normal)
            {
                CalculateSecondVariationTraction(point_number, second_variations_traction_master, traction2_master, first_variations_traction2_master, second_variation_shear_curvilinear_master, second_variation_twisting_moment_gradient_master, mixed_curvature_master, first_variation_mixed_curvature_master, second_variation_mixed_curvature_master, kinematic_variables_master, first_variations_stress_covariant_master, constitutive_variables_curvature_master, traction_vector_master, traction_vector_slave,
                                                 second_variations_traction_product_vector_master, second_variations_traction_product_vector_slave_master, PatchType::Master);
                CalculateSecondVariationTraction(point_number, second_variations_traction_slave, traction2_slave, first_variations_traction2_slave, second_variation_shear_curvilinear_slave, second_variation_twisting_moment_gradient_slave, mixed_curvature_slave, first_variation_mixed_curvature_slave, second_variation_mixed_curvature_slave, kinematic_variables_slave, first_variations_stress_covariant_slave, constitutive_variables_curvature_slave, traction_vector_master, traction_vector_slave,
                                                 second_variations_traction_product_vector_slave, second_variations_traction_product_vector_master_slave, PatchType::Slave);
            }
            
            // Differential area
            const double integration_weight = integration_points[point_number].Weight();
            double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
            const double gammaTilde = 0.5;

            // Assembly
            noalias(rLeftHandSideMatrix) += 2 * prod(trans(first_variations_traction), first_variations_traction)
                * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;
        

            for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_master; j++)
                {
                    rLeftHandSideMatrix(i, j) += second_variations_traction_master(i, j) * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;
                }
            }

            for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_slave; j++)
                {
                    rLeftHandSideMatrix(i + 3 * number_of_nodes_master, j + 3 * number_of_nodes_master) += second_variations_traction_slave(i, j) * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;
                }
            }
        }
        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::CalculateNitscheStabilizationRotationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

        // Size definitions
        const SizeType number_of_nodes_master = r_geometry_master.size();
        const SizeType number_of_nodes_slave = r_geometry_slave.size();

        const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);

        // Memory allocation
        if (rLeftHandSideMatrix.size1() != mat_size) {
            rLeftHandSideMatrix.resize(mat_size, mat_size, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);

        if (rRightHandSideVector.size() != mat_size) {
                rRightHandSideVector.resize(mat_size, false);
            }
        rRightHandSideVector = ZeroVector(mat_size);
     
        // Integration
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry_master.IntegrationPoints();

        // initial determinant of jacobian 
        Vector determinant_jacobian_vector_initial(integration_points.size());
        DeterminantOfJacobianInitial(r_geometry_master, determinant_jacobian_vector_initial);

        const IntegrationMethod integration_method_master = r_geometry_master.GetDefaultIntegrationMethod();
        const IntegrationMethod integration_method_slave = r_geometry_slave.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_master = r_geometry_master.ShapeFunctionsLocalGradients(integration_method_master);
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_slave = r_geometry_slave.ShapeFunctionsLocalGradients(integration_method_slave);

        const SizeType r_number_of_integration_points_master = r_geometry_master.IntegrationPointsNumber();
        const SizeType r_number_of_integration_points_slave = r_geometry_slave.IntegrationPointsNumber();
        
        // Prepare memory
        if (m_A_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_A_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_A_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_A_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_dA_vector_master.size() != r_number_of_integration_points_master)
            m_dA_vector_master.resize(r_number_of_integration_points_master);
        if (m_dA_vector_slave.size() != r_number_of_integration_points_slave)
            m_dA_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_vector_master.size() != r_number_of_integration_points_master)
            m_T_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_T_hat_vector_master.size() != r_number_of_integration_points_master)
            m_T_hat_vector_master.resize(r_number_of_integration_points_master);
        if (m_T_hat_vector_slave.size() != r_number_of_integration_points_slave)
            m_T_hat_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_reference_contravariant_base_master.size() != r_number_of_integration_points_master)
            m_reference_contravariant_base_master.resize(r_number_of_integration_points_master);
        if (m_reference_contravariant_base_slave.size() != r_number_of_integration_points_slave)
            m_reference_contravariant_base_slave.resize(r_number_of_integration_points_slave);
        if (m_n_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_n_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_n_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_n_covariant_vector_slave.resize(r_number_of_integration_points_slave);
        if (m_B_ab_covariant_vector_master.size() != r_number_of_integration_points_master)
            m_B_ab_covariant_vector_master.resize(r_number_of_integration_points_master);
        if (m_B_ab_covariant_vector_slave.size() != r_number_of_integration_points_slave)
            m_B_ab_covariant_vector_slave.resize(r_number_of_integration_points_slave);

        //check wheter the size of the element larger than tolerance or not
        array_1d<double, 3> characteristic_length_master;
        array_1d<double, 3> characteristic_length_slave;
        r_geometry_master.GetGeometryParent(0).pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)->Calculate(CHARACTERISTIC_GEOMETRY_LENGTH, characteristic_length_master);
        r_geometry_slave.GetGeometryParent(0).pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)->Calculate(CHARACTERISTIC_GEOMETRY_LENGTH, characteristic_length_slave);

        const double tol_basic = 0.01;
        double characteristic_length = std::max(norm_2(characteristic_length_master), norm_2(characteristic_length_slave));
        double characteristic_area = characteristic_length*characteristic_length;
        double tol_surface_normal = tol_basic*characteristic_area;

        for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
        {
            const Matrix& shape_functions_gradients_i_master = r_shape_functions_gradients_master[point_number];
            const Matrix& shape_functions_gradients_i_slave = r_shape_functions_gradients_slave[point_number];
        
            //Compute Kinematics Reference
            KinematicVariables kinematic_variables_reference_master(
                r_geometry_master.WorkingSpaceDimension());
            
            KinematicVariables kinematic_variables_reference_slave(
                r_geometry_slave.WorkingSpaceDimension());

            CalculateKinematics(
                point_number,
                kinematic_variables_reference_master,shape_functions_gradients_i_master, ConfigurationType::Reference, PatchType::Master);           
            
            CalculateKinematics(
                point_number,
                kinematic_variables_reference_slave,shape_functions_gradients_i_slave, ConfigurationType::Reference, PatchType::Slave);

            m_A_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.a_ab_covariant;
            m_A_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.a_ab_covariant;

            m_B_ab_covariant_vector_master[point_number] = kinematic_variables_reference_master.b_ab_covariant;
            m_B_ab_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.b_ab_covariant;

            m_dA_vector_master[point_number] = kinematic_variables_reference_master.dA;
            m_dA_vector_slave[point_number] = kinematic_variables_reference_slave.dA;

            m_n_covariant_vector_master[point_number] = kinematic_variables_reference_master.n_covariant;
            m_n_covariant_vector_slave[point_number] = kinematic_variables_reference_slave.n_covariant;

            CalculateTransformation(kinematic_variables_reference_master, m_T_vector_master[point_number], m_T_hat_vector_master[point_number], m_reference_contravariant_base_master[point_number]);
            CalculateTransformation(kinematic_variables_reference_slave, m_T_vector_slave[point_number], m_T_hat_vector_slave[point_number], m_reference_contravariant_base_slave[point_number]);

            // Compute Kinematics Actual
            KinematicVariables kinematic_variables_master(
                r_geometry_master.WorkingSpaceDimension());
            KinematicVariables kinematic_variables_slave(
                r_geometry_slave.WorkingSpaceDimension());
            CalculateKinematics(
                point_number,
                kinematic_variables_master,shape_functions_gradients_i_master, ConfigurationType::Current, PatchType::Master);
            CalculateKinematics(
                point_number,
                kinematic_variables_slave,shape_functions_gradients_i_slave, ConfigurationType::Current, PatchType::Slave);

            // Create constitutive law parameters:
            ConstitutiveLaw::Parameters constitutive_law_parameters_master(
                r_geometry_master, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
            ConstitutiveLaw::Parameters constitutive_law_parameters_slave(
                r_geometry_slave, GetProperties().GetSubProperties().back(), rCurrentProcessInfo);

            ConstitutiveVariables constitutive_variables_membrane_master(3);
            ConstitutiveVariables constitutive_variables_membrane_slave(3);
            ConstitutiveVariables constitutive_variables_curvature_master(3);
            ConstitutiveVariables constitutive_variables_curvature_slave(3);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_master,
                constitutive_variables_membrane_master,
                constitutive_variables_curvature_master,
                constitutive_law_parameters_master,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Master);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_slave,
                constitutive_variables_membrane_slave,
                constitutive_variables_curvature_slave,
                constitutive_law_parameters_slave,
                ConstitutiveLaw::StressMeasure_PK2,
                PatchType::Slave);

            //Prestress component
            array_1d<double, 3> prestress_master = ZeroVector(3);
            array_1d<double, 3> prestress_slave = ZeroVector(3);
            array_1d<double, 3> transformed_prestress_master, transformed_prestress_slave;

            Matrix T_pre_master = ZeroMatrix(3, 3);
            Matrix T_pre_slave = ZeroMatrix(3, 3);

            if (Has(LOCAL_PRESTRESS_AXIS_1)) //for anisotropic prestress case
            {
                CalculateTransformationPrestress(T_pre_master, kinematic_variables_master);
                CalculateTransformationPrestress(T_pre_slave, kinematic_variables_slave);
                transformed_prestress_master = prod(T_pre_master, prestress_master);
                transformed_prestress_slave = prod(T_pre_slave, prestress_slave);
            }
            else //for isotropic prestress case
            {
                transformed_prestress_master = prestress_master;
                transformed_prestress_slave = prestress_slave;
            }
            
            constitutive_variables_membrane_master.StressVector += transformed_prestress_master;
            constitutive_variables_membrane_slave.StressVector += transformed_prestress_slave;

            //Calculate moment vectors
            array_1d<double, 3> moment_vector_master;
            array_1d<double, 3> moment_vector_slave;

            CalculateMoment(point_number, moment_vector_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateMoment(point_number, moment_vector_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            //Calculate moment T2
            array_1d<double, 3> T2_master = kinematic_variables_master.t / norm_2(kinematic_variables_master.t);
            array_1d<double, 3> T2_slave = kinematic_variables_slave.t / norm_2(kinematic_variables_slave.t);

            array_1d<double, 3> T1_master = kinematic_variables_master.n / norm_2(kinematic_variables_master.n);
            array_1d<double, 3> T1_slave = kinematic_variables_slave.n / norm_2(kinematic_variables_slave.n);

            bool opposite_direction_of_trims = true; 
            if (inner_prod(T2_master, T2_slave) > 0) // tangents have the same direction
            {
                opposite_direction_of_trims = false;
            }

            Matrix first_variations_T1_master = ZeroMatrix(3, 3 * number_of_nodes_master);
            Matrix first_variations_T1_slave = ZeroMatrix(3, 3 * number_of_nodes_slave);
            CalculateFirstVariationT1(point_number, first_variations_T1_master, T1_master, kinematic_variables_master, PatchType::Master);
            CalculateFirstVariationT1(point_number, first_variations_T1_slave, T1_slave, kinematic_variables_slave, PatchType::Slave);

            //compute second variation tangent
            std::vector<std::vector<array_1d<double, 3>>> second_variations_T1_master;
            std::vector<std::vector<array_1d<double, 3>>> second_variations_T1_slave;

            second_variations_T1_master.resize(3 * number_of_nodes_master);
            second_variations_T1_slave.resize(3 * number_of_nodes_slave);

            for(SizeType i = 0; i < 3 * number_of_nodes_master; i++)
            {
                second_variations_T1_master[i].resize(3 * number_of_nodes_master);
            }

            for(SizeType i = 0; i < 3 * number_of_nodes_slave; i++)
            {
                second_variations_T1_slave[i].resize(3 * number_of_nodes_slave);
            }

            CalculateSecondVariationT1(point_number, second_variations_T1_master, first_variations_T1_master, T1_master, kinematic_variables_master, PatchType::Master);
            CalculateSecondVariationT1(point_number, second_variations_T1_slave, first_variations_T1_slave, T1_slave, kinematic_variables_slave, PatchType::Slave);

            // Compute the moment projection
            double moment_T2;
            double moment_T2_master = inner_prod(moment_vector_master, T1_master);
            double moment_T2_slave = inner_prod(moment_vector_slave, T1_slave);

            if (opposite_direction_of_trims)
            {
                moment_T2 = moment_T2_master + moment_T2_slave;
            }
            else
            {
                moment_T2 = moment_T2_master - moment_T2_slave;
            }

            //Calculate the first variations of the 2nd Piola-Kichhoff moments at the covariant bases
            Matrix first_variations_moment_covariant_master = ZeroMatrix(3, 3 * number_of_nodes_master);
            Matrix first_variations_moment_covariant_slave = ZeroMatrix(3, 3 * number_of_nodes_slave);

            CalculateFirstVariationMomentCovariant(point_number, first_variations_moment_covariant_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateFirstVariationMomentCovariant(point_number, first_variations_moment_covariant_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            //Calculate first variation of moment vectors T2
            Vector first_variations_moment_master_T2 = ZeroVector(number_of_nodes_master * 3);
            Vector first_variations_moment_slave_T2 = ZeroVector(number_of_nodes_slave * 3);
            Vector first_variations_moment_T2 = ZeroVector(mat_size);

            CalculateFirstVariationMomentT2(point_number, first_variations_moment_master_T2, first_variations_moment_covariant_master, first_variations_T1_master,
                                               T1_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateFirstVariationMomentT2(point_number, first_variations_moment_slave_T2, first_variations_moment_covariant_slave, first_variations_T1_slave,
                                            T1_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
            {
                first_variations_moment_T2(i) = first_variations_moment_master_T2(i);
            }

            for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
            {
                if (opposite_direction_of_trims)
                {
                    first_variations_moment_T2(i + 3 * number_of_nodes_master) = first_variations_moment_slave_T2(i);
                }
                else
                {
                    first_variations_moment_T2(i + 3 * number_of_nodes_master) = -first_variations_moment_slave_T2(i);
                }
            }

            //Compute the necessary products needed for the second variations of the traction vectors
            Matrix Pi_master = ZeroMatrix(3, 3);
            Matrix Pi_slave = ZeroMatrix(3, 3);

            CalculateSecondVariationMomentProduct(point_number, Pi_master, kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
            CalculateSecondVariationMomentProduct(point_number, Pi_slave, kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

            array_1d<double, 3> second_variations_moment_product_vector_master = prod(trans(Pi_master), T1_master);
            array_1d<double, 3> second_variations_moment_product_vector_slave = prod(trans(Pi_slave), T1_slave);
            array_1d<double, 3> second_variations_moment_product_vector_master_slave = prod(trans(Pi_slave), T1_master);
            array_1d<double, 3> second_variations_moment_product_vector_slave_master = prod(trans(Pi_master), T1_slave);

            //Calculate second variation of moment vectors
            Matrix second_variations_moment_master = ZeroMatrix(3 * number_of_nodes_master, 3 * number_of_nodes_master);
            Matrix second_variations_moment_slave = ZeroMatrix(3 * number_of_nodes_slave, 3 * number_of_nodes_slave);

            if(norm_2(kinematic_variables_reference_master.a3_tilde) > tol_surface_normal && norm_2(kinematic_variables_reference_slave.a3_tilde) > tol_surface_normal)
            {
                CalculateSecondVariationMomentT2(point_number, second_variations_moment_master, kinematic_variables_master, first_variations_moment_covariant_master, first_variations_T1_master, T1_master, T1_slave,
                                                second_variations_moment_product_vector_master, second_variations_moment_product_vector_slave_master, PatchType::Master);
                CalculateSecondVariationMomentT2(point_number, second_variations_moment_slave, kinematic_variables_slave, first_variations_moment_covariant_slave, first_variations_T1_slave, T1_slave, T1_master,
                                                second_variations_moment_product_vector_slave, second_variations_moment_product_vector_master_slave, PatchType::Slave);

                CalculateAdditionalSecondVariationMomentT2(point_number, second_variations_moment_master, kinematic_variables_master, first_variations_moment_covariant_master, first_variations_T1_master, second_variations_T1_master, T1_master, T1_slave,
                                                moment_vector_master, moment_vector_master, constitutive_variables_curvature_master, PatchType::Master);
                CalculateAdditionalSecondVariationMomentT2(point_number, second_variations_moment_slave, kinematic_variables_slave, first_variations_moment_covariant_slave,first_variations_T1_slave, second_variations_T1_slave, T1_slave, T1_master,
                                                moment_vector_slave, moment_vector_slave, constitutive_variables_curvature_slave, PatchType::Slave);

                second_variations_moment_master *= moment_T2;
                second_variations_moment_slave *= moment_T2;

                if (!opposite_direction_of_trims)
                    second_variations_moment_slave *= -1;
            }
            
            // Differential area
            const double integration_weight = integration_points[point_number].Weight();
            const double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
            const double gammaTilde = 0.5;

            // Assembly
            for (IndexType i = 0; i < mat_size; ++i)
            {
                for (IndexType j = 0; j < mat_size; ++j)
                {
                    rLeftHandSideMatrix(i, j) += (first_variations_moment_T2(i) * first_variations_moment_T2(j) * 2) * integration_weight * determinant_jacobian  * gammaTilde * gammaTilde;
                }
            }

            for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_master; j++)
                {
                    rLeftHandSideMatrix(i, j) += second_variations_moment_master(i, j) * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;
                }
            }

            for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_slave; j++)
                {
                    rLeftHandSideMatrix(i + 3 * number_of_nodes_master, j + 3 * number_of_nodes_master) += second_variations_moment_slave(i, j) * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;
                }
            }

            if(norm_2(kinematic_variables_reference_master.a3_tilde) < tol_surface_normal || norm_2(kinematic_variables_reference_slave.a3_tilde) < tol_surface_normal)
            {
                for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
                {
                    for (IndexType j = 0; j < 3 * number_of_nodes_master; j++)
                    {
                        rLeftHandSideMatrix(i, j) *= 0.0;
                    }
                }

                for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
                {
                    for (IndexType j = 0; j < 3 * number_of_nodes_slave; j++)
                    {
                        rLeftHandSideMatrix(i + 3 * number_of_nodes_master, j + 3 * number_of_nodes_master) *= 0.0;
                    }
                }
            }
        }
        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::CalculateTraction(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rTraction,
        double& rTraction2,
        array_1d<double, 2> rShear,
        const double TwistingMomentGradient,
        array_1d<double, 4>& rMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        // Transform the 2nd Piola-kirchhoff stresses and moments in the covariant systems
        array_1d<double, 3> stress_vector_covariant;
        array_1d<double, 3> moment_vector_covariant;
        array_1d<double, 2> n_covariant_vector;
        array_1d<double, 2> t_covariant_vector;
        array_1d<double, 2> t_contravariant_vector;

        if (rPatch==PatchType::Master)
        {
            stress_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_master[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            stress_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_slave[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_slave[IntegrationPointIndex];
        }

        // Compute the stress components
        Matrix Palphabeta = ZeroMatrix(3, 3);
        Palphabeta(0,0) = stress_vector_covariant[0];
        Palphabeta(1,1) = stress_vector_covariant[1];
        Palphabeta(0,1) = stress_vector_covariant[2];
        Palphabeta(1,0) = Palphabeta(0,1);
        Palphabeta(0,2) = rShear[0];
        Palphabeta(1,2) = rShear[1];
        Palphabeta(2,0) = rShear[0];
        Palphabeta(2,1) = rShear[1];

        // Compute the moment components
        Matrix Malphabeta = ZeroMatrix(2, 2);
        Malphabeta(0,0) = moment_vector_covariant[0];
        Malphabeta(1,1) = moment_vector_covariant[1];
        Malphabeta(0,1) = moment_vector_covariant[2];
        Malphabeta(1,0) = Malphabeta(0,1);

        double traction_0 = Palphabeta(0,0)*n_covariant_vector[0]+Palphabeta(0,1)*n_covariant_vector[1]
                          - Malphabeta(0,0)*n_covariant_vector[0]*rMixedCurvature[0]
                          - Malphabeta(0,1)*n_covariant_vector[1]*rMixedCurvature[0]
                          - Malphabeta(1,0)*n_covariant_vector[0]*rMixedCurvature[2]
                          - Malphabeta(1,1)*n_covariant_vector[1]*rMixedCurvature[2];
        double traction_1 = Palphabeta(1,0)*n_covariant_vector[0]+Palphabeta(1,1)*n_covariant_vector[1]
                          - Malphabeta(0,0)*n_covariant_vector[0]*rMixedCurvature[3]
                          - Malphabeta(0,1)*n_covariant_vector[1]*rMixedCurvature[3]
                          - Malphabeta(1,0)*n_covariant_vector[0]*rMixedCurvature[1]
                          - Malphabeta(1,1)*n_covariant_vector[1]*rMixedCurvature[1];
        double traction_2 = Palphabeta(2,0)*n_covariant_vector[0]+Palphabeta(2,1)*n_covariant_vector[1] + TwistingMomentGradient;

        const double Mt1 = Malphabeta(0,0)*t_covariant_vector[0] + Malphabeta(0,1)*t_covariant_vector[1]; // M^{1b} t_b
        const double Mt2 = Malphabeta(1,0)*t_covariant_vector[0] + Malphabeta(1,1)*t_covariant_vector[1]; // M^{2b} t_b
        double Mnt = n_covariant_vector[0]*Mt1 + n_covariant_vector[1]*Mt2;
        if (OmitInPlaneTwist()) Mnt = 0.0;

        const double b1t = rMixedCurvature[0]*t_contravariant_vector[0] + rMixedCurvature[2]*t_contravariant_vector[1]; // b^1_1 t^1 + b^1_2 t^2
        const double b2t = rMixedCurvature[3]*t_contravariant_vector[0] + rMixedCurvature[1]*t_contravariant_vector[1]; // b^2_1 t^1 + b^2_2 t^2

        traction_0 += -Mnt * b1t;
        traction_1 += -Mnt * b2t;

        // Compute the traction vectors
        rTraction[0] = rActualKinematic.a1[0]*traction_0 + rActualKinematic.a2[0]*traction_1 + rActualKinematic.a3[0]*traction_2;
        rTraction[1] = rActualKinematic.a1[1]*traction_0 + rActualKinematic.a2[1]*traction_1 + rActualKinematic.a3[1]*traction_2;
        rTraction[2] = rActualKinematic.a1[2]*traction_0 + rActualKinematic.a2[2]*traction_1 + rActualKinematic.a3[2]*traction_2;
        rTraction2 = traction_2;
    }

    void CouplingNitscheCondition::CalculateVariationShearPK2(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rShear,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        std::vector<std::vector<array_1d<double, 2>>>& rSecondVariationShear,
        double& rTwistingMomentGradient,
        Vector& rFirstVariationTwistingMomentGradient,
        Matrix& rSecondVariationTwistingMomentGradient,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {

        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        // Compute Variation Moment
        array_1d<double, 3> moment_curvilinear = ZeroVector(3);
        array_1d<double, 3> moment_cartesian = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_moment_curvilinear;
        std::vector<array_1d<double, 3>> first_variation_moment_cartesian;
        std::vector<std::vector<array_1d<double, 3>>> second_variation_moment_curvilinear;
        std::vector<std::vector<array_1d<double, 3>>> second_variation_moment_cartesian;
        first_variation_moment_curvilinear.resize(mat_size);
        first_variation_moment_cartesian.resize(mat_size);
        second_variation_moment_curvilinear.resize(mat_size);
        second_variation_moment_cartesian.resize(mat_size);
        for(IndexType i = 0; i < mat_size; i++)
        {
            second_variation_moment_curvilinear[i].resize(mat_size);
            second_variation_moment_cartesian[i].resize(mat_size);
            first_variation_moment_curvilinear[i] = ZeroVector(3);
            first_variation_moment_cartesian[i] = ZeroVector(3);

            for(IndexType j = 0; j < mat_size; j++)
            {
                second_variation_moment_curvilinear[i][j] = ZeroVector(3);
                second_variation_moment_cartesian[i][j] = ZeroVector(3);
            }
        }
        CalculateVariationMoment(IntegrationPointIndex, moment_curvilinear, moment_cartesian, first_variation_moment_curvilinear, first_variation_moment_cartesian,
                                second_variation_moment_curvilinear, second_variation_moment_cartesian, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        // Compute Variation Derivative Moment
        array_1d<array_1d<double, 3>, 2> derivative_moment_curvilinear;
        derivative_moment_curvilinear[0] = ZeroVector(3);
        derivative_moment_curvilinear[1] = ZeroVector(3);
        array_1d<std::vector<array_1d<double, 3>>,2> first_variation_derivative_moment_curvilinear;
        array_1d<std::vector<std::vector<array_1d<double, 3>>>,2> second_variation_derivative_moment_curvilinear;
        first_variation_derivative_moment_curvilinear[0].resize(mat_size);
        first_variation_derivative_moment_curvilinear[1].resize(mat_size);
        second_variation_derivative_moment_curvilinear[0].resize(mat_size);
        second_variation_derivative_moment_curvilinear[1].resize(mat_size);
        for(IndexType i = 0; i < mat_size; i++)
        {
            second_variation_derivative_moment_curvilinear[0][i].resize(mat_size);
            second_variation_derivative_moment_curvilinear[1][i].resize(mat_size);
            first_variation_derivative_moment_curvilinear[0][i] = ZeroVector(3);
            first_variation_derivative_moment_curvilinear[1][i] = ZeroVector(3);

            for(IndexType j = 0; j < mat_size; j++)
            {
                second_variation_derivative_moment_curvilinear[0][i][j] = ZeroVector(3);
                second_variation_derivative_moment_curvilinear[1][i][j] = ZeroVector(3);
            }
        }
        CalculateVariationDerivativeMoment(IntegrationPointIndex, derivative_moment_curvilinear, first_variation_derivative_moment_curvilinear, second_variation_derivative_moment_curvilinear,
                                          moment_cartesian, first_variation_moment_cartesian, second_variation_moment_cartesian, rReferenceKinematic, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        // 0. Calculate Metric
        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);
        array_1d<double, 3> a_contravariant_1 = ZeroVector(3);
        array_1d<double, 3> a_contravariant_2 = ZeroVector(3);

        if (rPatch==PatchType::Master)
        {
            a_contravariant_1 = m_reference_contravariant_base_master[IntegrationPointIndex][0];
            a_contravariant_2 = m_reference_contravariant_base_master[IntegrationPointIndex][1];
        }
        else
        {
            a_contravariant_1 = m_reference_contravariant_base_slave[IntegrationPointIndex][0];
            a_contravariant_2 = m_reference_contravariant_base_slave[IntegrationPointIndex][1];
        }

        for (SizeType i = 0; i < number_of_control_points; ++i)
        {
            A1_1[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 0);
            A1_1[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 0);
            A1_1[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 0);

            A1_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 1);
            A1_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 1);
            A1_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 1);

            A2_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 2);
            A2_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 2);
            A2_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 2);
        }

        //Christoffel symbols
        double gamma1_11 = inner_prod(A1_1, a_contravariant_1);
        double gamma1_12 = inner_prod(A1_2, a_contravariant_1);
        double gamma1_22 = inner_prod(A2_2, a_contravariant_1);
        double gamma2_11 = inner_prod(A1_1, a_contravariant_2);
        double gamma2_12 = inner_prod(A1_2, a_contravariant_2);
        double gamma2_22 = inner_prod(A2_2, a_contravariant_2);

        // 1. Calculate Shear 
        rShear[0] = derivative_moment_curvilinear[0][0] + derivative_moment_curvilinear[1][2] 
                  + moment_curvilinear[0]*(gamma1_11 + gamma2_12) + moment_curvilinear[2]*(gamma1_12 + gamma2_22) 
                  + moment_curvilinear[0]*gamma1_11 + moment_curvilinear[1]*gamma1_22 + moment_curvilinear[2]*gamma1_12 + moment_curvilinear[2]*gamma1_12;
        rShear[1] = derivative_moment_curvilinear[0][2] + derivative_moment_curvilinear[1][1]
                  + moment_curvilinear[2]*(gamma1_11 + gamma2_12) + moment_curvilinear[1]*(gamma1_12 + gamma2_22)
                  + moment_curvilinear[0]*gamma2_11 + moment_curvilinear[1]*gamma2_22 + moment_curvilinear[2]*gamma2_12 + moment_curvilinear[2]*gamma2_12;

        // 1b. Calculate the "(M^{ab} n_a t_b),t" contribution 
        array_1d<double, 2> n_covariant_vector;
        array_1d<double, 2> t_covariant_vector;
        array_1d<double, 2> t_contravariant_vector;
        if (rPatch==PatchType::Master)
        {
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_master[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_slave[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_slave[IntegrationPointIndex];
        }

        array_1d<double, 2> derivative_tangent; 
        array_1d<double, 2> derivative_normal; 
        CalculateDerivativesTangentNormal(IntegrationPointIndex, derivative_tangent, derivative_normal, rReferenceKinematic, rPatch);

        // Contracted Christoffel symbols: GammaC^a_l = Gamma^a_{l g} t^g
        const double t1c = t_contravariant_vector[0];
        const double t2c = t_contravariant_vector[1];
        const double gammaC1_1 = gamma1_11*t1c + gamma1_12*t2c;
        const double gammaC1_2 = gamma1_12*t1c + gamma1_22*t2c;
        const double gammaC2_1 = gamma2_11*t1c + gamma2_12*t2c;
        const double gammaC2_2 = gamma2_12*t1c + gamma2_22*t2c;

        // rTwistingMomentGradient is linear in M^{ab} and its curvilinear derivatives 
        auto CalculateTwistingMomentGradient = [&](
            const double M11, const double M22, const double M12,
            const double dM_dtheta1_11, const double dM_dtheta1_22, const double dM_dtheta1_12,
            const double dM_dtheta2_11, const double dM_dtheta2_22, const double dM_dtheta2_12) -> double
        {
            const double Mn1 = M11*n_covariant_vector[0] + M12*n_covariant_vector[1]; // M^{1b} n_b
            const double Mn2 = M12*n_covariant_vector[0] + M22*n_covariant_vector[1]; // M^{2b} n_b
            const double Mt1 = M11*t_covariant_vector[0] + M12*t_covariant_vector[1]; // M^{1b} t_b
            const double Mt2 = M12*t_covariant_vector[0] + M22*t_covariant_vector[1]; // M^{2b} t_b

            // M^{ab}_{,g} t^g : plain directional derivative of M along the boundary curve
            const double dM11_t = dM_dtheta1_11*t1c + dM_dtheta2_11*t2c;
            const double dM22_t = dM_dtheta1_22*t1c + dM_dtheta2_22*t2c;
            const double dM12_t = dM_dtheta1_12*t1c + dM_dtheta2_12*t2c;

            // M^{ab}_{|g} t^g : covariant directional derivative of M along the boundary curve
            const double DM11_t = dM11_t + 2.0*(gammaC1_1*M11 + gammaC1_2*M12);
            const double DM22_t = dM22_t + 2.0*(gammaC2_1*M12 + gammaC2_2*M22);
            const double DM12_t = dM12_t + gammaC1_1*M12 + gammaC1_2*M22 + gammaC2_1*M11 + gammaC2_2*M12;

            // Term 1: M^{ab}_{|g} n_a t_b t^g
            const double term1 = n_covariant_vector[0]*t_covariant_vector[0]*DM11_t
                        + (n_covariant_vector[0]*t_covariant_vector[1] + n_covariant_vector[1]*t_covariant_vector[0])*DM12_t
                        + n_covariant_vector[1]*t_covariant_vector[1]*DM22_t;

            // Term 2: M^{ab} n_a * (t_{b|g} t^g)
            const double term2 = Mn1*derivative_tangent[0] + Mn2*derivative_tangent[1];

            // Term 3: M^{ab} t_b * (n_{a|g} t^g)
            const double term3 = Mt1*derivative_normal[0] + Mt2*derivative_normal[1];

            return term1 + term2 + term3;
        };

        rTwistingMomentGradient = CalculateTwistingMomentGradient(
            moment_curvilinear[0], moment_curvilinear[1], moment_curvilinear[2],
            derivative_moment_curvilinear[0][0], derivative_moment_curvilinear[0][1], derivative_moment_curvilinear[0][2],
            derivative_moment_curvilinear[1][0], derivative_moment_curvilinear[1][1], derivative_moment_curvilinear[1][2]);

        rFirstVariationTwistingMomentGradient = ZeroVector(mat_size);
        for (IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationTwistingMomentGradient[r] = CalculateTwistingMomentGradient(
                first_variation_moment_curvilinear[r][0], first_variation_moment_curvilinear[r][1], first_variation_moment_curvilinear[r][2],
                first_variation_derivative_moment_curvilinear[0][r][0], first_variation_derivative_moment_curvilinear[0][r][1], first_variation_derivative_moment_curvilinear[0][r][2],
                first_variation_derivative_moment_curvilinear[1][r][0], first_variation_derivative_moment_curvilinear[1][r][1], first_variation_derivative_moment_curvilinear[1][r][2]);
        }

        rSecondVariationTwistingMomentGradient = ZeroMatrix(mat_size, mat_size);
        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s <= r; s++)
            {
                rSecondVariationTwistingMomentGradient(r, s) = CalculateTwistingMomentGradient(
                    second_variation_moment_curvilinear[r][s][0], second_variation_moment_curvilinear[r][s][1], second_variation_moment_curvilinear[r][s][2],
                    second_variation_derivative_moment_curvilinear[0][r][s][0], second_variation_derivative_moment_curvilinear[0][r][s][1], second_variation_derivative_moment_curvilinear[0][r][s][2],
                    second_variation_derivative_moment_curvilinear[1][r][s][0], second_variation_derivative_moment_curvilinear[1][r][s][1], second_variation_derivative_moment_curvilinear[1][r][s][2]);
                rSecondVariationTwistingMomentGradient(s, r) = rSecondVariationTwistingMomentGradient(r, s);
            }
        }

        // 2. Calculate First Variation Shear
        for(IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationShear[r][0] = first_variation_derivative_moment_curvilinear[0][r][0] + first_variation_derivative_moment_curvilinear[1][r][2]
                                    + first_variation_moment_curvilinear[r][0]*(gamma1_11 + gamma2_12) + first_variation_moment_curvilinear[r][2]*(gamma1_12 + gamma2_22) + first_variation_moment_curvilinear[r][0]*gamma1_11 + first_variation_moment_curvilinear[r][1]*gamma1_22
                                    + first_variation_moment_curvilinear[r][2]*gamma1_12 + first_variation_moment_curvilinear[r][2]*gamma1_12;
            rFirstVariationShear[r][1] = first_variation_derivative_moment_curvilinear[0][r][2] + first_variation_derivative_moment_curvilinear[1][r][1]
                                    + first_variation_moment_curvilinear[r][2]*(gamma1_11 + gamma2_12) + first_variation_moment_curvilinear[r][1]*(gamma1_12 + gamma2_22) + first_variation_moment_curvilinear[r][0]*gamma2_11 + first_variation_moment_curvilinear[r][1]*gamma2_22
                                    + first_variation_moment_curvilinear[r][2]*gamma2_12 + first_variation_moment_curvilinear[r][2]*gamma2_12;
        }

        // 3. Calculate Second Variation Shear
        for(IndexType r = 0; r < mat_size; r++)
        {
            for(IndexType s = 0; s < mat_size; s++)
            {
            rSecondVariationShear[r][s][0] = second_variation_derivative_moment_curvilinear[0][r][s][0] + second_variation_derivative_moment_curvilinear[1][r][s][2]
                            + second_variation_moment_curvilinear[r][s][0]*(gamma1_11 + gamma2_12) + second_variation_moment_curvilinear[r][s][2]*(gamma1_12 + gamma2_22) + second_variation_moment_curvilinear[r][s][0]*gamma1_11
                            + second_variation_moment_curvilinear[r][s][1]*gamma1_22 + second_variation_moment_curvilinear[r][s][2]*gamma1_12 + second_variation_moment_curvilinear[r][s][2]*gamma1_12;
            rSecondVariationShear[r][s][1] = second_variation_derivative_moment_curvilinear[0][r][s][2] + second_variation_derivative_moment_curvilinear[1][r][s][1]
                            + second_variation_moment_curvilinear[r][s][2]*(gamma1_11 + gamma2_12) + second_variation_moment_curvilinear[r][s][1]*(gamma1_12 + gamma2_22) + second_variation_moment_curvilinear[r][s][0]*gamma2_11
                            + second_variation_moment_curvilinear[r][s][1]*gamma2_22 + second_variation_moment_curvilinear[r][s][2]*gamma2_12 + second_variation_moment_curvilinear[r][s][2]*gamma2_12;
            }
        }
        // Christoffel symbols of the current configuration for the free index: a^a . (M^{lb} a_{l,b})
        {
            const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
            // current second derivatives of the position (this patch's own nodes)
            array_1d<double, 3> a1_1 = ZeroVector(3), a1_2 = ZeroVector(3), a2_2 = ZeroVector(3);
            for (SizeType i = 0; i < number_of_control_points; ++i)
            {
                const array_1d<double, 3> x = r_geometry[i].GetInitialPosition().Coordinates()
                    + r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT);
                a1_1 += x * r_DDN_DDe(i, 0);
                a1_2 += x * r_DDN_DDe(i, 1);
                a2_2 += x * r_DDN_DDe(i, 2);
            }

            const array_1d<double, 3>& a1 = rActualKinematic.a1;
            const array_1d<double, 3>& a2 = rActualKinematic.a2;
            const double g11 = rActualKinematic.a_ab_covariant[0];
            const double g22 = rActualKinematic.a_ab_covariant[1];
            const double g12 = rActualKinematic.a_ab_covariant[2];
            const double det_g = g11 * g22 - g12 * g12;
            const double c11 = g22 / det_g, c22 = g11 / det_g, c12 = -g12 / det_g;
            const array_1d<double, 3> A1 = c11 * a1 + c12 * a2; // a^1
            const array_1d<double, 3> A2 = c12 * a1 + c22 * a2; // a^2

            const array_1d<double, 3>& M = moment_curvilinear; // [M11, M22, M12]
            const array_1d<double, 3> V = M[0] * a1_1 + M[1] * a2_2 + 2.0 * M[2] * a1_2;

            auto free_ref = [&](const array_1d<double, 3>& m, const IndexType alpha) {
                return (alpha == 0) ? gamma1_11 * m[0] + gamma1_22 * m[1] + 2.0 * gamma1_12 * m[2]
                                    : gamma2_11 * m[0] + gamma2_22 * m[1] + 2.0 * gamma2_12 * m[2];
            };

            rShear[0] += inner_prod(A1, V) - free_ref(M, 0);
            rShear[1] += inner_prod(A2, V) - free_ref(M, 1);

            // C X C for the symmetric contravariant metric C
            auto cxc = [&](const array_1d<double, 3>& x) {
                array_1d<double, 3> r;
                r[0] = c11*x[0]*c11 + c11*x[2]*c12 + c12*x[2]*c11 + c12*x[1]*c12;
                r[1] = c12*x[0]*c12 + c12*x[2]*c22 + c22*x[2]*c12 + c22*x[1]*c22;
                r[2] = c11*x[0]*c12 + c11*x[2]*c22 + c12*x[2]*c12 + c12*x[1]*c22;
                return r;
            };
            // X Y C for symmetric X, Y (Voigt [11, 22, 12]); returns [11, 22, 12] entries
            auto xyc = [&](const array_1d<double, 3>& x, const array_1d<double, 3>& y) {
                const double p11 = x[0]*y[0] + x[2]*y[2];
                const double p12 = x[0]*y[2] + x[2]*y[1];
                const double p21 = x[2]*y[0] + x[1]*y[2];
                const double p22 = x[2]*y[2] + x[1]*y[1];
                array_1d<double, 3> r;
                r[0] = p11*c11 + p12*c12;
                r[1] = p21*c12 + p22*c22;
                r[2] = p11*c12 + p12*c22;
                return r;
            };

            std::vector<array_1d<double, 3>> dg(mat_size), dc(mat_size), A1_r(mat_size), A2_r(mat_size), V_r(mat_size);
            for (IndexType r = 0; r < mat_size; r++)
            {
                const IndexType kr = r / 3;
                const IndexType dirr = r % 3;
                dg[r][0] = 2.0 * a1[dirr] * r_DN_De(kr, 0);
                dg[r][1] = 2.0 * a2[dirr] * r_DN_De(kr, 1);
                dg[r][2] = a1[dirr] * r_DN_De(kr, 1) + a2[dirr] * r_DN_De(kr, 0);
                dc[r] = -cxc(dg[r]);

                A1_r[r] = dc[r][0] * a1 + dc[r][2] * a2;
                A2_r[r] = dc[r][2] * a1 + dc[r][1] * a2;
                A1_r[r][dirr] += c11 * r_DN_De(kr, 0) + c12 * r_DN_De(kr, 1);
                A2_r[r][dirr] += c12 * r_DN_De(kr, 0) + c22 * r_DN_De(kr, 1);

                const array_1d<double, 3>& dM = first_variation_moment_curvilinear[r];
                V_r[r] = dM[0] * a1_1 + dM[1] * a2_2 + 2.0 * dM[2] * a1_2;
                V_r[r][dirr] += M[0] * r_DDN_DDe(kr, 0) + M[1] * r_DDN_DDe(kr, 2) + 2.0 * M[2] * r_DDN_DDe(kr, 1);

                rFirstVariationShear[r][0] += inner_prod(A1_r[r], V) + inner_prod(A1, V_r[r]) - free_ref(dM, 0);
                rFirstVariationShear[r][1] += inner_prod(A2_r[r], V) + inner_prod(A2, V_r[r]) - free_ref(dM, 1);
            }

            for (IndexType r = 0; r < mat_size; r++)
            {
                const IndexType kr = r / 3;
                const IndexType dirr = r % 3;
                for (IndexType s = 0; s < mat_size; s++)
                {
                    const IndexType ks = s / 3;
                    const IndexType dirs = s % 3;

                    // second variation of the contravariant metric:
                    // C,rs = -C g,rs C - dc_r g,s C - dc_s g,r C
                    array_1d<double, 3> dg_rs = ZeroVector(3);
                    if (dirr == dirs) {
                        dg_rs[0] = 2.0 * r_DN_De(kr, 0) * r_DN_De(ks, 0);
                        dg_rs[1] = 2.0 * r_DN_De(kr, 1) * r_DN_De(ks, 1);
                        dg_rs[2] = r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(kr, 1) * r_DN_De(ks, 0);
                    }
                    const array_1d<double, 3> dc_rs = -cxc(dg_rs) - xyc(dc[r], dg[s]) - xyc(dc[s], dg[r]);

                    // a^1,rs and a^2,rs (a_a is linear in the dofs)
                    array_1d<double, 3> A1_rs = dc_rs[0] * a1 + dc_rs[2] * a2;
                    array_1d<double, 3> A2_rs = dc_rs[2] * a1 + dc_rs[1] * a2;
                    A1_rs[dirs] += dc[r][0] * r_DN_De(ks, 0) + dc[r][2] * r_DN_De(ks, 1);
                    A1_rs[dirr] += dc[s][0] * r_DN_De(kr, 0) + dc[s][2] * r_DN_De(kr, 1);
                    A2_rs[dirs] += dc[r][2] * r_DN_De(ks, 0) + dc[r][1] * r_DN_De(ks, 1);
                    A2_rs[dirr] += dc[s][2] * r_DN_De(kr, 0) + dc[s][1] * r_DN_De(kr, 1);

                    // V,rs
                    const array_1d<double, 3>& ddM = second_variation_moment_curvilinear[r][s];
                    const array_1d<double, 3>& dMr = first_variation_moment_curvilinear[r];
                    const array_1d<double, 3>& dMs = first_variation_moment_curvilinear[s];
                    array_1d<double, 3> V_rs = ddM[0] * a1_1 + ddM[1] * a2_2 + 2.0 * ddM[2] * a1_2;
                    V_rs[dirs] += dMr[0] * r_DDN_DDe(ks, 0) + dMr[1] * r_DDN_DDe(ks, 2) + 2.0 * dMr[2] * r_DDN_DDe(ks, 1);
                    V_rs[dirr] += dMs[0] * r_DDN_DDe(kr, 0) + dMs[1] * r_DDN_DDe(kr, 2) + 2.0 * dMs[2] * r_DDN_DDe(kr, 1);

                    rSecondVariationShear[r][s][0] += inner_prod(A1_rs, V) + inner_prod(A1_r[r], V_r[s]) + inner_prod(A1_r[s], V_r[r])
                                                    + inner_prod(A1, V_rs) - free_ref(ddM, 0);
                    rSecondVariationShear[r][s][1] += inner_prod(A2_rs, V) + inner_prod(A2_r[r], V_r[s]) + inner_prod(A2_r[s], V_r[r])
                                                    + inner_prod(A2, V_rs) - free_ref(ddM, 1);
                }
            }
        }

    }

    void CouplingNitscheCondition::CalculateVariationDerivativeCurvature(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>, 2>& rDerivativeCurvatureCurvilinear,
        array_1d<std::vector<array_1d<double, 3>>, 2>& rFirstVariationDerivativeCurvatureCurvilinear,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>, 2>& rSecondVariationDerivativeCurvatureCurvilinear,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
        const Matrix& r_DDDN_DDDe = r_geometry.ShapeFunctionDerivatives(3, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        Vector current_displacement_total = ZeroVector(3*(GetGeometry().GetGeometryPart(0).size()+GetGeometry().GetGeometryPart(1).size()));
        Vector current_displacement = ZeroVector(mat_size);
        GetValuesVector(current_displacement_total);

        if (rPatch==PatchType::Master)
        {
            for (SizeType i=0;i<mat_size;++i){
                current_displacement[i] = current_displacement_total[i];
            }
        }
        else
        {
            for (SizeType i=0;i<mat_size;++i){
                current_displacement[i] = current_displacement_total[i+GetGeometry().GetGeometryPart(0).size()*3];
            }
        }

        // 0. Metric collections
        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);
        array_1d<double, 3> A1_11 = ZeroVector(3);
        array_1d<double, 3> A1_12 = ZeroVector(3);
        array_1d<double, 3> A2_21 = ZeroVector(3);
        array_1d<double, 3> A2_22 = ZeroVector(3);

        array_1d<double, 3> a1_1 = ZeroVector(3);
        array_1d<double, 3> a1_2 = ZeroVector(3);
        array_1d<double, 3> a2_2 = ZeroVector(3);
        array_1d<double, 3> a1_11 = ZeroVector(3);
        array_1d<double, 3> a1_12 = ZeroVector(3);
        array_1d<double, 3> a2_21 = ZeroVector(3);
        array_1d<double, 3> a2_22 = ZeroVector(3);

        for (SizeType i = 0; i < number_of_control_points; ++i)
        {
            A1_1[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 0);
            A1_1[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 0);
            A1_1[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 0);

            A1_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 1);
            A1_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 1);
            A1_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 1);

            A2_2[0] += (r_geometry.GetPoint( i ).X0()) * r_DDN_DDe(i, 2);
            A2_2[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDN_DDe(i, 2);
            A2_2[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDN_DDe(i, 2);

            A1_11[0] += (r_geometry.GetPoint( i ).X0()) * r_DDDN_DDDe(i, 0);
            A1_11[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDDN_DDDe(i, 0);
            A1_11[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDDN_DDDe(i, 0);

            A1_12[0] += (r_geometry.GetPoint( i ).X0()) * r_DDDN_DDDe(i, 1);
            A1_12[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDDN_DDDe(i, 1);
            A1_12[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDDN_DDDe(i, 1);

            A2_21[0] += (r_geometry.GetPoint( i ).X0()) * r_DDDN_DDDe(i, 2);
            A2_21[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDDN_DDDe(i, 2);
            A2_21[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDDN_DDDe(i, 2);

            A2_22[0] += (r_geometry.GetPoint( i ).X0()) * r_DDDN_DDDe(i, 3);
            A2_22[1] += (r_geometry.GetPoint( i ).Y0()) * r_DDDN_DDDe(i, 3);
            A2_22[2] += (r_geometry.GetPoint( i ).Z0()) * r_DDDN_DDDe(i, 3);

            a1_1[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDN_DDe(i, 0);
            a1_1[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDN_DDe(i, 0);
            a1_1[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDN_DDe(i, 0);

            a1_2[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDN_DDe(i, 1);
            a1_2[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDN_DDe(i, 1);
            a1_2[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDN_DDe(i, 1);

            a2_2[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDN_DDe(i, 2);
            a2_2[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDN_DDe(i, 2);
            a2_2[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDN_DDe(i, 2);

            a1_11[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDDN_DDDe(i, 0);
            a1_11[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDDN_DDDe(i, 0);
            a1_11[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDDN_DDDe(i, 0);

            a1_12[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDDN_DDDe(i, 1);
            a1_12[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDDN_DDDe(i, 1);
            a1_12[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDDN_DDDe(i, 1);

            a2_21[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDDN_DDDe(i, 2);
            a2_21[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDDN_DDDe(i, 2);
            a2_21[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDDN_DDDe(i, 2);

            a2_22[0] += (r_geometry.GetPoint( i ).X0()+current_displacement[i*3]) * r_DDDN_DDDe(i, 3);
            a2_22[1] += (r_geometry.GetPoint( i ).Y0()+current_displacement[i*3+1]) * r_DDDN_DDDe(i, 3);
            a2_22[2] += (r_geometry.GetPoint( i ).Z0()+current_displacement[i*3+2]) * r_DDDN_DDDe(i, 3);
        }

        // derivaties of the surface normal
        array_1d<double,3> tilde_A3_1 = MathUtils<double>::CrossProduct(A1_1,rReferenceKinematic.a2) + MathUtils<double>::CrossProduct(rReferenceKinematic.a1,A1_2);
        array_1d<double,3> tilde_A3_2 = MathUtils<double>::CrossProduct(A1_2,rReferenceKinematic.a2) + MathUtils<double>::CrossProduct(rReferenceKinematic.a1,A2_2);
        double bar_A3_1 = inner_prod(rReferenceKinematic.a3,tilde_A3_1);
        double bar_A3_2 = inner_prod(rReferenceKinematic.a3,tilde_A3_2);
        array_1d<double,3> A3_1 = tilde_A3_1/norm_2(rReferenceKinematic.a3_tilde) - rReferenceKinematic.a3*bar_A3_1/norm_2(rReferenceKinematic.a3_tilde);
        array_1d<double,3> A3_2 = tilde_A3_2/norm_2(rReferenceKinematic.a3_tilde) - rReferenceKinematic.a3*bar_A3_2/norm_2(rReferenceKinematic.a3_tilde);

        array_1d<double,3> tilde_a3_1 = MathUtils<double>::CrossProduct(a1_1,rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a1_2);
        array_1d<double,3> tilde_a3_2 = MathUtils<double>::CrossProduct(a1_2,rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a2_2);
        double bar_a3_1 = inner_prod(rActualKinematic.a3,tilde_a3_1);
        double bar_a3_2 = inner_prod(rActualKinematic.a3,tilde_a3_2);
        array_1d<double,3> a3_1 = tilde_a3_1/norm_2(rActualKinematic.a3_tilde) - rActualKinematic.a3*bar_a3_1/norm_2(rActualKinematic.a3_tilde);
        array_1d<double,3> a3_2 = tilde_a3_2/norm_2(rActualKinematic.a3_tilde) - rActualKinematic.a3*bar_a3_2/norm_2(rActualKinematic.a3_tilde);

        // 1. Calculate Curvature
        rDerivativeCurvatureCurvilinear[0][0] = inner_prod(A1_11,rReferenceKinematic.a3) + inner_prod(A1_1,A3_1) - inner_prod(a1_11,rActualKinematic.a3) - inner_prod(a1_1,a3_1);
        rDerivativeCurvatureCurvilinear[0][1] = inner_prod(A2_21,rReferenceKinematic.a3) + inner_prod(A2_2,A3_1) - inner_prod(a2_21,rActualKinematic.a3) - inner_prod(a2_2,a3_1);
        rDerivativeCurvatureCurvilinear[0][2] = inner_prod(A1_12,rReferenceKinematic.a3) + inner_prod(A1_2,A3_1) - inner_prod(a1_12,rActualKinematic.a3) - inner_prod(a1_2,a3_1);

        rDerivativeCurvatureCurvilinear[1][0] = inner_prod(A1_12,rReferenceKinematic.a3) + inner_prod(A1_1,A3_2) - inner_prod(a1_12,rActualKinematic.a3) - inner_prod(a1_1,a3_2);
        rDerivativeCurvatureCurvilinear[1][1] = inner_prod(A2_22,rReferenceKinematic.a3) + inner_prod(A2_2,A3_2) - inner_prod(a2_22,rActualKinematic.a3) - inner_prod(a2_2,a3_2);
        rDerivativeCurvatureCurvilinear[1][2] = inner_prod(A2_21,rReferenceKinematic.a3) + inner_prod(A1_2,A3_2) - inner_prod(a2_21,rActualKinematic.a3) - inner_prod(a1_2,a3_2);

        // 2. Calculate First Variation Curvature
        std::vector<array_1d<double,3> > a3_r;
        a3_r.resize(mat_size);
        std::vector<array_1d<double,3> > a3_1_r;
        std::vector<array_1d<double,3> > a3_2_r;
        a3_1_r.resize(mat_size);
        a3_2_r.resize(mat_size);
        std::vector<array_1d<double,3> > tilde_a3_r;
        tilde_a3_r.resize(mat_size);
        std::vector<double> bar_a3_1_r;
        std::vector<double> bar_a3_2_r;
        bar_a3_1_r.resize(mat_size);
        bar_a3_2_r.resize(mat_size);
        std::vector<double> bar_a3_r;
        bar_a3_r.resize(mat_size);
        std::vector<array_1d<double,3> > tilde_a3_1_r;
        std::vector<array_1d<double,3> > tilde_a3_2_r;
        tilde_a3_1_r.resize(mat_size);
        tilde_a3_2_r.resize(mat_size);

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double,3> a1_r = ZeroVector(3);
            array_1d<double,3> a2_r = ZeroVector(3);
            array_1d<double,3> a1_1_r = ZeroVector(3);
            array_1d<double,3> a1_2_r = ZeroVector(3);
            array_1d<double,3> a2_2_r = ZeroVector(3);
            array_1d<double,3> a1_11_r = ZeroVector(3);
            array_1d<double,3> a1_12_r = ZeroVector(3);
            array_1d<double,3> a2_21_r = ZeroVector(3);
            array_1d<double,3> a2_22_r = ZeroVector(3);

            a1_r[dirr] = r_DN_De(kr,0);
            a2_r[dirr] = r_DN_De(kr,1);
            a1_1_r[dirr] = r_DDN_DDe(kr,0);
            a1_2_r[dirr] = r_DDN_DDe(kr,1);
            a2_2_r[dirr] = r_DDN_DDe(kr,2);
            a1_11_r[dirr] = r_DDDN_DDDe(kr,0);
            a1_12_r[dirr] = r_DDDN_DDDe(kr,1);
            a2_21_r[dirr] = r_DDDN_DDDe(kr,2);
            a2_22_r[dirr] = r_DDDN_DDDe(kr,3);

            //variation of the surface normal
            tilde_a3_r[r] = MathUtils<double>::CrossProduct(a1_r,rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a2_r);
            bar_a3_r[r] = inner_prod(rActualKinematic.a3,tilde_a3_r[r]);
            a3_r[r] = tilde_a3_r[r]/norm_2(rActualKinematic.a3_tilde) - rActualKinematic.a3*bar_a3_r[r]/norm_2(rActualKinematic.a3_tilde);

            //variation: derivative of the surface normal
            tilde_a3_1_r[r] = MathUtils<double>::CrossProduct(a1_1_r,rActualKinematic.a2) + MathUtils<double>::CrossProduct(a1_1,a2_r) + MathUtils<double>::CrossProduct(a1_r,a1_2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a1_2_r);
            tilde_a3_2_r[r] = MathUtils<double>::CrossProduct(a1_2_r,rActualKinematic.a2) + MathUtils<double>::CrossProduct(a1_2,a2_r) + MathUtils<double>::CrossProduct(a1_r,a2_2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a2_2_r);
            bar_a3_1_r[r] = inner_prod(a3_r[r],tilde_a3_1) + inner_prod(rActualKinematic.a3,tilde_a3_1_r[r]);
            bar_a3_2_r[r] = inner_prod(a3_r[r],tilde_a3_2) + inner_prod(rActualKinematic.a3,tilde_a3_2_r[r]);
            a3_1_r[r] = tilde_a3_1_r[r]/norm_2(rActualKinematic.a3_tilde) - tilde_a3_1*bar_a3_r[r]/pow(norm_2(rActualKinematic.a3_tilde),2) - ((tilde_a3_r[r]*bar_a3_1 + rActualKinematic.a3_tilde*bar_a3_1_r[r]) - 2*rActualKinematic.a3*bar_a3_1*bar_a3_r[r])/pow(norm_2(rActualKinematic.a3_tilde),2);
            a3_2_r[r] = tilde_a3_2_r[r]/norm_2(rActualKinematic.a3_tilde) - tilde_a3_2*bar_a3_r[r]/pow(norm_2(rActualKinematic.a3_tilde),2) - ((tilde_a3_r[r]*bar_a3_2 + rActualKinematic.a3_tilde*bar_a3_2_r[r]) - 2*rActualKinematic.a3*bar_a3_2*bar_a3_r[r])/pow(norm_2(rActualKinematic.a3_tilde),2);

            rFirstVariationDerivativeCurvatureCurvilinear[0][r][0] = -inner_prod(a1_11_r,rActualKinematic.a3) - inner_prod(a1_11,a3_r[r]) - inner_prod(a1_1_r,a3_1) - inner_prod(a1_1,a3_1_r[r]);
            rFirstVariationDerivativeCurvatureCurvilinear[0][r][1] = -inner_prod(a2_21_r,rActualKinematic.a3) - inner_prod(a2_21,a3_r[r]) - inner_prod(a2_2_r,a3_1) - inner_prod(a2_2,a3_1_r[r]);
            rFirstVariationDerivativeCurvatureCurvilinear[0][r][2] = -inner_prod(a1_12_r,rActualKinematic.a3) - inner_prod(a1_12,a3_r[r]) - inner_prod(a1_2_r,a3_1) - inner_prod(a1_2,a3_1_r[r]);

            rFirstVariationDerivativeCurvatureCurvilinear[1][r][0] = -inner_prod(a1_12_r,rActualKinematic.a3) - inner_prod(a1_12,a3_r[r]) - inner_prod(a1_1_r,a3_2) - inner_prod(a1_1,a3_2_r[r]);
            rFirstVariationDerivativeCurvatureCurvilinear[1][r][1] = -inner_prod(a2_22_r,rActualKinematic.a3) - inner_prod(a2_22,a3_r[r]) - inner_prod(a2_2_r,a3_2) - inner_prod(a2_2,a3_2_r[r]);
            rFirstVariationDerivativeCurvatureCurvilinear[1][r][2] = -inner_prod(a2_21_r,rActualKinematic.a3) - inner_prod(a2_21,a3_r[r]) - inner_prod(a1_2_r,a3_2) - inner_prod(a1_2,a3_2_r[r]);
        }
        
        // 3. Calculate Second Variation Curvature
        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double,3> a1_r = ZeroVector(3);
            array_1d<double,3> a2_r = ZeroVector(3);
            array_1d<double,3> a1_1_r = ZeroVector(3);
            array_1d<double,3> a1_2_r = ZeroVector(3);
            array_1d<double,3> a2_2_r = ZeroVector(3);
            array_1d<double,3> a1_11_r = ZeroVector(3);
            array_1d<double,3> a1_12_r = ZeroVector(3);
            array_1d<double,3> a2_21_r = ZeroVector(3);
            array_1d<double,3> a2_22_r = ZeroVector(3);

            a1_r[dirr] = r_DN_De(kr,0);
            a2_r[dirr] = r_DN_De(kr,1);
            a1_1_r[dirr] = r_DDN_DDe(kr,0);
            a1_2_r[dirr] = r_DDN_DDe(kr,1);
            a2_2_r[dirr] = r_DDN_DDe(kr,2);
            a1_11_r[dirr] = r_DDDN_DDDe(kr,0);
            a1_12_r[dirr] = r_DDDN_DDDe(kr,1);
            a2_21_r[dirr] = r_DDDN_DDDe(kr,2);
            a2_22_r[dirr] = r_DDDN_DDDe(kr,3);

            for (IndexType s = 0; s < mat_size; s++)
            {
                IndexType ks = s / 3;
                IndexType dirs = s % 3;

                array_1d<double,3> a1_s = ZeroVector(3);
                array_1d<double,3> a2_s = ZeroVector(3);
                array_1d<double,3> a1_1_s = ZeroVector(3);
                array_1d<double,3> a1_2_s = ZeroVector(3);
                array_1d<double,3> a2_2_s = ZeroVector(3);
                array_1d<double,3> a1_11_s = ZeroVector(3);
                array_1d<double,3> a1_12_s = ZeroVector(3);
                array_1d<double,3> a2_21_s = ZeroVector(3);
                array_1d<double,3> a2_22_s = ZeroVector(3);

                a1_s[dirs] = r_DN_De(ks,0);
                a2_s[dirs] = r_DN_De(ks,1);
                a1_1_s[dirs] = r_DDN_DDe(ks,0);
                a1_2_s[dirs] = r_DDN_DDe(ks,1);
                a2_2_s[dirs] = r_DDN_DDe(ks,2);
                a1_11_s[dirs] = r_DDDN_DDDe(ks,0);
                a1_12_s[dirs] = r_DDDN_DDDe(ks,1);
                a2_21_s[dirs] = r_DDDN_DDDe(ks,2);
                a2_22_s[dirs] = r_DDDN_DDDe(ks,3);

                //second variation of the the surface normal
                array_1d<double,3> tilde_a3_rs = MathUtils<double>::CrossProduct(a1_r,a2_s) + MathUtils<double>::CrossProduct(a1_s,a2_r);
                double bar_a3_rs = inner_prod(a3_r[s],tilde_a3_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_rs);

                array_1d<double,3> a3_rs = (tilde_a3_rs*norm_2(rActualKinematic.a3_tilde)
                                          -bar_a3_r[s]*tilde_a3_r[r])/pow(norm_2(rActualKinematic.a3_tilde),2) 
                                         - (bar_a3_rs*rActualKinematic.a3_tilde + bar_a3_r[r]*tilde_a3_r[s])/pow(norm_2(rActualKinematic.a3_tilde),2) 
                                         + 2.0*bar_a3_r[r]* bar_a3_r[s]*rActualKinematic.a3_tilde/pow(norm_2(rActualKinematic.a3_tilde),3);

                
                //second variation of the derivative of the surface normal
                array_1d<double,3> tilde_a3_1_rs = MathUtils<double>::CrossProduct(a1_1_r,a2_s) + MathUtils<double>::CrossProduct(a1_1_s,a2_r) + MathUtils<double>::CrossProduct(a1_r,a1_2_s) + MathUtils<double>::CrossProduct(a1_s,a1_2_r);
                array_1d<double,3> tilde_a3_2_rs = MathUtils<double>::CrossProduct(a1_2_r,a2_s) + MathUtils<double>::CrossProduct(a1_2_s,a2_r) + MathUtils<double>::CrossProduct(a1_r,a2_2_s) + MathUtils<double>::CrossProduct(a1_s,a2_2_r);
                double bar_a3_1_rs = inner_prod(a3_rs,tilde_a3_1) + inner_prod(a3_r[r],tilde_a3_1_r[s]) + inner_prod(a3_r[s],tilde_a3_1_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_1_rs);
                double bar_a3_2_rs = inner_prod(a3_rs,tilde_a3_2) + inner_prod(a3_r[r],tilde_a3_2_r[s]) + inner_prod(a3_r[s],tilde_a3_2_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_2_rs);
                
                // a3,a = F_a / d with F_a = a3~,a - a3 (a3.a3~,a), d = |a3~|:
                // a3,a,rs = F_a,rs/d - (F_a,r d,s + F_a,s d,r + F_a d,rs)/d^2 + 2 F_a d,r d,s/d^3
                const double d = norm_2(rActualKinematic.a3_tilde);
                auto second_variation_normal_derivative = [&](
                    const array_1d<double,3>& tilde_a, const double b_a,
                    const array_1d<double,3>& tilde_a_r, const array_1d<double,3>& tilde_a_s,
                    const double b_a_r, const double b_a_s,
                    const array_1d<double,3>& tilde_a_rs, const double b_a_rs) -> array_1d<double,3>
                {
                    const array_1d<double,3> F = tilde_a - rActualKinematic.a3 * b_a;
                    const array_1d<double,3> F_r = tilde_a_r - a3_r[r] * b_a - rActualKinematic.a3 * b_a_r;
                    const array_1d<double,3> F_s = tilde_a_s - a3_r[s] * b_a - rActualKinematic.a3 * b_a_s;
                    const array_1d<double,3> F_rs = tilde_a_rs - a3_rs * b_a - a3_r[r] * b_a_s - a3_r[s] * b_a_r - rActualKinematic.a3 * b_a_rs;
                    return F_rs / d - (F_r * bar_a3_r[s] + F_s * bar_a3_r[r] + F * bar_a3_rs) / (d * d)
                         + 2.0 * F * bar_a3_r[r] * bar_a3_r[s] / (d * d * d);
                };
                const array_1d<double,3> a3_1_rs = second_variation_normal_derivative(tilde_a3_1, bar_a3_1, tilde_a3_1_r[r], tilde_a3_1_r[s],
                                                                                   bar_a3_1_r[r], bar_a3_1_r[s], tilde_a3_1_rs, bar_a3_1_rs);
                const array_1d<double,3> a3_2_rs = second_variation_normal_derivative(tilde_a3_2, bar_a3_2, tilde_a3_2_r[r], tilde_a3_2_r[s],
                                                                                   bar_a3_2_r[r], bar_a3_2_r[s], tilde_a3_2_rs, bar_a3_2_rs);



                //variation: derivative of the derivative of the curvature
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][0] = -inner_prod(a1_11_r,a3_r[s]) - inner_prod(a1_11_s,a3_r[r]) - inner_prod(a1_11,a3_rs) - inner_prod(a1_1_r,a3_1_r[s]) - inner_prod(a1_1_s,a3_1_r[r]) - inner_prod(a1_1,a3_1_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][1] = -inner_prod(a2_21_r,a3_r[s]) - inner_prod(a2_21_s,a3_r[r]) - inner_prod(a2_21,a3_rs) - inner_prod(a2_2_r,a3_1_r[s]) - inner_prod(a2_2_s,a3_1_r[r]) - inner_prod(a2_2,a3_1_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][2] = -inner_prod(a1_12_r,a3_r[s]) - inner_prod(a1_12_s,a3_r[r]) - inner_prod(a1_12,a3_rs) - inner_prod(a1_2_r,a3_1_r[s]) - inner_prod(a1_2_s,a3_1_r[r]) - inner_prod(a1_2,a3_1_rs);

                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][0] = -inner_prod(a1_12_r,a3_r[s]) - inner_prod(a1_12_s,a3_r[r]) - inner_prod(a1_12,a3_rs) - inner_prod(a1_1_r,a3_2_r[s]) - inner_prod(a1_1_s,a3_2_r[r]) - inner_prod(a1_1,a3_2_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][1] = -inner_prod(a2_22_r,a3_r[s]) - inner_prod(a2_22_s,a3_r[r]) - inner_prod(a2_22,a3_rs) - inner_prod(a2_2_r,a3_2_r[s]) - inner_prod(a2_2_s,a3_2_r[r]) - inner_prod(a2_2,a3_2_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][2] = -inner_prod(a2_21_r,a3_r[s]) - inner_prod(a2_21_s,a3_r[r]) - inner_prod(a2_21,a3_rs) - inner_prod(a1_2_r,a3_2_r[s]) - inner_prod(a1_2_s,a3_2_r[r]) - inner_prod(a1_2,a3_2_rs);
            }
        }
    }

    void CouplingNitscheCondition::CalculateVariationCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rCurvatureCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationCurvatureCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationCurvatureCurvilinear,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        // 1. Calculate Curvature
        if (rPatch==PatchType::Master)
        {
            rCurvatureCurvilinear = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            rCurvatureCurvilinear = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector_slave[IntegrationPointIndex];
        }

        // 2. Calculate First Variation Curvature
        Matrix da3 = ZeroMatrix(3, 3);
        Matrix dn = ZeroMatrix(3, 3);
        Matrix b = ZeroMatrix(3, mat_size);

        double inv_dA = 1 / rActualKinematic.dA;
        double inv_dA3 = 1 / std::pow(rActualKinematic.dA, 3);

        Matrix H = ZeroMatrix(3, 3);
        CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex), ConfigurationType::Current, rPatch);

        for (IndexType i = 0; i < number_of_control_points; i++)
        {
            IndexType index = 3 * i;
            //first line
            da3(0, 0) = 0;
            da3(0, 1) = -r_DN_De(i, 0) * rActualKinematic.a2[2] + r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(0, 2) = r_DN_De(i, 0) * rActualKinematic.a2[1] - r_DN_De(i, 1) * rActualKinematic.a1[1];

            //second line
            da3(1, 0) = r_DN_De(i, 0) * rActualKinematic.a2[2] - r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(1, 1) = 0;
            da3(1, 2) = -r_DN_De(i, 0) * rActualKinematic.a2[0] + r_DN_De(i, 1) * rActualKinematic.a1[0];

            //third line
            da3(2, 0) = -r_DN_De(i, 0) * rActualKinematic.a2[1] + r_DN_De(i, 1) * rActualKinematic.a1[1];
            da3(2, 1) = r_DN_De(i, 0) * rActualKinematic.a2[0] - r_DN_De(i, 1) * rActualKinematic.a1[0];
            da3(2, 2) = 0;

            for (IndexType j = 0; j < 3; j++)
            {
                double a3da3la3 = (rActualKinematic.a3_tilde[0] * da3(j, 0) + rActualKinematic.a3_tilde[1] * da3(j, 1) + rActualKinematic.a3_tilde[2] * da3(j, 2)) * inv_dA3;

                dn(j, 0) = da3(j, 0) * inv_dA - rActualKinematic.a3_tilde[0] * a3da3la3;
                dn(j, 1) = da3(j, 1) * inv_dA - rActualKinematic.a3_tilde[1] * a3da3la3;
                dn(j, 2) = da3(j, 2) * inv_dA - rActualKinematic.a3_tilde[2] * a3da3la3;
            }

            // curvature vector [K11,K22,K12] referred to curvilinear coordinate system
            rFirstVariationCurvatureCurvilinear[index][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[0] + H(0, 0) * dn(0, 0) + H(1, 0) * dn(0, 1) + H(2, 0) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[1] + H(0, 0) * dn(1, 0) + H(1, 0) * dn(1, 1) + H(2, 0) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[2] + H(0, 0) * dn(2, 0) + H(1, 0) * dn(2, 1) + H(2, 0) * dn(2, 2));

            //second line
            rFirstVariationCurvatureCurvilinear[index][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[0] + H(0, 1) * dn(0, 0) + H(1, 1) * dn(0, 1) + H(2, 1) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[1] + H(0, 1) * dn(1, 0) + H(1, 1) * dn(1, 1) + H(2, 1) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[2] + H(0, 1) * dn(2, 0) + H(1, 1) * dn(2, 1) + H(2, 1) * dn(2, 2));

            //third line
            rFirstVariationCurvatureCurvilinear[index][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[0] + H(0, 2) * dn(0, 0) + H(1, 2) * dn(0, 1) + H(2, 2) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[1] + H(0, 2) * dn(1, 0) + H(1, 2) * dn(1, 1) + H(2, 2) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[2] + H(0, 2) * dn(2, 0) + H(1, 2) * dn(2, 1) + H(2, 2) * dn(2, 2));
        }

        // 3. Calculate Second Variation Curvature
        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);
        }

        // 1. second variation of moment * base vector
        double l_a3 = norm_2(rActualKinematic.a3_tilde);
        double l_a3_3 = pow(l_a3, 3);
        double l_a3_5 = pow(l_a3, 5);
        double inv_l_a3 = 1 / l_a3;
        double inv_l_a3_3 = 1 / l_a3_3;
        double inv_l_a3_5 = 1 / l_a3_5;

        Matrix S_da3 = ZeroMatrix(3, mat_size);
        Vector S_a3_da3 = ZeroVector(mat_size);
        Vector S_a3_da3_l_a3_3 = ZeroVector(mat_size);
        Matrix S_dn = ZeroMatrix(3, mat_size);

        // first variation of curvature w.r.t. dof
        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> S_dg_1 = ZeroVector(3);
            array_1d<double, 3> S_dg_2 = ZeroVector(3);
            S_dg_1(dirr) = r_DN_De(kr, 0);
            S_dg_2(dirr) = r_DN_De(kr, 1);

            // curvature
            S_da3(0, r) = S_dg_1(1) * rActualKinematic.a2(2) - S_dg_1(2) * rActualKinematic.a2(1) + rActualKinematic.a1(1) * S_dg_2(2) - rActualKinematic.a1(2) * S_dg_2(1);
            S_da3(1, r) = S_dg_1(2) * rActualKinematic.a2(0) - S_dg_1(0) * rActualKinematic.a2(2) + rActualKinematic.a1(2) * S_dg_2(0) - rActualKinematic.a1(0) * S_dg_2(2);
            S_da3(2, r) = S_dg_1(0) * rActualKinematic.a2(1) - S_dg_1(1) * rActualKinematic.a2(0) + rActualKinematic.a1(0) * S_dg_2(1) - rActualKinematic.a1(1) * S_dg_2(0);

            S_a3_da3[r] = rActualKinematic.a3_tilde[0] * S_da3(0, r) + rActualKinematic.a3_tilde[1] * S_da3(1, r) + rActualKinematic.a3_tilde[2] * S_da3(2, r);
            S_a3_da3_l_a3_3[r] = S_a3_da3[r] * inv_l_a3_3;

            S_dn(0, r) = S_da3(0, r) * inv_l_a3 - rActualKinematic.a3_tilde[0] * S_a3_da3_l_a3_3[r];
            S_dn(1, r) = S_da3(1, r) * inv_l_a3 - rActualKinematic.a3_tilde[1] * S_a3_da3_l_a3_3[r];
            S_dn(2, r) = S_da3(2, r) * inv_l_a3 - rActualKinematic.a3_tilde[2] * S_a3_da3_l_a3_3[r];
        }

        // second variation of curvature w.r.t. dofs
        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            for (IndexType s = 0; s <= r; s++)
            {
                // local node number ks and dof direction dirs
                IndexType ks = s / 3;
                IndexType dirs = s % 3;

                array_1d<double, 3> dda3 = ZeroVector(3);
                int dirt = 4 - static_cast<int>(dirr) - static_cast<int>(dirs);
                int ddir = static_cast<int>(dirr) - static_cast<int>(dirs);
                if (ddir == -1) dda3(dirt - 1) = r_DN_De(kr, 0) * r_DN_De(ks, 1) - r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == 2) dda3(dirt - 1) = r_DN_De(kr, 0) * r_DN_De(ks, 1) - r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == 1) dda3(dirt - 1) = -r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == -2) dda3(dirt - 1) = -r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(ks, 0) * r_DN_De(kr, 1);

                double c = -(dda3[0] * rActualKinematic.a3_tilde[0] + dda3[1] * rActualKinematic.a3_tilde[1] + dda3[2] * rActualKinematic.a3_tilde[2]
                    + S_da3(0, r) * S_da3(0, s) + S_da3(1, r) * S_da3(1, s) + S_da3(2, r) * S_da3(2, s)
                    ) * inv_l_a3_3;

                double d = 3.0 * S_a3_da3[r] * S_a3_da3[s] * inv_l_a3_5;

                array_1d<double, 3> ddn = ZeroVector(3);
                ddn[0] = dda3[0] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(0, r) - S_a3_da3_l_a3_3[r] * S_da3(0, s) + (c + d) * rActualKinematic.a3_tilde[0];
                ddn[1] = dda3[1] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(1, r) - S_a3_da3_l_a3_3[r] * S_da3(1, s) + (c + d) * rActualKinematic.a3_tilde[1];
                ddn[2] = dda3[2] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(2, r) - S_a3_da3_l_a3_3[r] * S_da3(2, s) + (c + d) * rActualKinematic.a3_tilde[2];

                rSecondVariationCurvatureCurvilinear[r][s][0] = -(r_DDN_DDe(kr, 0) * S_dn(dirr, s) + r_DDN_DDe(ks, 0) * S_dn(dirs, r)
                    + H(0, 0) * ddn[0] + H(1, 0) * ddn[1] + H(2, 0) * ddn[2]);
                rSecondVariationCurvatureCurvilinear[r][s][1] = -(r_DDN_DDe(kr, 2) * S_dn(dirr, s) + r_DDN_DDe(ks, 2) * S_dn(dirs, r)
                    + H(0, 1) * ddn[0] + H(1, 1) * ddn[1] + H(2, 1) * ddn[2]);
                rSecondVariationCurvatureCurvilinear[r][s][2] = -(r_DDN_DDe(kr, 1) * S_dn(dirr, s) + r_DDN_DDe(ks, 1) * S_dn(dirs, r)
                    + H(0, 2) * ddn[0] + H(1, 2) * ddn[1] + H(2, 2) * ddn[2]);

                rSecondVariationCurvatureCurvilinear[s][r] = rSecondVariationCurvatureCurvilinear[r][s];
            }
        }
    }

    void CouplingNitscheCondition::CalculateVariationMixedCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 4>& rMixedCurvature,
        std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        // Mixed curvature b^a_b = a^{al} b_{lb} of the current configuration and its variations
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> curvature_curvilinear = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_curvature_curvilinear(mat_size, ZeroVector(3));
        std::vector<std::vector<array_1d<double, 3>>> second_variation_curvature_curvilinear(mat_size, std::vector<array_1d<double, 3>>(mat_size, ZeroVector(3)));
        CalculateVariationCurvature(IntegrationPointIndex, curvature_curvilinear, first_variation_curvature_curvilinear,
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        const double a11 = rActualKinematic.a_ab_covariant[0];
        const double a22 = rActualKinematic.a_ab_covariant[1];
        const double a12 = rActualKinematic.a_ab_covariant[2];

        const double b11 = rActualKinematic.b_ab_covariant[0];
        const double b22 = rActualKinematic.b_ab_covariant[1];
        const double b12 = rActualKinematic.b_ab_covariant[2];

        const double det_a_ab = a11 * a22 - a12 * a12;
        const double c11 =  a22 / det_a_ab; // a^11
        const double c22 =  a11 / det_a_ab; // a^22
        const double c12 = -a12 / det_a_ab; // a^12

        rMixedCurvature[0] = c11 * b11 + c12 * b12; // b^1_1
        rMixedCurvature[1] = c12 * b12 + c22 * b22; // b^2_2
        rMixedCurvature[2] = c11 * b12 + c12 * b22; // b^1_2
        rMixedCurvature[3] = c12 * b11 + c22 * b12; // b^2_1

        // C X C for symmetric 2x2 C = a^{ab} and X = (x11, x22, x12)
        auto cxc = [&](const double x11, const double x22, const double x12, double& r11, double& r22, double& r12) {
            r11 = c11*x11*c11 + c11*x12*c12 + c12*x12*c11 + c12*x22*c12;
            r22 = c12*x11*c12 + c12*x12*c22 + c22*x12*c12 + c22*x22*c22;
            r12 = c11*x11*c12 + c11*x12*c22 + c12*x12*c12 + c12*x22*c22;
        };

        std::vector<array_1d<double, 3>> da(mat_size), dc(mat_size), db(mat_size);
        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            da[r][0] = 2.0 * rActualKinematic.a1[dirr] * r_DN_De(kr, 0);
            da[r][1] = 2.0 * rActualKinematic.a2[dirr] * r_DN_De(kr, 1);
            da[r][2] = rActualKinematic.a1[dirr] * r_DN_De(kr, 1) + rActualKinematic.a2[dirr] * r_DN_De(kr, 0);
            // a^{-1},r = -a^{-1} a,r a^{-1}
            double m11, m22, m12;
            cxc(da[r][0], da[r][1], da[r][2], m11, m22, m12);
            dc[r][0] = -m11; dc[r][1] = -m22; dc[r][2] = -m12;
            // b_ab,r (the curvature variation is that of B_ab - b_ab)
            db[r] = -first_variation_curvature_curvilinear[r];

            rFirstVariationMixedCurvature[r][0] = dc[r][0]*b11 + dc[r][2]*b12 + c11*db[r][0] + c12*db[r][2];
            rFirstVariationMixedCurvature[r][1] = dc[r][2]*b12 + dc[r][1]*b22 + c12*db[r][2] + c22*db[r][1];
            rFirstVariationMixedCurvature[r][2] = dc[r][0]*b12 + dc[r][2]*b22 + c11*db[r][2] + c12*db[r][1];
            rFirstVariationMixedCurvature[r][3] = dc[r][2]*b11 + dc[r][1]*b12 + c12*db[r][0] + c22*db[r][2];
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            for (IndexType s = 0; s <= r; s++)
            {
                const IndexType ks = s / 3;
                const IndexType dirs = s % 3;

                // a_ab,rs
                double da11_rs = 0.0, da22_rs = 0.0, da12_rs = 0.0;
                if (dirr == dirs) {
                    da11_rs = 2.0 * r_DN_De(kr, 0) * r_DN_De(ks, 0);
                    da22_rs = 2.0 * r_DN_De(kr, 1) * r_DN_De(ks, 1);
                    da12_rs = r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(kr, 1) * r_DN_De(ks, 0);
                }
                // a^{-1},rs = -C a,rs C + C a,r C a,s C + C a,s C a,r C
                //           = -C a,rs C - dc_r a,s C - dc_s a,r C
                double t11, t22, t12;
                cxc(da11_rs, da22_rs, da12_rs, t11, t22, t12);
                auto prod_xyc = [&](const array_1d<double,3>& x, const array_1d<double,3>& y, double& r11, double& r22, double& r12) {
                    // (X Y C) for symmetric 2x2 X, Y, C
                    const double p11 = x[0]*y[0] + x[2]*y[2];
                    const double p12 = x[0]*y[2] + x[2]*y[1];
                    const double p21 = x[2]*y[0] + x[1]*y[2];
                    const double p22 = x[2]*y[2] + x[1]*y[1];
                    r11 = p11*c11 + p12*c12;
                    r22 = p21*c12 + p22*c22;
                    r12 = p11*c12 + p12*c22;
                };
                double u11, u22, u12, v11, v22, v12;
                prod_xyc(dc[r], da[s], u11, u22, u12);
                prod_xyc(dc[s], da[r], v11, v22, v12);
                const double dc11_rs = -t11 - u11 - v11;
                const double dc22_rs = -t22 - u22 - v22;
                const double dc12_rs = -t12 - u12 - v12;

                const array_1d<double, 3> db_rs = -second_variation_curvature_curvilinear[r][s];

                const double b11_rs = dc11_rs*b11 + dc12_rs*b12 + dc[r][0]*db[s][0] + dc[r][2]*db[s][2] + dc[s][0]*db[r][0] + dc[s][2]*db[r][2] + c11*db_rs[0] + c12*db_rs[2];
                const double b22_rs = dc12_rs*b12 + dc22_rs*b22 + dc[r][2]*db[s][2] + dc[r][1]*db[s][1] + dc[s][2]*db[r][2] + dc[s][1]*db[r][1] + c12*db_rs[2] + c22*db_rs[1];
                const double b12_rs = dc11_rs*b12 + dc12_rs*b22 + dc[r][0]*db[s][2] + dc[r][2]*db[s][1] + dc[s][0]*db[r][2] + dc[s][2]*db[r][1] + c11*db_rs[2] + c12*db_rs[1];
                const double b21_rs = dc12_rs*b11 + dc22_rs*b12 + dc[r][2]*db[s][0] + dc[r][1]*db[s][2] + dc[s][2]*db[r][0] + dc[s][1]*db[r][2] + c12*db_rs[0] + c22*db_rs[2];

                rSecondVariationMixedCurvature[r][s][0] = b11_rs;
                rSecondVariationMixedCurvature[r][s][1] = b22_rs;
                rSecondVariationMixedCurvature[r][s][2] = b12_rs;
                rSecondVariationMixedCurvature[r][s][3] = b21_rs;
                rSecondVariationMixedCurvature[s][r] = rSecondVariationMixedCurvature[r][s];
            }
        }
    }

    void CouplingNitscheCondition::CalculateVariationDerivativeMoment(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>,2>& rDerivativeMoment,
        array_1d<std::vector<array_1d<double, 3>>,2>& rFirstVariationDerivativeMoment,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>,2>& rSecondVariationDerivativeMoment,
        const array_1d<double, 3>& rMomentCartesian,
        const std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        const std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix T_patch = ZeroMatrix(3, 3); //Equivalent to Tm (k_cu to k_ca)
        Matrix T_hat_patch = ZeroMatrix(3, 3); //Equivalent to T_e_g (m_ca to m_cu)
        array_1d<Matrix, 2> variation_T_patch; //Equivalent to variation Tm (k_cu to k_ca)
        array_1d<Matrix, 2> variation_T_hat_patch; //Equivalent to variation T_e_g (m_ca to m_cu)
        variation_T_patch[0] = ZeroMatrix(3, 3);
        variation_T_patch[1] = ZeroMatrix(3, 3);
        variation_T_hat_patch[0] = ZeroMatrix(3, 3);
        variation_T_hat_patch[1] = ZeroMatrix(3, 3);

        CalculateVariationTransformation(IntegrationPointIndex, rReferenceKinematic, variation_T_patch, variation_T_hat_patch, rPatch);

        if (rPatch==PatchType::Master)
        {
            T_patch = m_T_vector_master[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_master[IntegrationPointIndex];
        }
        else
        {
            T_patch = m_T_vector_slave[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_slave[IntegrationPointIndex];
        }

        // Compute Variation Curvature
        array_1d<double, 3> curvature_curvilinear = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_curvature_curvilinear;
        std::vector<std::vector<array_1d<double, 3>>> second_variation_curvature_curvilinear;
        first_variation_curvature_curvilinear.resize(mat_size);
        second_variation_curvature_curvilinear.resize(mat_size);
        for(IndexType i = 0; i < mat_size; i++)
        {
            second_variation_curvature_curvilinear[i].resize(mat_size);
            first_variation_curvature_curvilinear[i] = ZeroVector(3);

            for(IndexType j = 0; j < mat_size; j++)
            {
                second_variation_curvature_curvilinear[i][j] = ZeroVector(3);
            }
        }

        CalculateVariationCurvature(IntegrationPointIndex, curvature_curvilinear, first_variation_curvature_curvilinear,
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        // Compute Variation Derivative Curvature
        array_1d<array_1d<double, 3>, 2> derivative_curvature_curvilinear;
        derivative_curvature_curvilinear[0] = ZeroVector(3);
        derivative_curvature_curvilinear[1] = ZeroVector(3);
        array_1d<std::vector<array_1d<double, 3>>,2> first_variation_derivative_curvature_curvilinear;
        array_1d<std::vector<std::vector<array_1d<double, 3>>>,2> second_variation_derivative_curvature_curvilinear;
        first_variation_derivative_curvature_curvilinear[0].resize(mat_size);
        first_variation_derivative_curvature_curvilinear[1].resize(mat_size);
        second_variation_derivative_curvature_curvilinear[0].resize(mat_size);
        second_variation_derivative_curvature_curvilinear[1].resize(mat_size);
        for(IndexType i = 0; i < mat_size; i++)
        {
            second_variation_derivative_curvature_curvilinear[0][i].resize(mat_size);
            second_variation_derivative_curvature_curvilinear[1][i].resize(mat_size);
            first_variation_derivative_curvature_curvilinear[0][i] = ZeroVector(3);
            first_variation_derivative_curvature_curvilinear[1][i] = ZeroVector(3);

            for(IndexType j = 0; j < mat_size; j++)
            {
                second_variation_derivative_curvature_curvilinear[0][i][j] = ZeroVector(3);
                second_variation_derivative_curvature_curvilinear[1][i][j] = ZeroVector(3);
            }
        }

        CalculateVariationDerivativeCurvature(IntegrationPointIndex, derivative_curvature_curvilinear, first_variation_derivative_curvature_curvilinear,
                                    second_variation_derivative_curvature_curvilinear, rReferenceKinematic, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);
        
        // 1. Calculate Derivative Moment
        array_1d<double, 3> dk_1_cartesian = prod(T_patch,derivative_curvature_curvilinear[0]) + prod(variation_T_patch[0],curvature_curvilinear);
        array_1d<double, 3> dk_2_cartesian = prod(T_patch,derivative_curvature_curvilinear[1]) + prod(variation_T_patch[1],curvature_curvilinear);

        array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
        derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
        derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);

        rDerivativeMoment[0] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0],rMomentCartesian);
        rDerivativeMoment[1] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1],rMomentCartesian);

        // 2. Calculate First Variation Derivative Moment
        for(IndexType r = 0; r < mat_size; r++)
        {
            //dervivative of the curvature in the local coordinate system
            array_1d<double, 3> dk_1_cartesian = prod(T_patch, first_variation_derivative_curvature_curvilinear[0][r]) +  prod(variation_T_patch[0], first_variation_curvature_curvilinear[r]);
            array_1d<double, 3> dk_2_cartesian = prod(T_patch, first_variation_derivative_curvature_curvilinear[1][r]) +  prod(variation_T_patch[1], first_variation_curvature_curvilinear[r]);
            
            array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
            derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
            derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);
          
            //variation of the derivative moment PK2
            rFirstVariationDerivativeMoment[0][r] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0], rFirstVariationMomentCartesian[r]);
            rFirstVariationDerivativeMoment[1][r] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1], rFirstVariationMomentCartesian[r]);
        }

        // 3. Calculate Second Variation Derivative Moment
        for(IndexType r = 0;r < mat_size; r++)
        {
            for(IndexType s = 0; s <= r; s++)
            {
                array_1d<double, 3> dk_1_cartesian = prod(T_patch, second_variation_derivative_curvature_curvilinear[0][r][s]) +  prod(variation_T_patch[0], second_variation_curvature_curvilinear[r][s]);
                array_1d<double, 3> dk_2_cartesian = prod(T_patch, second_variation_derivative_curvature_curvilinear[1][r][s]) +  prod(variation_T_patch[1], second_variation_curvature_curvilinear[r][s]);
  
                array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
                derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
                derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);
               
                //variation of the derivative moment PK2
                rSecondVariationDerivativeMoment[0][r][s] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0], rSecondVariationMomentCartesian[r][s]);
                rSecondVariationDerivativeMoment[1][r][s] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1], rSecondVariationMomentCartesian[r][s]);

                //for symmetry
                rSecondVariationDerivativeMoment[0][s][r] = rSecondVariationDerivativeMoment[0][r][s];
                rSecondVariationDerivativeMoment[1][s][r] = rSecondVariationDerivativeMoment[1][r][s];
            }
        }
    }

    void CouplingNitscheCondition::CalculateVariationMoment(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rMomentCurvilinear,
        array_1d<double, 3>& rMomentCartesian,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix T_patch = ZeroMatrix(3, 3); //Equivalent to Tm (k_cu to k_ca)
        Matrix T_hat_patch = ZeroMatrix(3, 3); //Equivalent to T_e_g (m_ca to m_cu)
        if (rPatch==PatchType::Master)
        {
            T_patch = m_T_vector_master[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_master[IntegrationPointIndex];
        }
        else
        {
            T_patch = m_T_vector_slave[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_slave[IntegrationPointIndex];
        }

        // Compute Variation Curvature
        array_1d<double, 3> curvature_curvilinear = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_curvature_curvilinear;
        std::vector<std::vector<array_1d<double, 3>>> second_variation_curvature_curvilinear;
        first_variation_curvature_curvilinear.resize(mat_size);
        second_variation_curvature_curvilinear.resize(mat_size);
        for(IndexType i = 0; i < mat_size; i++)
        {
            second_variation_curvature_curvilinear[i].resize(mat_size);
            first_variation_curvature_curvilinear[i] = ZeroVector(3);

            for(IndexType j = 0; j < mat_size; j++)
            {
                second_variation_curvature_curvilinear[i][j] = ZeroVector(3);
            }
        }

        CalculateVariationCurvature(IntegrationPointIndex, curvature_curvilinear, first_variation_curvature_curvilinear,
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);
        
        // 1. Calculate Moment
        rMomentCartesian = rThisConstitutiveVariablesCurvature.StressVector;
        rMomentCurvilinear = prod(T_hat_patch, rMomentCartesian);
        
        // 2. Calculate First Variation Moment
        for(IndexType i = 0; i < mat_size; i++)
        {
            array_1d<double, 3> dK_cartesian;
            dK_cartesian = prod(T_patch, first_variation_curvature_curvilinear[i]);
            
            rFirstVariationMomentCartesian[i] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dK_cartesian);
            rFirstVariationMomentCurvilinear[i] = prod(T_hat_patch, rFirstVariationMomentCartesian[i]);
        }

        // 3. Calculate Second Variation Moment
        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s <= r; s++)
            {
                array_1d<double, 3> ddK_ca = ZeroVector(3);
                noalias(ddK_ca) = prod(T_patch, second_variation_curvature_curvilinear[r][s]);

                rSecondVariationMomentCartesian[r][s] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, ddK_ca);
                rSecondVariationMomentCurvilinear[r][s] = prod(T_hat_patch, rSecondVariationMomentCartesian[r][s]);

                rSecondVariationMomentCurvilinear[s][r] = rSecondVariationMomentCurvilinear[r][s];
            }
        }
    }

    void CouplingNitscheCondition::CalculateFirstVariationStressCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationStressCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        //Compute the first variation of the Green-Lagrange strains
        Matrix dE_cartesian = ZeroMatrix(3, mat_size);
        Matrix T_patch = ZeroMatrix(3, 3);

        if (rPatch==PatchType::Master)
        {
            T_patch = m_T_vector_master[IntegrationPointIndex];
        }
        else
        {
            T_patch = m_T_vector_slave[IntegrationPointIndex];
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> dE_curvilinear;
            // strain
            dE_curvilinear[0] = r_DN_De(kr, 0)*rActualKinematic.a1(dirr);
            dE_curvilinear[1] = r_DN_De(kr, 1)*rActualKinematic.a2(dirr);
            dE_curvilinear[2] = 0.5*(r_DN_De(kr, 0)*rActualKinematic.a2(dirr) + rActualKinematic.a1(dirr)*r_DN_De(kr, 1));

            dE_cartesian(0, r) = T_patch(0, 0)*dE_curvilinear[0] + T_patch(0, 1)*dE_curvilinear[1] + T_patch(0, 2)*dE_curvilinear[2];
            dE_cartesian(1, r) = T_patch(1, 0)*dE_curvilinear[0] + T_patch(1, 1)*dE_curvilinear[1] + T_patch(1, 2)*dE_curvilinear[2];
            dE_cartesian(2, r) = T_patch(2, 0)*dE_curvilinear[0] + T_patch(2, 1)*dE_curvilinear[1] + T_patch(2, 2)*dE_curvilinear[2];
        }

        //Compute the first variations of the 2nd Piola-Kichhoff stresses in the local Cartesian bases
        Matrix first_variations_stress_cartesian = ZeroMatrix(3, mat_size);
        first_variations_stress_cartesian = prod(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix,dE_cartesian);

        //Transform the first variations of the 2nd Piola-Kichhoff stresses at the covariant bases
        if (rPatch==PatchType::Master)
        {
            rFirstVariationStressCovariant = prod(m_T_hat_vector_master[IntegrationPointIndex], first_variations_stress_cartesian);
        }
        else
        {
            rFirstVariationStressCovariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], first_variations_stress_cartesian);
        }
    }
    
    void CouplingNitscheCondition::CalculateFirstVariationTraction(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationTraction,
        Vector& rFirstVariationTraction2,
        const double Traction2,
        Matrix& rFirstVariationStressCovariant,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        const Vector& rFirstVariationTwistingMomentGradient,
        const array_1d<double, 4>& rMixedCurvature,
        const std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        //get the normal and tangent vectors
        array_1d<double, 2> n_covariant_vector;
        array_1d<double, 2> t_covariant_vector;
        array_1d<double, 2> t_contravariant_vector;
        if (rPatch==PatchType::Master)
        {
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_master[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_slave[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_slave[IntegrationPointIndex];
        }

        //Compute the first variation of the traction vectors:
        //1. normal vector * derivative stress covariant
        
        // normal vector * covariant base vector
        Matrix n_a = ZeroMatrix(3, 3); 

        for (IndexType r = 0; r < 3; r++)
        {
            n_a (r, 0) = rActualKinematic.a1[r] * n_covariant_vector[0];
            n_a (r, 1) = rActualKinematic.a2[r] * n_covariant_vector[1];
            n_a (r, 2) = rActualKinematic.a1[r] * n_covariant_vector[1] + rActualKinematic.a2[r] * n_covariant_vector[0];
        }

        rFirstVariationTraction = prod(n_a, rFirstVariationStressCovariant);

        // shear vector * covariant base vector
        Matrix n_a_shear = ZeroMatrix(3, 2); 
        for (IndexType r = 0; r < 3; r++)
        {
            n_a_shear (r, 0) = rActualKinematic.a3[r] * n_covariant_vector[0];
            n_a_shear (r, 1) = rActualKinematic.a3[r] * n_covariant_vector[1];
        }

        Matrix first_variations_shear = ZeroMatrix(2, mat_size);
        for(IndexType r = 0;  r < mat_size; r++)
        {
            first_variations_shear(0, r) = rFirstVariationShear[r][0];
            first_variations_shear(1, r) = rFirstVariationShear[r][1];
        }

        rFirstVariationTraction += prod(n_a_shear, first_variations_shear);

        // a3 * d(twisting moment gradient)/dr
        for (IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationTraction(0, r) += rActualKinematic.a3[0]*rFirstVariationTwistingMomentGradient[r];
            rFirstVariationTraction(1, r) += rActualKinematic.a3[1]*rFirstVariationTwistingMomentGradient[r];
            rFirstVariationTraction(2, r) += rActualKinematic.a3[2]*rFirstVariationTwistingMomentGradient[r];
        }

        // dT^3/dr, also used in CalculateSecondVariationTraction
        if (rFirstVariationTraction2.size() != mat_size)
            rFirstVariationTraction2.resize(mat_size, false);
        for (IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationTraction2[r] = n_covariant_vector[0]*rFirstVariationShear[r][0]
                                        + n_covariant_vector[1]*rFirstVariationShear[r][1]
                                        + rFirstVariationTwistingMomentGradient[r];
        }

        //2. derivative normal vector * stress covariant

        // Transform the 2nd Piola-kirchhoff stresses and moments in the covariant systems
        array_1d<double, 3> stress_vector_covariant;
        array_1d<double, 3> moment_vector_covariant;
        if (rPatch==PatchType::Master)
        {
            stress_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }
        else
        {
            stress_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }

        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        // T^3 a3,r
        const double inv_dA = 1.0 / rActualKinematic.dA;
        const double inv_dA3 = 1.0 / std::pow(rActualKinematic.dA, 3);
        Matrix da3 = ZeroMatrix(3, 3);
        Matrix dn = ZeroMatrix(3, 3);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);

            da3(0, 0) = 0;
            da3(0, 1) = -r_DN_De(r, 0) * rActualKinematic.a2[2] + r_DN_De(r, 1) * rActualKinematic.a1[2];
            da3(0, 2) = r_DN_De(r, 0) * rActualKinematic.a2[1] - r_DN_De(r, 1) * rActualKinematic.a1[1];

            da3(1, 0) = r_DN_De(r, 0) * rActualKinematic.a2[2] - r_DN_De(r, 1) * rActualKinematic.a1[2];
            da3(1, 1) = 0;
            da3(1, 2) = -r_DN_De(r, 0) * rActualKinematic.a2[0] + r_DN_De(r, 1) * rActualKinematic.a1[0];

            da3(2, 0) = -r_DN_De(r, 0) * rActualKinematic.a2[1] + r_DN_De(r, 1) * rActualKinematic.a1[1];
            da3(2, 1) = r_DN_De(r, 0) * rActualKinematic.a2[0] - r_DN_De(r, 1) * rActualKinematic.a1[0];
            da3(2, 2) = 0;

            for (IndexType j = 0; j < 3; j++)
            {
                const double a3da3la3 = (rActualKinematic.a3_tilde[0] * da3(j, 0) + rActualKinematic.a3_tilde[1] * da3(j, 1) + rActualKinematic.a3_tilde[2] * da3(j, 2)) * inv_dA3;

                dn(j, 0) = da3(j, 0) * inv_dA - rActualKinematic.a3_tilde[0] * a3da3la3;
                dn(j, 1) = da3(j, 1) * inv_dA - rActualKinematic.a3_tilde[1] * a3da3la3;
                dn(j, 2) = da3(j, 2) * inv_dA - rActualKinematic.a3_tilde[2] * a3da3la3;
            }

            for (IndexType c = 0; c < 3; c++)
            {
                // dn(direction, component)
                rFirstVariationTraction(0, 3 * r + c) += dn(c, 0) * Traction2;
                rFirstVariationTraction(1, 3 * r + c) += dn(c, 1) * Traction2;
                rFirstVariationTraction(2, 3 * r + c) += dn(c, 2) * Traction2;
            }
        }

        // --- bending-curvature contributions
        const double M11 = moment_vector_covariant[0];
        const double M22 = moment_vector_covariant[1];
        const double M12 = moment_vector_covariant[2]; // = M21

        const double b11 = rMixedCurvature[0];
        const double b22 = rMixedCurvature[1];
        const double b12 = rMixedCurvature[2];
        const double b21 = rMixedCurvature[3];

        const double Mn1 = M11 * n_covariant_vector[0] + M12 * n_covariant_vector[1]; // M^{1b} n_b
        const double Mn2 = M12 * n_covariant_vector[0] + M22 * n_covariant_vector[1]; // M^{2b} n_b

        const double Mt1 = M11 * t_covariant_vector[0] + M12 * t_covariant_vector[1]; // M^{1b} t_b
        const double Mt2 = M12 * t_covariant_vector[0] + M22 * t_covariant_vector[1]; // M^{2b} t_b
        double Mnt = n_covariant_vector[0] * Mt1 + n_covariant_vector[1] * Mt2;
        if (OmitInPlaneTwist()) Mnt = 0.0;

        const double b1t = b11 * t_contravariant_vector[0] + b12 * t_contravariant_vector[1]; // b^1_1 t^1 + b^1_2 t^2
        const double b2t = b21 * t_contravariant_vector[0] + b22 * t_contravariant_vector[1]; // b^2_1 t^1 + b^2_2 t^2

        const double bending_T1 = -(b11 * Mn1 + b12 * Mn2);
        const double bending_T2 = -(b21 * Mn1 + b22 * Mn2);

        const double twisting_T1 = -Mnt * b1t;
        const double twisting_T2 = -Mnt * b2t;

        rFirstVariationTraction += r_DN_Dxi*(n_covariant_vector[0]*stress_vector_covariant[0] + n_covariant_vector[1]*stress_vector_covariant[2] + bending_T1 + twisting_T1)+
                                   r_DN_Deta*(n_covariant_vector[1]*stress_vector_covariant[1] + n_covariant_vector[0]*stress_vector_covariant[2] + bending_T2 + twisting_T2);

        Matrix first_variations_moment_covariant = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, first_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        for (IndexType r = 0; r < mat_size; r++)
        {
            const double dM11_r = first_variations_moment_covariant(0, r);
            const double dM22_r = first_variations_moment_covariant(1, r);
            const double dM12_r = first_variations_moment_covariant(2, r); // = dM21_r

            const double dMn1_r = dM11_r * n_covariant_vector[0] + dM12_r * n_covariant_vector[1]; // M^{1b}_,r n_b
            const double dMn2_r = dM12_r * n_covariant_vector[0] + dM22_r * n_covariant_vector[1]; // M^{2b}_,r n_b

            const double dMt1_r = dM11_r * t_covariant_vector[0] + dM12_r * t_covariant_vector[1]; // M^{1b}_,r t_b
            const double dMt2_r = dM12_r * t_covariant_vector[0] + dM22_r * t_covariant_vector[1]; // M^{2b}_,r t_b
            double dMnt_r = n_covariant_vector[0] * dMt1_r + n_covariant_vector[1] * dMt2_r;
            if (OmitInPlaneTwist()) dMnt_r = 0.0;

            const double b11_r = rFirstVariationMixedCurvature[r][0];
            const double b22_r = rFirstVariationMixedCurvature[r][1];
            const double b12_r = rFirstVariationMixedCurvature[r][2];
            const double b21_r = rFirstVariationMixedCurvature[r][3];

            const double db1t_r = b11_r * t_contravariant_vector[0] + b12_r * t_contravariant_vector[1];
            const double db2t_r = b21_r * t_contravariant_vector[0] + b22_r * t_contravariant_vector[1];

            double T1_r = -(b11_r * Mn1 + b12_r * Mn2) - (b11 * dMn1_r + b12 * dMn2_r);
            double T2_r = -(b21_r * Mn1 + b22_r * Mn2) - (b21 * dMn1_r + b22 * dMn2_r);

            T1_r += -(dMnt_r * b1t + Mnt * db1t_r);
            T2_r += -(dMnt_r * b2t + Mnt * db2t_r);

            rFirstVariationTraction(0, r) += rActualKinematic.a1[0]*T1_r + rActualKinematic.a2[0]*T2_r;
            rFirstVariationTraction(1, r) += rActualKinematic.a1[1]*T1_r + rActualKinematic.a2[1]*T2_r;
            rFirstVariationTraction(2, r) += rActualKinematic.a1[2]*T1_r + rActualKinematic.a2[2]*T2_r;
        }
    }

    void CouplingNitscheCondition::CalculateSecondVariationTractionProduct(
        IndexType IntegrationPointIndex,
        Matrix& rPi,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane, 
        const PatchType& rPatch)
    {
        array_1d<double, 2> n_covariant_vector;

        if (rPatch==PatchType::Master)
        {
            rPi = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.ConstitutiveMatrix);
            rPi = prod(rPi, m_T_vector_master[IntegrationPointIndex]);

            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            rPi = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.ConstitutiveMatrix);
            rPi = prod(rPi, m_T_vector_slave[IntegrationPointIndex]);

            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        // normal vector * covariant base vector
        Matrix n_a = ZeroMatrix(3, 3);

        for (IndexType r = 0; r < 3; r++)
        {
            n_a (r, 0) = rActualKinematic.a1[r] * n_covariant_vector[0];
            n_a (r, 1) = rActualKinematic.a2[r] * n_covariant_vector[1];
            n_a (r, 2) = rActualKinematic.a1[r] * n_covariant_vector[1] + rActualKinematic.a2[r] * n_covariant_vector[0];
        }

        rPi = prod(n_a, rPi);
    }

    void CouplingNitscheCondition::CalculateSecondVariationTraction(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationTraction,
        const double Traction2,
        const Vector& rFirstVariationTraction2,
        std::vector<std::vector<array_1d<double, 2>>>& rSecondVariationShear,
        const Matrix& rSecondVariationTwistingMomentGradient,
        const array_1d<double, 4>& rMixedCurvature,
        const std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        const std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationStressCovariant,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        array_1d<double, 3>& rDisplacementMaster,
        array_1d<double, 3>& rDisplacementSlave,
        array_1d<double, 3>& rSecondVariationTractionProduct,
        array_1d<double, 3>& rSecondVariationTractionProductMasterSlave,
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const Matrix& r_DN_De   = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
 
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);
        }

        array_1d<double, 2> n_covariant_vector;
        array_1d<double, 2> t_covariant_vector;
        array_1d<double, 2> t_contravariant_vector;

        if (rPatch==PatchType::Master)
        {
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_master[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
            t_covariant_vector = m_t_covariant_vector_slave[IntegrationPointIndex];
            t_contravariant_vector = m_t_contravariant_vector_slave[IntegrationPointIndex];
        }

        Vector first_variations_stress_covariant_1 = ZeroVector(mat_size);
        Vector first_variations_stress_covariant_2 = ZeroVector(mat_size);
        Vector first_variations_stress_covariant_3 = ZeroVector(mat_size);

        for (IndexType r = 0; r < mat_size; r++)
        {
            first_variations_stress_covariant_1(r) = rFirstVariationStressCovariant(0, r);
            first_variations_stress_covariant_2(r) = rFirstVariationStressCovariant(1, r);
            first_variations_stress_covariant_3(r) = rFirstVariationStressCovariant(2, r);
        }

        // displacement * first variation stress covariant
        Matrix displacement_dNCovariant1_master = ZeroMatrix(3, mat_size); 
        Matrix displacement_dNCovariant2_master = ZeroMatrix(3, mat_size); 
        Matrix displacement_dNCovariant3_master = ZeroMatrix(3, mat_size); 

        Matrix displacement_dNCovariant1_slave = ZeroMatrix(3, mat_size); 
        Matrix displacement_dNCovariant2_slave = ZeroMatrix(3, mat_size); 
        Matrix displacement_dNCovariant3_slave = ZeroMatrix(3, mat_size); 

        for (IndexType r = 0; r < mat_size; r++)
        {
            displacement_dNCovariant1_master(0, r) = rDisplacementMaster(0)*first_variations_stress_covariant_1(r);
            displacement_dNCovariant1_master(1, r) = rDisplacementMaster(1)*first_variations_stress_covariant_1(r);
            displacement_dNCovariant1_master(2, r) = rDisplacementMaster(2)*first_variations_stress_covariant_1(r);

            displacement_dNCovariant2_master(0, r) = rDisplacementMaster(0)*first_variations_stress_covariant_2(r);
            displacement_dNCovariant2_master(1, r) = rDisplacementMaster(1)*first_variations_stress_covariant_2(r);
            displacement_dNCovariant2_master(2, r) = rDisplacementMaster(2)*first_variations_stress_covariant_2(r);

            displacement_dNCovariant3_master(0, r) = rDisplacementMaster(0)*first_variations_stress_covariant_3(r);
            displacement_dNCovariant3_master(1, r) = rDisplacementMaster(1)*first_variations_stress_covariant_3(r);
            displacement_dNCovariant3_master(2, r) = rDisplacementMaster(2)*first_variations_stress_covariant_3(r);

            displacement_dNCovariant1_slave(0, r) = rDisplacementSlave(0)*first_variations_stress_covariant_1(r);
            displacement_dNCovariant1_slave(1, r) = rDisplacementSlave(1)*first_variations_stress_covariant_1(r);
            displacement_dNCovariant1_slave(2, r) = rDisplacementSlave(2)*first_variations_stress_covariant_1(r);

            displacement_dNCovariant2_slave(0, r) = rDisplacementSlave(0)*first_variations_stress_covariant_2(r);
            displacement_dNCovariant2_slave(1, r) = rDisplacementSlave(1)*first_variations_stress_covariant_2(r);
            displacement_dNCovariant2_slave(2, r) = rDisplacementSlave(2)*first_variations_stress_covariant_2(r);

            displacement_dNCovariant3_slave(0, r) = rDisplacementSlave(0)*first_variations_stress_covariant_3(r);
            displacement_dNCovariant3_slave(1, r) = rDisplacementSlave(1)*first_variations_stress_covariant_3(r);
            displacement_dNCovariant3_slave(2, r) = rDisplacementSlave(2)*first_variations_stress_covariant_3(r);
        }

        if (rPatch==PatchType::Slave)
        {
            displacement_dNCovariant1_master *= -1.0;
            displacement_dNCovariant2_master *= -1.0;
            displacement_dNCovariant3_master *= -1.0;

            displacement_dNCovariant1_slave *= -1.0;
            displacement_dNCovariant2_slave *= -1.0;
            displacement_dNCovariant3_slave *= -1.0;
        }

        rSecondVariationTraction += prod(trans(r_DN_Dxi), r_DN_Dxi)*rSecondVariationTractionProduct(0);
        rSecondVariationTraction += prod(trans(r_DN_Deta), r_DN_Deta)*rSecondVariationTractionProduct(1);
        rSecondVariationTraction += 0.5*(prod(trans(r_DN_Dxi), r_DN_Deta) + prod(trans(r_DN_Deta), r_DN_Dxi))*rSecondVariationTractionProduct(2);

        rSecondVariationTraction -= prod(trans(r_DN_Dxi), r_DN_Dxi)*rSecondVariationTractionProductMasterSlave(0);
        rSecondVariationTraction -= prod(trans(r_DN_Deta), r_DN_Deta)*rSecondVariationTractionProductMasterSlave(1);
        rSecondVariationTraction -= 0.5*(prod(trans(r_DN_Dxi), r_DN_Deta) + prod(trans(r_DN_Deta), r_DN_Dxi))*rSecondVariationTractionProductMasterSlave(2);

        rSecondVariationTraction += prod(trans(r_DN_Dxi), displacement_dNCovariant1_master)*n_covariant_vector(0);
        rSecondVariationTraction += prod(trans(r_DN_Deta), displacement_dNCovariant2_master)*n_covariant_vector(1);
        rSecondVariationTraction += (prod(trans(r_DN_Dxi), displacement_dNCovariant3_master)*n_covariant_vector(1) + prod(trans(r_DN_Deta), displacement_dNCovariant3_master)*n_covariant_vector(0));

        rSecondVariationTraction += prod(trans(displacement_dNCovariant1_master), r_DN_Dxi)*n_covariant_vector(0);
        rSecondVariationTraction += prod(trans(displacement_dNCovariant2_master), r_DN_Deta)*n_covariant_vector(1);
        rSecondVariationTraction += (prod(trans(displacement_dNCovariant3_master), r_DN_Dxi)*n_covariant_vector(1) + prod(trans(displacement_dNCovariant3_master), r_DN_Deta)*n_covariant_vector(0));

        rSecondVariationTraction -= prod(trans(r_DN_Dxi), displacement_dNCovariant1_slave)*n_covariant_vector(0);
        rSecondVariationTraction -= prod(trans(r_DN_Deta), displacement_dNCovariant2_slave)*n_covariant_vector(1);
        rSecondVariationTraction -= (prod(trans(r_DN_Dxi), displacement_dNCovariant3_slave)*n_covariant_vector(1) + prod(trans(r_DN_Deta), displacement_dNCovariant3_slave)*n_covariant_vector(0));

        rSecondVariationTraction -= prod(trans(displacement_dNCovariant1_slave), r_DN_Dxi)*n_covariant_vector(0);
        rSecondVariationTraction -= prod(trans(displacement_dNCovariant2_slave), r_DN_Deta)*n_covariant_vector(1);
        rSecondVariationTraction -= (prod(trans(displacement_dNCovariant3_slave), r_DN_Dxi)*n_covariant_vector(1) + prod(trans(displacement_dNCovariant3_slave), r_DN_Deta)*n_covariant_vector(0));

        //shear part
        array_1d<double, 3> delta_displacement = ZeroVector(3);
        if (rPatch==PatchType::Master)
        {
            delta_displacement = rDisplacementMaster - rDisplacementSlave;
        }
        else
        {
            delta_displacement = -rDisplacementMaster + rDisplacementSlave;
        }

        const double a3_dot_u = rActualKinematic.a3[0]*delta_displacement[0] + rActualKinematic.a3[1]*delta_displacement[1] + rActualKinematic.a3[2]*delta_displacement[2];

        // a3,r and a3,rs for T^3,s a3,r + T^3,r a3,s + T^3 a3,rs
        const double dA = rActualKinematic.dA;
        std::vector<array_1d<double, 3>> a1_r_vec(mat_size), a2_r_vec(mat_size);
        std::vector<array_1d<double, 3>> tilde_a3_r(mat_size);
        std::vector<double> bar_a3_r(mat_size);
        std::vector<array_1d<double, 3>> a3_r(mat_size);

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;
            a1_r_vec[r] = ZeroVector(3);
            a2_r_vec[r] = ZeroVector(3);
            a1_r_vec[r][dirr] = r_DN_De(kr, 0);
            a2_r_vec[r][dirr] = r_DN_De(kr, 1);

            tilde_a3_r[r] = MathUtils<double>::CrossProduct(a1_r_vec[r], rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1, a2_r_vec[r]);
            bar_a3_r[r] = inner_prod(rActualKinematic.a3, tilde_a3_r[r]);
            a3_r[r] = tilde_a3_r[r]/dA - rActualKinematic.a3*bar_a3_r[r]/dA;
        }

        for(IndexType r = 0; r < mat_size; r++)
        {
            for(IndexType s = 0; s < mat_size; s++)
            {
                rSecondVariationTraction(r, s) += (rActualKinematic.a3[0]*(rSecondVariationShear[r][s][0]*n_covariant_vector[0]+rSecondVariationShear[r][s][1]*n_covariant_vector[1]))*delta_displacement[0] +
                                                  (rActualKinematic.a3[1]*(rSecondVariationShear[r][s][0]*n_covariant_vector[0]+rSecondVariationShear[r][s][1]*n_covariant_vector[1]))*delta_displacement[1] +
                                                  (rActualKinematic.a3[2]*(rSecondVariationShear[r][s][0]*n_covariant_vector[0]+rSecondVariationShear[r][s][1]*n_covariant_vector[1]))*delta_displacement[2];

                // a3-direction "(M^{ab} n_a t_b),t"
                rSecondVariationTraction(r, s) += a3_dot_u * rSecondVariationTwistingMomentGradient(r, s);

                // T^3,s*a3,r + T^3,r*a3,s + T^3*a3,rs
                array_1d<double, 3> tilde_a3_rs = MathUtils<double>::CrossProduct(a1_r_vec[r], a2_r_vec[s]) + MathUtils<double>::CrossProduct(a1_r_vec[s], a2_r_vec[r]);
                double bar_a3_rs = inner_prod(a3_r[s], tilde_a3_r[r]) + inner_prod(rActualKinematic.a3, tilde_a3_rs);

                array_1d<double, 3> a3_rs = (tilde_a3_rs*dA - bar_a3_r[s]*tilde_a3_r[r]) / (dA*dA)
                                          - (bar_a3_rs*rActualKinematic.a3_tilde + bar_a3_r[r]*tilde_a3_r[s]) / (dA*dA)
                                          + 2.0*bar_a3_r[r]*bar_a3_r[s]*rActualKinematic.a3_tilde / (dA*dA*dA);

                rSecondVariationTraction(r, s) += rFirstVariationTraction2[r] * inner_prod(a3_r[s], delta_displacement)
                                                 + rFirstVariationTraction2[s] * inner_prod(a3_r[r], delta_displacement)
                                                 + Traction2 * inner_prod(a3_rs, delta_displacement);
            }
        }

        //bending-curvature
        array_1d<double, 3> moment_vector_covariant;
        if (rPatch==PatchType::Master)
        {
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }
        else
        {
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }

        const double M11 = moment_vector_covariant[0];
        const double M22 = moment_vector_covariant[1];
        const double M12 = moment_vector_covariant[2]; // = M21

        const double b11 = rMixedCurvature[0];
        const double b22 = rMixedCurvature[1];
        const double b12 = rMixedCurvature[2];
        const double b21 = rMixedCurvature[3];

        const double Mn1 = M11 * n_covariant_vector[0] + M12 * n_covariant_vector[1]; // M^{1b} n_b
        const double Mn2 = M12 * n_covariant_vector[0] + M22 * n_covariant_vector[1]; // M^{2b} n_b

        const double Mt1 = M11 * t_covariant_vector[0] + M12 * t_covariant_vector[1]; // M^{1b} t_b
        const double Mt2 = M12 * t_covariant_vector[0] + M22 * t_covariant_vector[1]; // M^{2b} t_b
        double Mnt = n_covariant_vector[0] * Mt1 + n_covariant_vector[1] * Mt2;
        if (OmitInPlaneTwist()) Mnt = 0.0;

        const double b1t = b11 * t_contravariant_vector[0] + b12 * t_contravariant_vector[1]; // b^1_1 t^1 + b^1_2 t^2
        const double b2t = b21 * t_contravariant_vector[0] + b22 * t_contravariant_vector[1]; // b^2_1 t^1 + b^2_2 t^2

        Matrix first_variations_moment_covariant = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, first_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        std::vector<std::vector<array_1d<double, 3>>> second_variations_moment_covariant;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, second_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        Vector b11_r_arr = ZeroVector(mat_size);
        Vector b22_r_arr = ZeroVector(mat_size);
        Vector b12_r_arr = ZeroVector(mat_size);
        Vector b21_r_arr = ZeroVector(mat_size);
        Vector dMn1_r_arr = ZeroVector(mat_size);
        Vector dMn2_r_arr = ZeroVector(mat_size);
        Vector dMnt_r_arr = ZeroVector(mat_size);
        Vector db1t_r_arr = ZeroVector(mat_size);
        Vector db2t_r_arr = ZeroVector(mat_size);
        Vector T1_r_arr = ZeroVector(mat_size);
        Vector T2_r_arr = ZeroVector(mat_size);
        Vector a1r_dot_u = ZeroVector(mat_size); // (a1,r) . [[u]]
        Vector a2r_dot_u = ZeroVector(mat_size); // (a2,r) . [[u]]

        for (IndexType r = 0; r < mat_size; r++)
        {
            b11_r_arr[r] = rFirstVariationMixedCurvature[r][0];
            b22_r_arr[r] = rFirstVariationMixedCurvature[r][1];
            b12_r_arr[r] = rFirstVariationMixedCurvature[r][2];
            b21_r_arr[r] = rFirstVariationMixedCurvature[r][3];

            const double dM11_r = first_variations_moment_covariant(0, r);
            const double dM22_r = first_variations_moment_covariant(1, r);
            const double dM12_r = first_variations_moment_covariant(2, r);
            dMn1_r_arr[r] = dM11_r * n_covariant_vector[0] + dM12_r * n_covariant_vector[1];
            dMn2_r_arr[r] = dM12_r * n_covariant_vector[0] + dM22_r * n_covariant_vector[1];

            const double dMt1_r = dM11_r * t_covariant_vector[0] + dM12_r * t_covariant_vector[1];
            const double dMt2_r = dM12_r * t_covariant_vector[0] + dM22_r * t_covariant_vector[1];
            dMnt_r_arr[r] = n_covariant_vector[0] * dMt1_r + n_covariant_vector[1] * dMt2_r;
            if (OmitInPlaneTwist()) dMnt_r_arr[r] = 0.0;

            db1t_r_arr[r] = b11_r_arr[r] * t_contravariant_vector[0] + b12_r_arr[r] * t_contravariant_vector[1];
            db2t_r_arr[r] = b21_r_arr[r] * t_contravariant_vector[0] + b22_r_arr[r] * t_contravariant_vector[1];

            T1_r_arr[r] = -(b11_r_arr[r] * Mn1 + b12_r_arr[r] * Mn2) - (b11 * dMn1_r_arr[r] + b12 * dMn2_r_arr[r]);
            T2_r_arr[r] = -(b21_r_arr[r] * Mn1 + b22_r_arr[r] * Mn2) - (b21 * dMn1_r_arr[r] + b22 * dMn2_r_arr[r]);

            T1_r_arr[r] += -(dMnt_r_arr[r] * b1t + Mnt * db1t_r_arr[r]);
            T2_r_arr[r] += -(dMnt_r_arr[r] * b2t + Mnt * db2t_r_arr[r]);

            a1r_dot_u[r] = r_DN_Dxi(0, r)*delta_displacement[0] + r_DN_Dxi(1, r)*delta_displacement[1] + r_DN_Dxi(2, r)*delta_displacement[2];
            a2r_dot_u[r] = r_DN_Deta(0, r)*delta_displacement[0] + r_DN_Deta(1, r)*delta_displacement[1] + r_DN_Deta(2, r)*delta_displacement[2];
        }

        const double a1_dot_u = rActualKinematic.a1[0]*delta_displacement[0] + rActualKinematic.a1[1]*delta_displacement[1] + rActualKinematic.a1[2]*delta_displacement[2];
        const double a2_dot_u = rActualKinematic.a2[0]*delta_displacement[0] + rActualKinematic.a2[1]*delta_displacement[1] + rActualKinematic.a2[2]*delta_displacement[2];

        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s < mat_size; s++)
            {
                const double b11_rs = rSecondVariationMixedCurvature[r][s][0];
                const double b22_rs = rSecondVariationMixedCurvature[r][s][1];
                const double b12_rs = rSecondVariationMixedCurvature[r][s][2];
                const double b21_rs = rSecondVariationMixedCurvature[r][s][3];

                const double dM11_rs = second_variations_moment_covariant[r][s][0];
                const double dM22_rs = second_variations_moment_covariant[r][s][1];
                const double dM12_rs = second_variations_moment_covariant[r][s][2];
                const double dMn1_rs = dM11_rs * n_covariant_vector[0] + dM12_rs * n_covariant_vector[1];
                const double dMn2_rs = dM12_rs * n_covariant_vector[0] + dM22_rs * n_covariant_vector[1];

                const double dMt1_rs = dM11_rs * t_covariant_vector[0] + dM12_rs * t_covariant_vector[1];
                const double dMt2_rs = dM12_rs * t_covariant_vector[0] + dM22_rs * t_covariant_vector[1];
                double dMnt_rs = n_covariant_vector[0] * dMt1_rs + n_covariant_vector[1] * dMt2_rs;
                if (OmitInPlaneTwist()) dMnt_rs = 0.0;

                const double db1t_rs = b11_rs * t_contravariant_vector[0] + b12_rs * t_contravariant_vector[1];
                const double db2t_rs = b21_rs * t_contravariant_vector[0] + b22_rs * t_contravariant_vector[1];

                double T1_rs = -(b11_rs * Mn1 + b12_rs * Mn2)
                                    - (b11_r_arr[r] * dMn1_r_arr[s] + b12_r_arr[r] * dMn2_r_arr[s])
                                    - (b11_r_arr[s] * dMn1_r_arr[r] + b12_r_arr[s] * dMn2_r_arr[r])
                                    - (b11 * dMn1_rs + b12 * dMn2_rs);
                double T2_rs = -(b21_rs * Mn1 + b22_rs * Mn2)
                                    - (b21_r_arr[r] * dMn1_r_arr[s] + b22_r_arr[r] * dMn2_r_arr[s])
                                    - (b21_r_arr[s] * dMn1_r_arr[r] + b22_r_arr[s] * dMn2_r_arr[r])
                                    - (b21 * dMn1_rs + b22 * dMn2_rs);

                T1_rs += -(dMnt_rs * b1t + dMnt_r_arr[r] * db1t_r_arr[s] + dMnt_r_arr[s] * db1t_r_arr[r] + Mnt * db1t_rs);
                T2_rs += -(dMnt_rs * b2t + dMnt_r_arr[r] * db2t_r_arr[s] + dMnt_r_arr[s] * db2t_r_arr[r] + Mnt * db2t_rs);

                rSecondVariationTraction(r, s) += a1r_dot_u[r]*T1_r_arr[s] + a1r_dot_u[s]*T1_r_arr[r] + a1_dot_u*T1_rs
                                                 + a2r_dot_u[r]*T2_r_arr[s] + a2r_dot_u[s]*T2_r_arr[r] + a2_dot_u*T2_rs;
            }
        }
    }
    
    ///@}
    ///@name Results on Gauss Points
    ///@{

    void CouplingNitscheCondition::CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
    )
    {
        const auto& r_geometry = GetGeometry();
        const auto& r_integration_points = r_geometry.IntegrationPoints();

        if (rOutput.size() != r_integration_points.size())
        {
            rOutput.resize(r_integration_points.size());
        }

        if(rVariable==NITSCHE_STABILIZATION_FACTOR)
        {
            for (IndexType point_number = 0; point_number < r_integration_points.size(); ++point_number)
            {
                rOutput[point_number] = GetProperties()[NITSCHE_STABILIZATION_FACTOR];
            }
        }
    }

    void CouplingNitscheCondition::CalculateMoment(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rMoment,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        // Transform the 2nd Piola-kirchhoff moment in the covariant systems
        array_1d<double, 3> moment_vector_covariant;
        array_1d<double, 2> n_covariant_vector;

        if (rPatch==PatchType::Master)
        {
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        // Compute the stress components
        Matrix Palphabeta = ZeroMatrix(2, 2);
        Palphabeta(0,0) = moment_vector_covariant[0];
        Palphabeta(1,1) = moment_vector_covariant[1];
        Palphabeta(0,1) = moment_vector_covariant[2];
        Palphabeta(1,0) = Palphabeta(0,1);
        
        // Compute the traction vectors
        rMoment[0] = rActualKinematic.a1[0]*(Palphabeta(0,0)*n_covariant_vector[0]+Palphabeta(0,1)*n_covariant_vector[1]) 
                   + rActualKinematic.a2[0]*(Palphabeta(1,0)*n_covariant_vector[0]+Palphabeta(1,1)*n_covariant_vector[1]);
        rMoment[1] = rActualKinematic.a1[1]*(Palphabeta(0,0)*n_covariant_vector[0]+Palphabeta(0,1)*n_covariant_vector[1]) 
                   + rActualKinematic.a2[1]*(Palphabeta(1,0)*n_covariant_vector[0]+Palphabeta(1,1)*n_covariant_vector[1]);
        rMoment[2] = rActualKinematic.a1[2]*(Palphabeta(0,0)*n_covariant_vector[0]+Palphabeta(0,1)*n_covariant_vector[1]) 
                   + rActualKinematic.a2[2]*(Palphabeta(1,0)*n_covariant_vector[0]+Palphabeta(1,1)*n_covariant_vector[1]);
    }

    void CouplingNitscheCondition::CalculateFirstVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        Matrix da3 = ZeroMatrix(3, 3);
        Matrix dn = ZeroMatrix(3, 3);
        Matrix b = ZeroMatrix(3, mat_size);

        double inv_dA = 1 / rActualKinematic.dA;
        double inv_dA3 = 1 / std::pow(rActualKinematic.dA, 3);

        Matrix H = ZeroMatrix(3, 3);
        CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex), ConfigurationType::Current, rPatch);

        //Compute the first variation of the Green-Lagrange curvature
        Matrix dK_curvilinear = ZeroMatrix(3, mat_size);
        Matrix dK_cartesian = ZeroMatrix(3, mat_size);
        Matrix T_patch = ZeroMatrix(3, 3);

        if (rPatch==PatchType::Master)
        {
            T_patch = m_T_vector_master[IntegrationPointIndex];
        }
        else
        {
            T_patch = m_T_vector_slave[IntegrationPointIndex];
        }

        for (IndexType i = 0; i < number_of_control_points; i++)
        {
            IndexType index = 3 * i;
            //first line
            da3(0, 0) = 0;
            da3(0, 1) = -r_DN_De(i, 0) * rActualKinematic.a2[2] + r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(0, 2) = r_DN_De(i, 0) * rActualKinematic.a2[1] - r_DN_De(i, 1) * rActualKinematic.a1[1];

            //second line
            da3(1, 0) = r_DN_De(i, 0) * rActualKinematic.a2[2] - r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(1, 1) = 0;
            da3(1, 2) = -r_DN_De(i, 0) * rActualKinematic.a2[0] + r_DN_De(i, 1) * rActualKinematic.a1[0];

            //third line
            da3(2, 0) = -r_DN_De(i, 0) * rActualKinematic.a2[1] + r_DN_De(i, 1) * rActualKinematic.a1[1];
            da3(2, 1) = r_DN_De(i, 0) * rActualKinematic.a2[0] - r_DN_De(i, 1) * rActualKinematic.a1[0];
            da3(2, 2) = 0;

            for (IndexType j = 0; j < 3; j++)
            {
                double a3da3la3 = (rActualKinematic.a3_tilde[0] * da3(j, 0) + rActualKinematic.a3_tilde[1] * da3(j, 1) + rActualKinematic.a3_tilde[2] * da3(j, 2)) * inv_dA3;

                dn(j, 0) = da3(j, 0) * inv_dA - rActualKinematic.a3_tilde[0] * a3da3la3;
                dn(j, 1) = da3(j, 1) * inv_dA - rActualKinematic.a3_tilde[1] * a3da3la3;
                dn(j, 2) = da3(j, 2) * inv_dA - rActualKinematic.a3_tilde[2] * a3da3la3;
            }

            // curvature vector [K11,K22,K12] referred to curvilinear coordinate system
            dK_curvilinear(0, index) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[0] + H(0, 0) * dn(0, 0) + H(1, 0) * dn(0, 1) + H(2, 0) * dn(0, 2));
            dK_curvilinear(0, index + 1) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[1] + H(0, 0) * dn(1, 0) + H(1, 0) * dn(1, 1) + H(2, 0) * dn(1, 2));
            dK_curvilinear(0, index + 2) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[2] + H(0, 0) * dn(2, 0) + H(1, 0) * dn(2, 1) + H(2, 0) * dn(2, 2));

            //second line
            dK_curvilinear(1, index) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[0] + H(0, 1) * dn(0, 0) + H(1, 1) * dn(0, 1) + H(2, 1) * dn(0, 2));
            dK_curvilinear(1, index + 1) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[1] + H(0, 1) * dn(1, 0) + H(1, 1) * dn(1, 1) + H(2, 1) * dn(1, 2));
            dK_curvilinear(1, index + 2) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[2] + H(0, 1) * dn(2, 0) + H(1, 1) * dn(2, 1) + H(2, 1) * dn(2, 2));

            //third line
            dK_curvilinear(2, index) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[0] + H(0, 2) * dn(0, 0) + H(1, 2) * dn(0, 1) + H(2, 2) * dn(0, 2));
            dK_curvilinear(2, index + 1) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[1] + H(0, 2) * dn(1, 0) + H(1, 2) * dn(1, 1) + H(2, 2) * dn(1, 2));
            dK_curvilinear(2, index + 2) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[2] + H(0, 2) * dn(2, 0) + H(1, 2) * dn(2, 1) + H(2, 2) * dn(2, 2));
        }

        noalias(dK_cartesian) = prod(T_patch, dK_curvilinear);

        //Compute the first variations of the 2nd Piola-Kichhoff moments in the local Cartesian bases
        Matrix first_variations_moment_cartesian = ZeroMatrix(3, mat_size);
        first_variations_moment_cartesian = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix,dK_cartesian);

        //Transform the first variations of the 2nd Piola-Kichhoff moments at the covariant bases
        if (rPatch==PatchType::Master)
        {
            rFirstVariationMomentCovariant = prod(m_T_hat_vector_master[IntegrationPointIndex], first_variations_moment_cartesian);
        }
        else
        {
            rFirstVariationMomentCovariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], first_variations_moment_cartesian);
        }
    }

    void CouplingNitscheCondition::CalculateSecondVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        // Get the first and second variation of the Green-Lagrange curvature (curvilinear).
        array_1d<double, 3> curvature_curvilinear = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_curvature_curvilinear;
        std::vector<std::vector<array_1d<double, 3>>> second_variation_curvature_curvilinear;
        first_variation_curvature_curvilinear.resize(mat_size);
        second_variation_curvature_curvilinear.resize(mat_size);
        for (IndexType i = 0; i < mat_size; i++)
        {
            second_variation_curvature_curvilinear[i].resize(mat_size);
            first_variation_curvature_curvilinear[i] = ZeroVector(3);
            for (IndexType j = 0; j < mat_size; j++)
            {
                second_variation_curvature_curvilinear[i][j] = ZeroVector(3);
            }
        }

        CalculateVariationCurvature(IntegrationPointIndex, curvature_curvilinear, first_variation_curvature_curvilinear,
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        Matrix T_patch = ZeroMatrix(3, 3);
        Matrix T_hat_patch = ZeroMatrix(3, 3);
        if (rPatch==PatchType::Master)
        {
            T_patch = m_T_vector_master[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_master[IntegrationPointIndex];
        }
        else
        {
            T_patch = m_T_vector_slave[IntegrationPointIndex];
            T_hat_patch = m_T_hat_vector_slave[IntegrationPointIndex];
        }

        if (rSecondVariationMomentCovariant.size() != mat_size) {
            rSecondVariationMomentCovariant.resize(mat_size);
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            if (rSecondVariationMomentCovariant[r].size() != mat_size) {
                rSecondVariationMomentCovariant[r].resize(mat_size);
            }
            for (IndexType s = 0; s <= r; s++)
            {
                const array_1d<double, 3> dK_cartesian_rs = prod(T_patch, second_variation_curvature_curvilinear[r][s]);
                const array_1d<double, 3> dM_cartesian_rs = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dK_cartesian_rs);
                const array_1d<double, 3> dM_covariant_rs = prod(T_hat_patch, dM_cartesian_rs);

                rSecondVariationMomentCovariant[r][s] = dM_covariant_rs;
                rSecondVariationMomentCovariant[s][r] = dM_covariant_rs;
            }
        }
    }

    void CouplingNitscheCondition::CalculateFirstVariationMomentT2(
        IndexType IntegrationPointIndex,
        Vector& rFirstVariationMomentT2,
        const Matrix& rFirstVariationMomentCovariant,
        const Matrix& rFirstVariationT2,
        const array_1d<double, 3>& rT2,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);
        
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        Matrix first_variations_moment = ZeroMatrix(3, mat_size);
        Vector first_variation_moment_T2 = ZeroVector(mat_size);

        //get the normal vector
        array_1d<double, 2> n_covariant_vector; 
        if (rPatch==PatchType::Master)
        {
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        //Compute the first variation of the traction vectors:
        //1. normal vector * derivative stress covariant
        
        // normal vector * covariant base vector
        Matrix n_a = ZeroMatrix(3, 3); 

        for (IndexType r = 0; r < 3; r++)
        {
            n_a (r, 0) = rActualKinematic.a1[r] * n_covariant_vector[0];
            n_a (r, 1) = rActualKinematic.a2[r] * n_covariant_vector[1];
            n_a (r, 2) = rActualKinematic.a1[r] * n_covariant_vector[1] + rActualKinematic.a2[r] * n_covariant_vector[0];
        }

        first_variations_moment += prod(n_a, rFirstVariationMomentCovariant);

        //2. derivative normal vector * moment covariant
        
        // Transform the 2nd Piola-kirchhoff stresses in the covariant systems
        array_1d<double, 3> moment_vector_covariant;
        if (rPatch==PatchType::Master)
        {
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }
        else
        {
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        }

        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);
        }

        first_variations_moment += r_DN_Dxi*(n_covariant_vector[0]*moment_vector_covariant[0] + n_covariant_vector[1]*moment_vector_covariant[2])+
                                 r_DN_Deta*(n_covariant_vector[1]*moment_vector_covariant[1] + n_covariant_vector[0]*moment_vector_covariant[2]);

        for (SizeType i = 0; i < mat_size; ++i){
            first_variation_moment_T2(i) = rT2[0] * first_variations_moment(0, i) + rT2[1] * first_variations_moment(1, i) +
                                           rT2[2] * first_variations_moment(2, i);
        }

        // Assemble 1 and 2 contributions
        rFirstVariationMomentT2 += first_variation_moment_T2;

        //3. normal vector * derivative traction T2
        Matrix temp_multiplication_traction = ZeroMatrix(3, mat_size);
        Vector temp_first_variation_moment_T2 = ZeroVector(mat_size);

        temp_multiplication_traction = prod(trans(n_a), rFirstVariationT2);
        for (SizeType i = 0; i < mat_size; ++i){
            temp_first_variation_moment_T2(i) = moment_vector_covariant[0] * temp_multiplication_traction(0, i) + moment_vector_covariant[1] * temp_multiplication_traction(1, i) +
                                                moment_vector_covariant[2] * temp_multiplication_traction(2, i);
        }

        // Assemble 3 contributions
        rFirstVariationMomentT2 += temp_first_variation_moment_T2;
    }

    void CouplingNitscheCondition::CalculateSecondVariationMomentProduct(
        IndexType IntegrationPointIndex,
        Matrix& rPi,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch)
    {
        array_1d<double, 2> n_covariant_vector;

        if (rPatch==PatchType::Master)
        {
            rPi = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.ConstitutiveMatrix);
            rPi = prod(rPi, m_T_vector_master[IntegrationPointIndex]);

            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            rPi = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.ConstitutiveMatrix);
            rPi = prod(rPi, m_T_vector_slave[IntegrationPointIndex]);

            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        // normal vector * covariant base vector
        Matrix n_a = ZeroMatrix(3, 3);

        for (IndexType r = 0; r < 3; r++)
        {
            n_a (r, 0) = rActualKinematic.a1[r] * n_covariant_vector[0];
            n_a (r, 1) = rActualKinematic.a2[r] * n_covariant_vector[1];
            n_a (r, 2) = rActualKinematic.a1[r] * n_covariant_vector[1] + rActualKinematic.a2[r] * n_covariant_vector[0];
        }

        rPi = prod(n_a, rPi);
    }

    void CouplingNitscheCondition::CalculateSecondVariationMomentT2(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationMoment,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationMomentCovariant, 
        const Matrix& rFirstVariationT2,
        array_1d<double, 3>& T2Master,
        array_1d<double, 3>& T2Slave,
        array_1d<double, 3>& rSecondVariationMomentProduct,
        array_1d<double, 3>& rSecondVariationMomentProductMasterSlave,
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const Matrix& r_DN_De   = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
 
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);
        }

        //Second variation of moment * base vector
        double l_a3 = norm_2(rActualKinematic.a3_tilde);
        double l_a3_3 = pow(l_a3, 3);
        double l_a3_5 = pow(l_a3, 5);
        double inv_l_a3 = 1 / l_a3;
        double inv_l_a3_3 = 1 / l_a3_3;
        double inv_l_a3_5 = 1 / l_a3_5;

        Matrix S_da3 = ZeroMatrix(3, mat_size);
        Vector S_a3_da3 = ZeroVector(mat_size);
        Vector S_a3_da3_l_a3_3 = ZeroVector(mat_size);
        Matrix S_dn = ZeroMatrix(3, mat_size);

        Matrix H = ZeroMatrix(3, 3);
        CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod()), ConfigurationType::Current, rPatch);

        //First variation of curvature w.r.t. dof
        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> S_dg_1 = ZeroVector(3);
            array_1d<double, 3> S_dg_2 = ZeroVector(3);
            S_dg_1(dirr) = r_DN_De(kr, 0);
            S_dg_2(dirr) = r_DN_De(kr, 1);

            // curvature
            S_da3(0, r) = S_dg_1(1) * rActualKinematic.a2(2) - S_dg_1(2) * rActualKinematic.a2(1) + rActualKinematic.a1(1) * S_dg_2(2) - rActualKinematic.a1(2) * S_dg_2(1);
            S_da3(1, r) = S_dg_1(2) * rActualKinematic.a2(0) - S_dg_1(0) * rActualKinematic.a2(2) + rActualKinematic.a1(2) * S_dg_2(0) - rActualKinematic.a1(0) * S_dg_2(2);
            S_da3(2, r) = S_dg_1(0) * rActualKinematic.a2(1) - S_dg_1(1) * rActualKinematic.a2(0) + rActualKinematic.a1(0) * S_dg_2(1) - rActualKinematic.a1(1) * S_dg_2(0);

            S_a3_da3[r] = rActualKinematic.a3_tilde[0] * S_da3(0, r) + rActualKinematic.a3_tilde[1] * S_da3(1, r) + rActualKinematic.a3_tilde[2] * S_da3(2, r);
            S_a3_da3_l_a3_3[r] = S_a3_da3[r] * inv_l_a3_3;

            S_dn(0, r) = S_da3(0, r) * inv_l_a3 - rActualKinematic.a3_tilde[0] * S_a3_da3_l_a3_3[r];
            S_dn(1, r) = S_da3(1, r) * inv_l_a3 - rActualKinematic.a3_tilde[1] * S_a3_da3_l_a3_3[r];
            S_dn(2, r) = S_da3(2, r) * inv_l_a3 - rActualKinematic.a3_tilde[2] * S_a3_da3_l_a3_3[r];
        }

        //Second variation of curvature w.r.t. dofs
        for (IndexType r = 0; r < mat_size; r++)
        {
            // local node number kr and dof direction dirr
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            for (IndexType s = 0; s <= r; s++)
            {
                // local node number ks and dof direction dirs
                IndexType ks = s / 3;
                IndexType dirs = s % 3;

                array_1d<double, 3> dda3 = ZeroVector(3);
                int dirt = 4 - static_cast<int>(dirr) - static_cast<int>(dirs);
                int ddir = static_cast<int>(dirr) - static_cast<int>(dirs);
                if (ddir == -1) dda3(dirt - 1) = r_DN_De(kr, 0) * r_DN_De(ks, 1) - r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == 2) dda3(dirt - 1) = r_DN_De(kr, 0) * r_DN_De(ks, 1) - r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == 1) dda3(dirt - 1) = -r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(ks, 0) * r_DN_De(kr, 1);
                else if (ddir == -2) dda3(dirt - 1) = -r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(ks, 0) * r_DN_De(kr, 1);

                double c = -(dda3[0] * rActualKinematic.a3_tilde[0] + dda3[1] * rActualKinematic.a3_tilde[1] + dda3[2] * rActualKinematic.a3_tilde[2]
                    + S_da3(0, r) * S_da3(0, s) + S_da3(1, r) * S_da3(1, s) + S_da3(2, r) * S_da3(2, s)
                    ) * inv_l_a3_3;

                double d = 3.0 * S_a3_da3[r] * S_a3_da3[s] * inv_l_a3_5;

                array_1d<double, 3> ddn = ZeroVector(3);
                ddn[0] = dda3[0] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(0, r) - S_a3_da3_l_a3_3[r] * S_da3(0, s) + (c + d) * rActualKinematic.a3_tilde[0];
                ddn[1] = dda3[1] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(1, r) - S_a3_da3_l_a3_3[r] * S_da3(1, s) + (c + d) * rActualKinematic.a3_tilde[1];
                ddn[2] = dda3[2] * inv_l_a3 - S_a3_da3_l_a3_3[s] * S_da3(2, r) - S_a3_da3_l_a3_3[r] * S_da3(2, s) + (c + d) * rActualKinematic.a3_tilde[2];

                array_1d<double, 3> ddK_cu = ZeroVector(3);
                ddK_cu[0] = -(r_DDN_DDe(kr, 0) * S_dn(dirr, s) + r_DDN_DDe(ks, 0) * S_dn(dirs, r)
                    + H(0, 0) * ddn[0] + H(1, 0) * ddn[1] + H(2, 0) * ddn[2]);
                ddK_cu[1] = -(r_DDN_DDe(kr, 2) * S_dn(dirr, s) + r_DDN_DDe(ks, 2) * S_dn(dirs, r)
                    + H(0, 1) * ddn[0] + H(1, 1) * ddn[1] + H(2, 1) * ddn[2]);
                ddK_cu[2] = -(r_DDN_DDe(kr, 1) * S_dn(dirr, s) + r_DDN_DDe(ks, 1) * S_dn(dirs, r)
                    + H(0, 2) * ddn[0] + H(1, 2) * ddn[1] + H(2, 2) * ddn[2]);

                rSecondVariationMoment(r, s) += ddK_cu[0]*rSecondVariationMomentProduct(0);
                rSecondVariationMoment(r, s) += ddK_cu[1]*rSecondVariationMomentProduct(1);
                rSecondVariationMoment(r, s) += ddK_cu[2]*rSecondVariationMomentProduct(2);


                rSecondVariationMoment(s, r) = rSecondVariationMoment(r, s);
            }
        }
        
        //First variation of moment * first variation of base vector
        array_1d<double, 2> n_covariant_vector; 

        if (rPatch==PatchType::Master)
        {
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        Vector first_variations_moment_covariant_1 = ZeroVector(mat_size);
        Vector first_variations_moment_covariant_2 = ZeroVector(mat_size);
        Vector first_variations_moment_covariant_3 = ZeroVector(mat_size);

        for (IndexType r = 0; r < mat_size; r++)
        {
            first_variations_moment_covariant_1(r) = rFirstVariationMomentCovariant(0, r);
            first_variations_moment_covariant_2(r) = rFirstVariationMomentCovariant(1, r);
            first_variations_moment_covariant_3(r) = rFirstVariationMomentCovariant(2, r);
        }

        //Rotation * first variation stress covariant
        Matrix rotation_dNCovariant1_master = ZeroMatrix(3, mat_size); 
        Matrix rotation_dNCovariant2_master = ZeroMatrix(3, mat_size); 
        Matrix rotation_dNCovariant3_master = ZeroMatrix(3, mat_size); 

        Matrix rotation_dNCovariant1_slave = ZeroMatrix(3, mat_size); 
        Matrix rotation_dNCovariant2_slave = ZeroMatrix(3, mat_size); 
        Matrix rotation_dNCovariant3_slave = ZeroMatrix(3, mat_size); 

        for (IndexType r = 0; r < mat_size; r++)
        {
            rotation_dNCovariant1_master(0, r) = T2Master(0)*first_variations_moment_covariant_1(r);
            rotation_dNCovariant1_master(1, r) = T2Master(1)*first_variations_moment_covariant_1(r);
            rotation_dNCovariant1_master(2, r) = T2Master(2)*first_variations_moment_covariant_1(r);

            rotation_dNCovariant2_master(0, r) = T2Master(0)*first_variations_moment_covariant_2(r);
            rotation_dNCovariant2_master(1, r) = T2Master(1)*first_variations_moment_covariant_2(r);
            rotation_dNCovariant2_master(2, r) = T2Master(2)*first_variations_moment_covariant_2(r);

            rotation_dNCovariant3_master(0, r) = T2Master(0)*first_variations_moment_covariant_3(r);
            rotation_dNCovariant3_master(1, r) = T2Master(1)*first_variations_moment_covariant_3(r);
            rotation_dNCovariant3_master(2, r) = T2Master(2)*first_variations_moment_covariant_3(r);

        }

        rSecondVariationMoment += prod(trans(r_DN_Dxi), rotation_dNCovariant1_master)*n_covariant_vector(0);
        rSecondVariationMoment += prod(trans(r_DN_Deta), rotation_dNCovariant2_master)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(r_DN_Dxi), rotation_dNCovariant3_master)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(r_DN_Deta), rotation_dNCovariant3_master)*n_covariant_vector(0);

        rSecondVariationMoment += prod(trans(rotation_dNCovariant1_master), r_DN_Dxi)*n_covariant_vector(0);
        rSecondVariationMoment += prod(trans(rotation_dNCovariant2_master), r_DN_Deta)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(rotation_dNCovariant3_master), r_DN_Dxi)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(rotation_dNCovariant3_master), r_DN_Deta)*n_covariant_vector(0);

        //First variation of moment * first variation of traction
        //base_vector * first variation stress covariant
        Matrix base_vector_1_dNCovariant1_master = ZeroMatrix(3, mat_size); 
        Matrix base_vector_1_dNCovariant2_master = ZeroMatrix(3, mat_size); 
        Matrix base_vector_2_dNCovariant1_master = ZeroMatrix(3, mat_size); 
        Matrix base_vector_2_dNCovariant2_master = ZeroMatrix(3, mat_size); 

        for (IndexType r = 0; r < mat_size; r++)
        {
            base_vector_1_dNCovariant1_master(0, r) = rActualKinematic.a1[0]*first_variations_moment_covariant_1(r);
            base_vector_1_dNCovariant1_master(1, r) = rActualKinematic.a1[1]*first_variations_moment_covariant_1(r);
            base_vector_1_dNCovariant1_master(2, r) = rActualKinematic.a1[2]*first_variations_moment_covariant_1(r);

            base_vector_1_dNCovariant2_master(0, r) = rActualKinematic.a1[0]*first_variations_moment_covariant_3(r);
            base_vector_1_dNCovariant2_master(1, r) = rActualKinematic.a1[1]*first_variations_moment_covariant_3(r);
            base_vector_1_dNCovariant2_master(2, r) = rActualKinematic.a1[2]*first_variations_moment_covariant_3(r);

            base_vector_2_dNCovariant1_master(0, r) = rActualKinematic.a2[0]*first_variations_moment_covariant_3(r);
            base_vector_2_dNCovariant1_master(1, r) = rActualKinematic.a2[1]*first_variations_moment_covariant_3(r);
            base_vector_2_dNCovariant1_master(2, r) = rActualKinematic.a2[2]*first_variations_moment_covariant_3(r);

            base_vector_2_dNCovariant2_master(0, r) = rActualKinematic.a2[0]*first_variations_moment_covariant_2(r);
            base_vector_2_dNCovariant2_master(1, r) = rActualKinematic.a2[1]*first_variations_moment_covariant_2(r);
            base_vector_2_dNCovariant2_master(2, r) = rActualKinematic.a2[2]*first_variations_moment_covariant_2(r);
        }

        rSecondVariationMoment += prod(trans(rFirstVariationT2), base_vector_1_dNCovariant1_master)*n_covariant_vector(0);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), base_vector_1_dNCovariant2_master)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), base_vector_2_dNCovariant2_master)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), base_vector_2_dNCovariant1_master)*n_covariant_vector(0);

        rSecondVariationMoment += prod(trans(base_vector_1_dNCovariant1_master), rFirstVariationT2)*n_covariant_vector(0);
        rSecondVariationMoment += prod(trans(base_vector_1_dNCovariant2_master), rFirstVariationT2)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(base_vector_2_dNCovariant2_master), rFirstVariationT2)*n_covariant_vector(1);
        rSecondVariationMoment += prod(trans(base_vector_2_dNCovariant1_master), rFirstVariationT2)*n_covariant_vector(0);
    }

    void CouplingNitscheCondition::CalculateAdditionalSecondVariationMomentT2(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationMoment,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationMomentCovariant, 
        const Matrix& rFirstVariationT2,
        const std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT2,
        array_1d<double, 3>& T2Master,
        array_1d<double, 3>& T2Slave,
        array_1d<double, 3>& rSecondVariationMomentProduct,
        array_1d<double, 3>& rSecondVariationMomentProductMasterSlave,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const Matrix& r_DN_De   = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
 
        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix r_DN_Dxi = ZeroMatrix(3, mat_size);
        Matrix r_DN_Deta = ZeroMatrix(3, mat_size);

        for (IndexType r = 0; r < number_of_control_points; r++)
        {
            r_DN_Dxi(0, 3 * r) = r_DN_De(r, 0);
            r_DN_Dxi(1, 3 * r + 1) = r_DN_De(r, 0);
            r_DN_Dxi(2, 3 * r + 2) = r_DN_De(r, 0);

            r_DN_Deta(0, 3 * r) = r_DN_De(r, 1);
            r_DN_Deta(1, 3 * r + 1) = r_DN_De(r, 1);
            r_DN_Deta(2, 3 * r + 2) = r_DN_De(r, 1);
        }

        //Second variation of curvature w.r.t. dofs
        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s <= r; s++)
            {
                rSecondVariationMoment(r, s) += rSecondVariationT2[r][s][0]*rSecondVariationMomentProduct(0);
                rSecondVariationMoment(r, s) += rSecondVariationT2[r][s][1]*rSecondVariationMomentProduct(1);
                rSecondVariationMoment(r, s) += rSecondVariationT2[r][s][2]*rSecondVariationMomentProduct(2);


                rSecondVariationMoment(s, r) = rSecondVariationMoment(r, s);
            }
        }
        
        //First variation of moment * first variation of base vector
        array_1d<double, 3> moment_vector_covariant;
        array_1d<double, 2> n_covariant_vector; 

        if (rPatch==PatchType::Master)
        {
            moment_vector_covariant = prod(m_T_hat_vector_master[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_master[IntegrationPointIndex];
        }
        else
        {
            moment_vector_covariant = prod(m_T_hat_vector_slave[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
            n_covariant_vector = m_n_covariant_vector_slave[IntegrationPointIndex];
        }

        rSecondVariationMoment += prod(trans(r_DN_Dxi), rFirstVariationT2)*n_covariant_vector(0) * moment_vector_covariant(0);
        rSecondVariationMoment += prod(trans(r_DN_Deta), rFirstVariationT2)*n_covariant_vector(1) * moment_vector_covariant(1);
        rSecondVariationMoment += prod(trans(r_DN_Dxi), rFirstVariationT2)*n_covariant_vector(1) * moment_vector_covariant(2);
        rSecondVariationMoment += prod(trans(r_DN_Deta), rFirstVariationT2)*n_covariant_vector(0) * moment_vector_covariant(2);

        rSecondVariationMoment += prod(trans(rFirstVariationT2), r_DN_Dxi)*n_covariant_vector(0) * moment_vector_covariant(0);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), r_DN_Deta)*n_covariant_vector(1) * moment_vector_covariant(1);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), r_DN_Dxi)*n_covariant_vector(1) * moment_vector_covariant(2);
        rSecondVariationMoment += prod(trans(rFirstVariationT2), r_DN_Deta)*n_covariant_vector(0) * moment_vector_covariant(2);
    }

    void CouplingNitscheCondition::CalculateConjugateMomentRotation(
        IndexType IntegrationPointIndex,
        double& rMomentRef,
        Vector& rFirstVariationMomentRef,
        Matrix& rSecondVariationMomentRef,
        Vector& rThetaVariation,
        Matrix& rThetaSecondVariation,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        const bool is_master = (rPatch == PatchType::Master);
        const auto& r_geometry = GetGeometry().GetGeometryPart(is_master ? 0 : 1);
        const array_1d<double, 2>& n_cov = is_master ? m_n_covariant_vector_master[IntegrationPointIndex] : m_n_covariant_vector_slave[IntegrationPointIndex];
        const auto& r_A_con = is_master ? m_reference_contravariant_base_master[IntegrationPointIndex] : m_reference_contravariant_base_slave[IntegrationPointIndex];
        const Matrix& r_T_hat = is_master ? m_T_hat_vector_master[IntegrationPointIndex] : m_T_hat_vector_slave[IntegrationPointIndex];
        const SizeType mat_size = 3 * r_geometry.size();
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        // reference contravariant components n^g = (A^g . A^d) n_d of the unit conormal
        array_1d<double, 2> n_con;
        for (IndexType g = 0; g < 2; ++g)
            n_con[g] = inner_prod(r_A_con[g], r_A_con[0]) * n_cov[0] + inner_prod(r_A_con[g], r_A_con[1]) * n_cov[1];

        // M_ref = M^{ab} n_a n_b with M = (M^11, M^22, M^12) and its variations
        const array_1d<double, 3> M = prod(r_T_hat, rThisConstitutiveVariablesCurvature.StressVector);
        Matrix dM = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, dM, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);
        std::vector<std::vector<array_1d<double, 3>>> ddM;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, ddM, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);
        auto nn = [&](const double m11, const double m22, const double m12) {
            return m11 * n_cov[0] * n_cov[0] + m22 * n_cov[1] * n_cov[1] + 2.0 * m12 * n_cov[0] * n_cov[1]; };
        rMomentRef = nn(M[0], M[1], M[2]);
        if (rFirstVariationMomentRef.size() != mat_size) rFirstVariationMomentRef.resize(mat_size, false);
        if (rThetaVariation.size() != mat_size) rThetaVariation.resize(mat_size, false);
        if (rSecondVariationMomentRef.size1() != mat_size || rSecondVariationMomentRef.size2() != mat_size) rSecondVariationMomentRef.resize(mat_size, mat_size, false);
        if (rThetaSecondVariation.size1() != mat_size || rThetaSecondVariation.size2() != mat_size) rThetaSecondVariation.resize(mat_size, mat_size, false);

        // current contravariant base vectors a^g and unit normal a3: d(a3)_s = -(a3 . a_g,s) a^g
        const array_1d<double, 3>& a1 = rActualKinematic.a1; const array_1d<double, 3>& a2 = rActualKinematic.a2;
        const double g11 = inner_prod(a1, a1), g12 = inner_prod(a1, a2), g22 = inner_prod(a2, a2), det = g11 * g22 - g12 * g12;
        const array_1d<double, 3> acon1 = (g22 * a1 - g12 * a2) / det;
        const array_1d<double, 3> acon2 = (g11 * a2 - g12 * a1) / det;
        const array_1d<double, 3>& a3 = rActualKinematic.a3;

        for (IndexType r = 0; r < mat_size; ++r) {
            const IndexType kr = r / 3, dirr = r % 3;
            rFirstVariationMomentRef[r] = nn(dM(0, r), dM(1, r), dM(2, r));
            const double Nn_r = r_DN_De(kr, 0) * n_con[0] + r_DN_De(kr, 1) * n_con[1];
            rThetaVariation[r] = -a3[dirr] * Nn_r;   // theta_r = -a3 . (du/dn)_r
            for (IndexType s = 0; s < mat_size; ++s) {
                const IndexType ks = s / 3, dirs = s % 3;
                rSecondVariationMomentRef(r, s) = nn(ddM[r][s][0], ddM[r][s][1], ddM[r][s][2]);
                // d(theta_r)/du_s = -(d a3)_s[dirr] Nn_r = a3[dirs] (N_ks,g a^g)[dirr] Nn_r
                rThetaSecondVariation(r, s) = a3[dirs] * (r_DN_De(ks, 0) * acon1[dirr] + r_DN_De(ks, 1) * acon2[dirr]) * Nn_r;
            }
        }
    }

    // Moment terms with M_nn and omega_T2
    void CouplingNitscheCondition::AddMomentTermsMnn(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const IndexType point_number,
        const KinematicVariables& kinematic_variables_master,
        const KinematicVariables& kinematic_variables_slave,
        ConstitutiveVariables& constitutive_variables_curvature_master,
        ConstitutiveVariables& constitutive_variables_curvature_slave,
        const double integration_weight,
        const double determinant_jacobian,
        const double stabilization_rotation_parameter,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag)
    {
        const SizeType number_of_nodes_master = GetGeometry().GetGeometryPart(0).size();
        const SizeType number_of_nodes_slave = GetGeometry().GetGeometryPart(1).size();
        const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);
        const double gammaTilde = 0.5;

        Vector phi_r = ZeroVector(mat_size);
        Matrix phi_rs = ZeroMatrix(mat_size, mat_size);
        array_1d<double, 2> diff_phi;
        CalculateRotationalShapeFunctions(point_number, phi_r, phi_rs, diff_phi);

        // Normal bending moment M_nn = (M^{ab} n_b a_a) . T1 of both patches and its variations
        double moment_T2_master = 0.0, moment_T2_slave = 0.0;
        Vector first_variations_moment_master_T2, first_variations_moment_slave_T2;
        Matrix second_variations_moment_master, second_variations_moment_slave;
        CalculateMomentT2WithVariations(point_number, moment_T2_master, first_variations_moment_master_T2, second_variations_moment_master,
                                        kinematic_variables_master, constitutive_variables_curvature_master, PatchType::Master);
        CalculateMomentT2WithVariations(point_number, moment_T2_slave, first_variations_moment_slave_T2, second_variations_moment_slave,
                                        kinematic_variables_slave, constitutive_variables_curvature_slave, PatchType::Slave);

        // relative orientation of the trimming curves
        const bool opposite_direction_of_trims = inner_prod(kinematic_variables_master.t, kinematic_variables_slave.t) <= 0.0;
        const double slave_sign = opposite_direction_of_trims ? 1.0 : -1.0;

        double moment_T2 = moment_T2_master + slave_sign * moment_T2_slave;
        Vector first_variations_moment_T2 = ZeroVector(mat_size);
        for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
            first_variations_moment_T2(i) = first_variations_moment_master_T2(i);
        for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
            first_variations_moment_T2(i + 3 * number_of_nodes_master) = slave_sign * first_variations_moment_slave_T2(i);

        // second variations of M_nn times [[phi]]
        second_variations_moment_master *= diff_phi(0);
        second_variations_moment_slave *= diff_phi(0) * slave_sign;

        if (CalculateStiffnessMatrixFlag) {
            for (IndexType i = 0; i < mat_size; ++i)
            {
                for (IndexType j = 0; j < mat_size; ++j)
                {
                    rLeftHandSideMatrix(i, j) += (first_variations_moment_T2(i) * phi_r(j) + phi_r(i) * first_variations_moment_T2(j)) * integration_weight * determinant_jacobian * -gammaTilde;
                    rLeftHandSideMatrix(i, j) += moment_T2 * phi_rs(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                    // tangent of alpha [[phi]] [[phi]],r
                    rLeftHandSideMatrix(i, j) += (phi_r(i) * phi_r(j) + diff_phi(0) * phi_rs(i, j)) * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
                }
            }
            for (IndexType i = 0; i < 3 * number_of_nodes_master; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_master; j++)
                {
                    rLeftHandSideMatrix(i, j) += second_variations_moment_master(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                }
            }
            for (IndexType i = 0; i < 3 * number_of_nodes_slave; i++)
            {
                for (IndexType j = 0; j < 3 * number_of_nodes_slave; j++)
                {
                    rLeftHandSideMatrix(i + 3 * number_of_nodes_master, j + 3 * number_of_nodes_master) += second_variations_moment_slave(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                }
            }
        } 

        if (CalculateResidualVectorFlag) {
            for (IndexType i = 0; i < mat_size; ++i)
            {
                rRightHandSideVector[i] -= (diff_phi(0) * first_variations_moment_T2(i)) * integration_weight * determinant_jacobian * -gammaTilde;
                rRightHandSideVector[i] -= (moment_T2 * phi_r(i)) * integration_weight * determinant_jacobian * -gammaTilde;
                rRightHandSideVector[i] -= (diff_phi(0) * phi_r(i)) * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
            }
        }
    }

    void CouplingNitscheCondition::CalculateMomentT2WithVariations(
        IndexType IntegrationPointIndex,
        double& rMomentT2,
        Vector& rFirstVariationMomentT2,
        Matrix& rSecondVariationMomentT2,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch)
    {
        const bool is_master = (rPatch == PatchType::Master);
        const auto& r_geometry = GetGeometry().GetGeometryPart(is_master ? 0 : 1);
        const SizeType mat_size = 3 * r_geometry.size();
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const array_1d<double, 2>& n_cov = is_master ? m_n_covariant_vector_master[IntegrationPointIndex]
                                                     : m_n_covariant_vector_slave[IntegrationPointIndex];
        const Matrix& T_hat = is_master ? m_T_hat_vector_master[IntegrationPointIndex]
                                        : m_T_hat_vector_slave[IntegrationPointIndex];

        // current unit conormal and its variations
        const array_1d<double, 3> T1 = rActualKinematic.n / norm_2(rActualKinematic.n);
        Matrix dT1 = ZeroMatrix(3, mat_size);
        // rT1 must be the unit conormal, n = t x a3_tilde is not normalized
        CalculateFirstVariationT1(IntegrationPointIndex, dT1, T1, rActualKinematic, rPatch);
        std::vector<std::vector<array_1d<double, 3>>> ddT1(mat_size, std::vector<array_1d<double, 3>>(mat_size, ZeroVector(3)));
        CalculateSecondVariationT1(IntegrationPointIndex, ddT1, dT1, T1, rActualKinematic, rPatch);

        // moment M^{ab} (covariant components of the contravariant tensor) and its variations
        const array_1d<double, 3> M = prod(T_hat, rThisConstitutiveVariablesCurvature.StressVector);
        Matrix dM = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, dM, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);
        std::vector<std::vector<array_1d<double, 3>>> ddM;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, ddM, rActualKinematic, rThisConstitutiveVariablesCurvature, rPatch);

        // M_vec = Mn1 a1 + Mn2 a2 with Mn1 = M^{1b} n_b, Mn2 = M^{2b} n_b
        auto mn1 = [&](const double m11, const double m22, const double m12) { return m11 * n_cov[0] + m12 * n_cov[1]; };
        auto mn2 = [&](const double m11, const double m22, const double m12) { return m12 * n_cov[0] + m22 * n_cov[1]; };
        const double Mn1 = mn1(M[0], M[1], M[2]);
        const double Mn2 = mn2(M[0], M[1], M[2]);
        const array_1d<double, 3> M_vec = Mn1 * rActualKinematic.a1 + Mn2 * rActualKinematic.a2;

        std::vector<array_1d<double, 3>> dM_vec(mat_size);
        Vector dMn1(mat_size), dMn2(mat_size);
        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            dMn1[r] = mn1(dM(0, r), dM(1, r), dM(2, r));
            dMn2[r] = mn2(dM(0, r), dM(1, r), dM(2, r));
            dM_vec[r] = dMn1[r] * rActualKinematic.a1 + dMn2[r] * rActualKinematic.a2;
            dM_vec[r][dirr] += Mn1 * r_DN_De(kr, 0) + Mn2 * r_DN_De(kr, 1);
        }

        rMomentT2 = inner_prod(M_vec, T1);
        if (rFirstVariationMomentT2.size() != mat_size) rFirstVariationMomentT2.resize(mat_size, false);
        if (rSecondVariationMomentT2.size1() != mat_size || rSecondVariationMomentT2.size2() != mat_size)
            rSecondVariationMomentT2.resize(mat_size, mat_size, false);

        for (IndexType r = 0; r < mat_size; r++)
            rFirstVariationMomentT2[r] = inner_prod(dM_vec[r], T1) + inner_prod(M_vec, column(dT1, r));

        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            for (IndexType s = 0; s < mat_size; s++)
            {
                const IndexType ks = s / 3;
                const IndexType dirs = s % 3;
                // M_vec,rs = Mn1,rs a1 + Mn2,rs a2 + Mn1,r a1,s + Mn1,s a1,r + Mn2,r a2,s + Mn2,s a2,r
                array_1d<double, 3> ddM_vec = mn1(ddM[r][s][0], ddM[r][s][1], ddM[r][s][2]) * rActualKinematic.a1
                                            + mn2(ddM[r][s][0], ddM[r][s][1], ddM[r][s][2]) * rActualKinematic.a2;
                ddM_vec[dirs] += dMn1[r] * r_DN_De(ks, 0) + dMn2[r] * r_DN_De(ks, 1);
                ddM_vec[dirr] += dMn1[s] * r_DN_De(kr, 0) + dMn2[s] * r_DN_De(kr, 1);

                rSecondVariationMomentT2(r, s) = inner_prod(ddM_vec, T1)
                                               + inner_prod(dM_vec[r], column(dT1, s))
                                               + inner_prod(dM_vec[s], column(dT1, r))
                                               + inner_prod(M_vec, ddT1[r][s]);
            }
        }
    }

    void CouplingNitscheCondition::CalculateRotationalShapeFunctions(
        IndexType IntegrationPointIndex,
        Vector &phi_r, 
        Matrix &phi_rs, 
        array_1d<double, 2> &diff_phi)
    {
        // compute rotation (master)
        array_1d<double, 3> local_tangent_master;
        GetGeometry().GetGeometryPart(0).Calculate(LOCAL_TANGENT, local_tangent_master);

        const IntegrationMethod integration_method_master = GetGeometry().GetGeometryPart(0).GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_master = GetGeometry().GetGeometryPart(0).ShapeFunctionsLocalGradients(integration_method_master);
        const Matrix& shape_functions_gradients_master = r_shape_functions_gradients_master(IntegrationPointIndex);

        const SizeType number_of_nodes_master = GetGeometry().GetGeometryPart(0).size();

        Vector phi_r_master = ZeroVector(number_of_nodes_master * 3);
        Matrix phi_rs_master = ZeroMatrix(number_of_nodes_master * 3, number_of_nodes_master * 3);
        array_1d<double, 2> phi_master;
        array_1d<double, 3> trim_tangents_master;

        CalculateRotation(IntegrationPointIndex, shape_functions_gradients_master, phi_r_master, phi_rs_master, phi_master, trim_tangents_master, local_tangent_master, true);

        // compute rotation (slave)
        array_1d<double, 3> local_tangent_slave;
        GetGeometry().GetGeometryPart(1).Calculate(LOCAL_TANGENT, local_tangent_slave);

        const IntegrationMethod integration_method_slave = GetGeometry().GetGeometryPart(1).GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_slave = GetGeometry().GetGeometryPart(1).ShapeFunctionsLocalGradients(integration_method_slave);
        const Matrix& shape_functions_gradients_slave = r_shape_functions_gradients_slave(IntegrationPointIndex);

        const SizeType number_of_nodes_slave = GetGeometry().GetGeometryPart(1).size();

        Vector phi_r_slave = ZeroVector(number_of_nodes_slave * 3);
        Matrix phi_rs_slave = ZeroMatrix(number_of_nodes_slave * 3, number_of_nodes_slave * 3);
        array_1d<double, 2> phi_slave;
        array_1d<double, 3> trim_tangents_slave;

        CalculateRotation(IntegrationPointIndex, shape_functions_gradients_slave, phi_r_slave, phi_rs_slave, phi_slave, trim_tangents_slave, local_tangent_slave, false);

        // compute phi_r, phi_rs and diff_phi
        bool opposite_direction_of_trims = true;
        if (inner_prod(trim_tangents_master, trim_tangents_slave) > 0) // tangents have the same direction (assumption for coordinates system changes)
        {
            opposite_direction_of_trims = false;
        }

        if (opposite_direction_of_trims)
        {
            diff_phi = phi_slave + phi_master;
        }
        else
        {
            diff_phi = -(phi_slave - phi_master);
        }
        
        for (IndexType i = 0; i < phi_r_master.size(); i++)
        {
            phi_r(i) = phi_r_master(i);
        }

        SizeType index = phi_r_master.size();
        for (IndexType i = 0; i < phi_r_slave.size(); i++)
        {
            if (opposite_direction_of_trims)
            {
                phi_r(i + index) = phi_r_slave(i);
            }
            else
            {
                phi_r(i + index) = -phi_r_slave(i);
            }
        }

        for (IndexType i = 0; i < phi_rs_master.size1(); i++)
        {
            for (IndexType j = 0; j < phi_rs_master.size2(); j++)
            {
                phi_rs(i, j) = phi_rs_master(i, j);
            }
        }

        SizeType index_1 = phi_rs_master.size1();
        SizeType index_2 = phi_rs_master.size2();
        for (IndexType i = 0; i < phi_rs_slave.size1(); i++)
        {
            for (IndexType j = 0; j < phi_rs_slave.size2(); j++)
            {
                if (opposite_direction_of_trims)
                    phi_rs(i + index_1, j + index_2) = phi_rs_slave(i, j);
                else
                    phi_rs(i + index_1, j + index_2) = -phi_rs_slave(i, j);
            }
        }
    } 

    void CouplingNitscheCondition::CalculateRotation(
        IndexType IntegrationPointIndex,
        const Matrix &rShapeFunctionGradientValues,
        Vector &phi_r,
        Matrix &phi_rs,
        array_1d<double, 2> &phi,
        array_1d<double, 3> &trim_tangent,
        const Vector &local_tangent,
        const bool master)
    {
        KRATOS_TRY

        const SizeType number_of_points = rShapeFunctionGradientValues.size1();
        
        // compute the initialize base vectors of master or slave 
        Vector g10 = ZeroVector(3);
        Vector g20 = ZeroVector(3);
        Vector g30 = ZeroVector(3);
        if (master)
        {
            for (SizeType i = 0; i < GetGeometry().GetGeometryPart(0).size(); ++i){
                g10[0] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 0);
                g10[1] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 0);
                g10[2] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 0);

                g20[0] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 1);
                g20[1] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 1);
                g20[2] += (GetGeometry().GetGeometryPart(0).GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 1);

                MathUtils<double>::CrossProduct(g30, g10, g20);
                g30 = g30 / norm_2(g30);
            }
        }
        else
        {
            for (SizeType i = 0; i < GetGeometry().GetGeometryPart(1).size(); ++i){
                g10[0] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 0);
                g10[1] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 0);
                g10[2] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 0);

                g20[0] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 1);
                g20[1] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 1);
                g20[2] += (GetGeometry().GetGeometryPart(1).GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 1);

                MathUtils<double>::CrossProduct(g30, g10, g20);
                g30 = g30 / norm_2(g30);
            }
        }

        // compute the actual base vectors of master or slave
        array_1d<double, 3> g1, g2, g3;
        Matrix J;

        if (master)
        {
            GetGeometry().GetGeometryPart(0).Jacobian(J, IntegrationPointIndex);
        }
        else 
        {
            GetGeometry().GetGeometryPart(1).Jacobian(J, IntegrationPointIndex);
        }

        g1 = column(J, 0);
        g2 = column(J, 1);

        MathUtils<double>::CrossProduct(g3, g1, g2);
        g3 = g3 / norm_2(g3);

        // compute the tangent (T2) and the normal (T1) to the boundary vector
        array_1d<double, 3> T1, T2;
        T2 = local_tangent[0] * g10 + local_tangent[1] * g20;
        trim_tangent = T2;
        MathUtils<double>::CrossProduct(T1, T2, g30);
        T2 = T2 / norm_2(T2);
        T1 = T1 / norm_2(T1);

        // compute the a3 displacement
        array_1d<double, 3> w = g3 - g30;
        array_1d<double, 3> sinus_omega_vector;
        MathUtils<double>::CrossProduct(sinus_omega_vector, g30, w);

        array_1d<double, 2> sinus_omega;
        sinus_omega(0) = inner_prod(sinus_omega_vector, T2);
        sinus_omega(1) = inner_prod(sinus_omega_vector, T1);

        array_1d<double, 3> omega;
        if (sinus_omega(0) > 1.0)
            sinus_omega(0) = 0.999999;
        if (sinus_omega(1) > 1.0)
            sinus_omega(1) = 0.999999;
        omega(0) = asin(sinus_omega(0));
        omega(1) = asin(sinus_omega(1));

        phi(0) = omega(0);
        phi(1) = omega(1);

        // compute variation of the a3 
        array_1d<double, 3> t3 = g3;
        array_1d<double, 3> tilde_t3; 
        MathUtils<double>::CrossProduct(tilde_t3, g1, g2);
        double length_t3 = norm_2(tilde_t3);

        std::vector<array_1d<double, 3>> t3_r(number_of_points * 3);
        std::vector<array_1d<double, 3>> tilde_3_r(number_of_points * 3);
        Vector line_t3_r = ZeroVector(number_of_points * 3);
        std::vector<array_1d<double, 3>> sinus_omega_r(number_of_points * 3);

        for (IndexType n = 0; n < number_of_points; n++)
        {
            for (IndexType i = 0; i < 3; i++)
            {
                int nb_dof = n * 3 + i;

                //variations of the basis vectors
                array_1d<double, 3> a1_r = ZeroVector(3);
                array_1d<double, 3> a2_r = ZeroVector(3);

                a1_r(i) = rShapeFunctionGradientValues(n, 0);
                a2_r(i) = rShapeFunctionGradientValues(n, 1);
                
                array_1d<double, 3> a1_r__g2, g1__a2_r = ZeroVector(3);
                MathUtils<double>::CrossProduct(a1_r__g2, a1_r, g2);
                MathUtils<double>::CrossProduct(g1__a2_r, g1, a2_r);

                //variation of the non normalized local vector
                tilde_3_r[nb_dof] = a1_r__g2 + g1__a2_r;
                line_t3_r[nb_dof] = inner_prod(t3, tilde_3_r[nb_dof]);
                t3_r[nb_dof] = tilde_3_r[nb_dof] / length_t3 - line_t3_r[nb_dof] * t3 / length_t3;

                MathUtils<double>::CrossProduct(sinus_omega_r[nb_dof], g30, t3_r[nb_dof]);
                double s_r = inner_prod(sinus_omega_r[nb_dof], T2);
                phi_r(nb_dof) = 1.0 / sqrt(1.0 - pow(sinus_omega(0), 2))*s_r;
            }
        }

        for (IndexType n = 0; n < number_of_points; n++)
        {
            for (IndexType i = 0; i < 3; i++)
            {
                int nb_dof_n = n * 3 + i;
                
                //variations of the basis vectors
                array_1d<double, 3> a1_r_n = ZeroVector(3);
                array_1d<double, 3> a2_r_n = ZeroVector(3);

                a1_r_n(i) = rShapeFunctionGradientValues(n, 0);
                a2_r_n(i) = rShapeFunctionGradientValues(n, 1);

                for (IndexType m = 0; m < number_of_points; m++)
                {
                    for (IndexType j = 0; j < 3; j++)
                    {
                        int nb_dof_m = m * 3 + j;

                        //variations of the basis vectors
                        array_1d<double, 3> a1_r_m = ZeroVector(3);
                        array_1d<double, 3> a2_r_m = ZeroVector(3);

                        a1_r_m(j) = rShapeFunctionGradientValues(m, 0);
                        a2_r_m(j) = rShapeFunctionGradientValues(m, 1);

                        //variation of the non normalized local vector
                        array_1d<double, 3> a1_r_n__a2_r_m, a1_r_m__a2_r_n = ZeroVector(3);
                        MathUtils<double>::CrossProduct(a1_r_n__a2_r_m, a1_r_n, a2_r_m);
                        MathUtils<double>::CrossProduct(a1_r_m__a2_r_n, a1_r_m, a2_r_n);

                        array_1d<double, 3> tilde_t3_rs = a1_r_n__a2_r_m + a1_r_m__a2_r_n;
                        double line_t3_rs = inner_prod(t3_r[nb_dof_m], tilde_3_r[nb_dof_n]) + inner_prod(t3, tilde_t3_rs);

                        array_1d<double, 3> t3_rs = (tilde_t3_rs*length_t3 - line_t3_r[nb_dof_m] * tilde_3_r[nb_dof_n]) / pow(length_t3, 2)
                            - line_t3_rs * t3 / length_t3 - line_t3_r[nb_dof_n] * (t3_r[nb_dof_m] * length_t3 - line_t3_r[nb_dof_m] * t3) / pow(length_t3, 2);

                        array_1d<double, 3> sinus_omega_rs = ZeroVector(3);
                        MathUtils<double>::CrossProduct(sinus_omega_rs, g30, t3_rs);

                        double s_m = inner_prod(sinus_omega_r[nb_dof_m], T2);
                        double s_n = inner_prod(sinus_omega_r[nb_dof_n], T2);
                        double s_mn = inner_prod(sinus_omega_rs, T2);
                        phi_rs(n * 3 + i, m * 3 + j) = s_mn / sqrt(1.0 - pow(sinus_omega(0), 2))
                            + s_m * s_n * sinus_omega(0) / pow(1.0 - pow(sinus_omega(0), 2), 1.5);
                    }
                }
            }
        }
        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::CalculateHessian(
        Matrix& Hessian,
        const Matrix& rDDN_DDe,
        const ConfigurationType& rConfiguration,
        const PatchType& rPatch) const
    {
        IndexType GeometryPart = (rPatch==PatchType::Master) ? 0 : 1;
        const auto& r_geometry = GetGeometry().GetGeometryPart(GeometryPart);

        const SizeType number_of_points = r_geometry.size();
        const SizeType working_space_dimension = r_geometry.WorkingSpaceDimension();
        Hessian.resize(working_space_dimension, working_space_dimension);
        Hessian = ZeroMatrix(working_space_dimension, working_space_dimension);
        array_1d<double, 3> coords;

        for (IndexType k = 0; k < number_of_points; k++)
        {
            if (rConfiguration==ConfigurationType::Current)
            {
                coords = r_geometry[k].Coordinates();
            }
            else if (rConfiguration==ConfigurationType::Reference)
            {
                coords[0] = r_geometry[k].X0();
                coords[1] = r_geometry[k].Y0();
                coords[2] = r_geometry[k].Z0();
            }

            Hessian(0, 0) += rDDN_DDe(k, 0)*coords[0];
            Hessian(0, 1) += rDDN_DDe(k, 2)*coords[0];
            Hessian(0, 2) += rDDN_DDe(k, 1)*coords[0];

            Hessian(1, 0) += rDDN_DDe(k, 0)*coords[1];
            Hessian(1, 1) += rDDN_DDe(k, 2)*coords[1];
            Hessian(1, 2) += rDDN_DDe(k, 1)*coords[1];

            Hessian(2, 0) += rDDN_DDe(k, 0)*coords[2];
            Hessian(2, 1) += rDDN_DDe(k, 2)*coords[2];
            Hessian(2, 2) += rDDN_DDe(k, 1)*coords[2];
        }
    } 

    void CouplingNitscheCondition::GetValuesVector(
        Vector& rValues,
        int Step) const
    {
        const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

        const SizeType number_of_control_points_master = r_geometry_master.size();
        const SizeType number_of_control_points_slave = r_geometry_slave.size();
        const SizeType mat_size = (number_of_control_points_master + number_of_control_points_slave) * 3;

        if (rValues.size() != mat_size)
            rValues.resize(mat_size, false);

        for (IndexType i = 0; i < number_of_control_points_master; ++i)
        {
            const array_1d<double, 3 >& displacement = r_geometry_master[i].FastGetSolutionStepValue(DISPLACEMENT, Step);
            IndexType index = i * 3;

            rValues[index] = displacement[0];
            rValues[index + 1] = displacement[1];
            rValues[index + 2] = displacement[2];
        }

        for (IndexType i = 0; i < number_of_control_points_slave; ++i)
        {
            const array_1d<double, 3 >& displacement = r_geometry_slave[i].FastGetSolutionStepValue(DISPLACEMENT, Step);
            IndexType index = 3 * (i + number_of_control_points_master) ;

            rValues[index] = displacement[0];
            rValues[index + 1] = displacement[1];
            rValues[index + 2] = displacement[2];
        }
    }

    void CouplingNitscheCondition::GetOwnEquationIdVector(
        EquationIdVectorType& rResult) const
    {
        KRATOS_TRY;

        const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

        const SizeType number_of_nodes_master = r_geometry_master.size();
        const SizeType number_of_nodes_slave = r_geometry_slave.size();

        if (rResult.size() != 3 * (number_of_nodes_master + number_of_nodes_slave))
            rResult.resize(3 * (number_of_nodes_master + number_of_nodes_slave), false);

        for (IndexType i = 0; i < number_of_nodes_master; ++i) {
            const IndexType index = i * 3;
            const auto& r_node = r_geometry_master[i];
            rResult[index]     = r_node.GetDof(DISPLACEMENT_X).EquationId();
            rResult[index + 1] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
            rResult[index + 2] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
        }

        for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
            const IndexType index = 3 * (i + number_of_nodes_master);
            const auto& r_node = r_geometry_slave[i];
            rResult[index]     = r_node.GetDof(DISPLACEMENT_X).EquationId();
            rResult[index + 1] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
            rResult[index + 2] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
        }

        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::GetOwnDofList(
        DofsVectorType& rElementalDofList) const
    {
        KRATOS_TRY;

        const auto r_geometry_master = GetGeometry().GetGeometryPart(0);
        const auto r_geometry_slave = GetGeometry().GetGeometryPart(1);

        const SizeType number_of_nodes_master = r_geometry_master.size();
        const SizeType number_of_nodes_slave = r_geometry_slave.size();

        rElementalDofList.resize(0);
        rElementalDofList.reserve(3 * (number_of_nodes_master + number_of_nodes_slave));

        for (IndexType i = 0; i < number_of_nodes_master; ++i) {
            const auto& r_node = r_geometry_master.GetPoint(i);
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        }

        for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
            const auto& r_node = r_geometry_slave.GetPoint(i);
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        }

        KRATOS_CATCH("")
    }

    // DOFs at a corner: own master, own slave, neighbour master, neighbour slave (same order as in CalculateAll)
    void CouplingNitscheCondition::EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const
    {
        KRATOS_TRY;

        GetOwnEquationIdVector(rResult);

        if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0) {
            const auto* p_neighbour = dynamic_cast<const CouplingNitscheCondition*>(
                &GetValue(NEIGHBOUR_CONDITIONS)[0]);
            KRATOS_ERROR_IF(p_neighbour == nullptr)
                << "CouplingNitscheCondition " << Id()
                << ": NEIGHBOUR_CONDITIONS[0] is not a CouplingNitscheCondition." << std::endl;

            EquationIdVectorType neighbour_result;
            p_neighbour->GetOwnEquationIdVector(neighbour_result);   // avoids recursion

            const SizeType own_size = rResult.size();
            rResult.resize(own_size + neighbour_result.size(), true);
            for (SizeType i = 0; i < neighbour_result.size(); ++i)
                rResult[own_size + i] = neighbour_result[i];
        }

        KRATOS_CATCH("")
    }

    void CouplingNitscheCondition::GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const
    {
        KRATOS_TRY;

        GetOwnDofList(rElementalDofList);

        if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0) {
            const auto* p_neighbour = dynamic_cast<const CouplingNitscheCondition*>(
                &GetValue(NEIGHBOUR_CONDITIONS)[0]);
            KRATOS_ERROR_IF(p_neighbour == nullptr)
                << "CouplingNitscheCondition " << Id()
                << ": NEIGHBOUR_CONDITIONS[0] is not a CouplingNitscheCondition." << std::endl;

            DofsVectorType neighbour_dofs;
            p_neighbour->GetOwnDofList(neighbour_dofs);   // avoids recursion

            rElementalDofList.insert(rElementalDofList.end(), neighbour_dofs.begin(), neighbour_dofs.end());
        }

        KRATOS_CATCH("")
    }
} // Namespace Kratos



