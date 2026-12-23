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
#include "custom_conditions/support_nitsche_condition.h"

// Project includes

namespace Kratos
{
    ///@name Initialize Functions
    ///@{
    void SupportNitscheCondition::CalculateKinematics(
        IndexType IntegrationPointIndex,
        KinematicVariables& rKinematicVariables,
        const Matrix& rShapeFunctionGradientValues,
        const ConfigurationType& rConfiguration
    )
    {
        const auto& r_geometry = GetGeometry();

        const SizeType dimension = r_geometry.WorkingSpaceDimension();
        const SizeType number_of_nodes = r_geometry.size();
        Vector g1 = ZeroVector(dimension);
        Vector g2 = ZeroVector(dimension);

        Vector current_displacement = ZeroVector(dimension*number_of_nodes);

        if (rConfiguration==ConfigurationType::Current) GetValuesVector(current_displacement);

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

        MathUtils<double>::CrossProduct(rKinematicVariables.a3_tilde, rKinematicVariables.a1, rKinematicVariables.a2);

        rKinematicVariables.dA = norm_2(rKinematicVariables.a3_tilde);

        noalias(rKinematicVariables.a3) = rKinematicVariables.a3_tilde / rKinematicVariables.dA;

        rKinematicVariables.a_ab_covariant[0] = pow(rKinematicVariables.a1[0], 2) + pow(rKinematicVariables.a1[1], 2) + pow(rKinematicVariables.a1[2], 2);
        rKinematicVariables.a_ab_covariant[1] = pow(rKinematicVariables.a2[0], 2) + pow(rKinematicVariables.a2[1], 2) + pow(rKinematicVariables.a2[2], 2);
        rKinematicVariables.a_ab_covariant[2] = rKinematicVariables.a1[0] * rKinematicVariables.a2[0] + rKinematicVariables.a1[1] * rKinematicVariables.a2[1] + rKinematicVariables.a1[2] * rKinematicVariables.a2[2];

        array_1d<double, 3> local_tangent;
        GetGeometry().Calculate(LOCAL_TANGENT, local_tangent);

        rKinematicVariables.t = local_tangent[0]*g1 + local_tangent[1]*g2;
        MathUtils<double>::CrossProduct(rKinematicVariables.n, rKinematicVariables.t/norm_2(rKinematicVariables.t), rKinematicVariables.a3);

        // n_a of the unit conormal
        rKinematicVariables.n_covariant[0] = rKinematicVariables.a1[0]*rKinematicVariables.n[0]/norm_2(rKinematicVariables.n) + rKinematicVariables.a1[1]*rKinematicVariables.n[1]/norm_2(rKinematicVariables.n) + rKinematicVariables.a1[2]*rKinematicVariables.n[2]/norm_2(rKinematicVariables.n);
        rKinematicVariables.n_covariant[1] = rKinematicVariables.a2[0]*rKinematicVariables.n[0]/norm_2(rKinematicVariables.n) + rKinematicVariables.a2[1]*rKinematicVariables.n[1]/norm_2(rKinematicVariables.n) + rKinematicVariables.a2[2]*rKinematicVariables.n[2]/norm_2(rKinematicVariables.n);

        // t^a and t_a of the unit tangent
        const double t_physical_norm = norm_2(rKinematicVariables.t);
        rKinematicVariables.t_contravariant[0] = local_tangent[0] / t_physical_norm;
        rKinematicVariables.t_contravariant[1] = local_tangent[1] / t_physical_norm;
        rKinematicVariables.t_covariant[0] = (rKinematicVariables.a_ab_covariant[0] * local_tangent[0] + rKinematicVariables.a_ab_covariant[2] * local_tangent[1]) / t_physical_norm;
        rKinematicVariables.t_covariant[1] = (rKinematicVariables.a_ab_covariant[2] * local_tangent[0] + rKinematicVariables.a_ab_covariant[1] * local_tangent[1]) / t_physical_norm;

        // curvature b_ab = a_a,b . a3
        {
            Matrix H = ZeroMatrix(3, 3);
            CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex),
                              rConfiguration == ConfigurationType::Reference);
            rKinematicVariables.b_ab_covariant[0] = H(0, 0) * rKinematicVariables.a3[0] + H(1, 0) * rKinematicVariables.a3[1] + H(2, 0) * rKinematicVariables.a3[2];
            rKinematicVariables.b_ab_covariant[1] = H(0, 1) * rKinematicVariables.a3[0] + H(1, 1) * rKinematicVariables.a3[1] + H(2, 1) * rKinematicVariables.a3[2];
            rKinematicVariables.b_ab_covariant[2] = H(0, 2) * rKinematicVariables.a3[0] + H(1, 2) * rKinematicVariables.a3[1] + H(2, 2) * rKinematicVariables.a3[2];
        }
    }

    void SupportNitscheCondition::CalculateReferenceQuantities(
        IndexType IntegrationPointIndex,
        KinematicVariables& rReferenceKinematic,
        const Matrix& rShapeFunctionGradientValues)
    {
        const SizeType number_of_integration_points = GetGeometry().IntegrationPointsNumber();
        if (m_T_hat_vector.size() != number_of_integration_points)
        {
            m_A_ab_covariant_vector.resize(number_of_integration_points);
            m_B_ab_covariant_vector.resize(number_of_integration_points);
            m_dA_vector.resize(number_of_integration_points);
            m_T_vector.resize(number_of_integration_points);
            m_T_hat_vector.resize(number_of_integration_points);
            m_reference_contravariant_base.resize(number_of_integration_points);
            m_n_covariant_vector.resize(number_of_integration_points);
            m_t_covariant_vector.resize(number_of_integration_points);
            m_t_contravariant_vector.resize(number_of_integration_points);
        }

        CalculateKinematics(IntegrationPointIndex, rReferenceKinematic, rShapeFunctionGradientValues, ConfigurationType::Reference);

        m_A_ab_covariant_vector[IntegrationPointIndex] = rReferenceKinematic.a_ab_covariant;
        m_B_ab_covariant_vector[IntegrationPointIndex] = rReferenceKinematic.b_ab_covariant;
        m_dA_vector[IntegrationPointIndex] = rReferenceKinematic.dA;
        m_n_covariant_vector[IntegrationPointIndex] = rReferenceKinematic.n_covariant;
        m_t_covariant_vector[IntegrationPointIndex] = rReferenceKinematic.t_covariant;
        m_t_contravariant_vector[IntegrationPointIndex] = rReferenceKinematic.t_contravariant;

        CalculateTransformation(rReferenceKinematic, m_T_vector[IntegrationPointIndex], m_T_hat_vector[IntegrationPointIndex],
                                m_reference_contravariant_base[IntegrationPointIndex]);
    }

    void SupportNitscheCondition::CalculateDerivativesTangentNormal(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rDerivativeTangent,
        array_1d<double, 2>& rDerivativeNormal,
        const KinematicVariables& rReferenceKinematic
    )
    {
        const auto& r_geometry = GetGeometry();
        const SizeType number_of_control_points = r_geometry.size();

        // local tangent ds^a/dtau and its derivative (tau: parameter of the trimming curve)
        array_1d<double, 3> local_tangent = ZeroVector(3);
        GetGeometry().Calculate(LOCAL_TANGENT, local_tangent);

        array_1d<double, 3> derivative_local_tangent = ZeroVector(3);
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry.IntegrationPoints();
        derivative_local_tangent[0] = integration_points[IntegrationPointIndex][0];
        GetGeometry().Calculate(DERIVATIVE_LOCAL_TANGENT, derivative_local_tangent);

        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);
        for (SizeType i = 0; i < number_of_control_points; ++i)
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

        // derivative of the physical tangent t = s^a a_a along the curve
        array_1d<double,3> dt_dtau = derivative_local_tangent[0]*rReferenceKinematic.a1 + derivative_local_tangent[1]*rReferenceKinematic.a2
            + local_tangent[0]*local_tangent[0]*A1_1
            + 2.0*local_tangent[0]*local_tangent[1]*A1_2
            + local_tangent[1]*local_tangent[1]*A2_2;

        // unit tangent and its derivative
        array_1d<double,3> y_tau = rReferenceKinematic.t;
        array_1d<double,3> y_tautau = dt_dtau;

        double y_tau_norm = norm_2(y_tau);
        array_1d<double,3> t_hat = y_tau / y_tau_norm;

        double t_dot_ytt = inner_prod(t_hat, y_tautau);
        array_1d<double,3> t_tau = (y_tautau - t_dot_ytt * t_hat) / y_tau_norm;

        // derivative of a3_tilde = a1 x a2 along the curve
        array_1d<double,3> da1_dtau = local_tangent[0]*A1_1 + local_tangent[1]*A1_2;
        array_1d<double,3> da2_dtau = local_tangent[0]*A1_2 + local_tangent[1]*A2_2;
        array_1d<double,3> da3_tilde_dtau_1, da3_tilde_dtau_2;
        MathUtils<double>::CrossProduct(da3_tilde_dtau_1, da1_dtau, rReferenceKinematic.a2);
        MathUtils<double>::CrossProduct(da3_tilde_dtau_2, rReferenceKinematic.a1, da2_dtau);
        array_1d<double,3> da3_tilde_dtau = da3_tilde_dtau_1 + da3_tilde_dtau_2;

        double a3_dot_da3_tilde_dtau = inner_prod(rReferenceKinematic.a3, da3_tilde_dtau);
        array_1d<double,3> a3_tau = (da3_tilde_dtau - a3_dot_da3_tilde_dtau * rReferenceKinematic.a3) / norm_2(rReferenceKinematic.a3_tilde);

        // derivatives with respect to the arc length
        array_1d<double,3> dt_arclen = t_tau / y_tau_norm;
        array_1d<double,3> da3_arclen = a3_tau / y_tau_norm;
        array_1d<double,3> dn_arclen = ZeroVector(3);
        array_1d<double,3> term1, term2;
        MathUtils<double>::CrossProduct(term1, dt_arclen, rReferenceKinematic.a3);
        MathUtils<double>::CrossProduct(term2, t_hat, da3_arclen);
        dn_arclen = term1 + term2;

        // covariant components
        rDerivativeTangent[0] = inner_prod(dt_arclen, rReferenceKinematic.a1); // (t_1),t
        rDerivativeTangent[1] = inner_prod(dt_arclen, rReferenceKinematic.a2); // (t_2),t
        rDerivativeNormal[0] = inner_prod(dn_arclen, rReferenceKinematic.a1); // (n_1),t
        rDerivativeNormal[1] = inner_prod(dn_arclen, rReferenceKinematic.a2); // (n_2),t
    }

    void SupportNitscheCondition::CalculateFirstVariationT1(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,
        const KinematicVariables& rKinematicVariables)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> local_tangent;
        GetGeometry().Calculate(LOCAL_TANGENT, local_tangent);

        // T1 = n_tilde / |n_tilde| with n_tilde = t x a3_tilde
        array_1d<double, 3> n_tilde_cross;
        MathUtils<double>::CrossProduct(n_tilde_cross, rKinematicVariables.t, rKinematicVariables.a3_tilde);
        double line_tangent = norm_2(n_tilde_cross);
        array_1d<double, 3> tangent = rT1;

        for (IndexType r = 0; r < mat_size; r++)
        {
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

    void SupportNitscheCondition::CalculateSecondVariationT1(
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT1,
        const Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,
        const KinematicVariables& rKinematicVariables)
    {
        const auto& r_geometry = GetGeometry();

        const Matrix& r_DN_De   = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> local_tangent;
        GetGeometry().Calculate(LOCAL_TANGENT, local_tangent);

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        std::vector<array_1d<double,3>> first_variation_tangent_tilde(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent_tilde_t2(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent_tilde_t3(mat_size);
        std::vector<array_1d<double,3>> first_variation_tangent(mat_size);
        std::vector<double> line_first_variation_tangent(mat_size);

        // T1 = n_tilde / |n_tilde| with n_tilde = t x a3_tilde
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
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            for (IndexType s = 0; s < mat_size; s++)
            {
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

    // T: curvilinear strains [E_11, E_22, E_12] to local cartesian strains [E_11, E_22, 2*E_12]
    void SupportNitscheCondition::CalculateTransformation(
        const KinematicVariables& rKinematicVariables,
        Matrix& rT, Matrix& rT_hat, array_1d<array_1d<double, 3>,2>& rReferenceContraVariantBase
    )
    {
        double inv_det_g_ab = 1.0 /
            (rKinematicVariables.a_ab_covariant[0] * rKinematicVariables.a_ab_covariant[1]
                - rKinematicVariables.a_ab_covariant[2] * rKinematicVariables.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rKinematicVariables.a_ab_covariant[2];

        array_1d<double, 3> a_contravariant_1 = rKinematicVariables.a1*a_ab_contravariant[0] + rKinematicVariables.a2*a_ab_contravariant[2];
        array_1d<double, 3> a_contravariant_2 = rKinematicVariables.a1*a_ab_contravariant[2] + rKinematicVariables.a2*a_ab_contravariant[1];

        rReferenceContraVariantBase[0] = a_contravariant_1;
        rReferenceContraVariantBase[1] = a_contravariant_2;

        double l_a1 = norm_2(rKinematicVariables.a1);
        array_1d<double, 3> e1 = rKinematicVariables.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        // G_ij = e_i . a^j
        Matrix G = ZeroMatrix(2, 2);
        G(0, 0) = inner_prod(e1, a_contravariant_1);
        G(0, 1) = inner_prod(e1, a_contravariant_2);
        G(1, 0) = inner_prod(e2, a_contravariant_1);
        G(1, 1) = inner_prod(e2, a_contravariant_2);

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

        // T_hat: stresses from the local cartesian to the covariant basis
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

    void SupportNitscheCondition::CalculateVariationTransformation(
        IndexType IntegrationPointIndex,
        const KinematicVariables& rKinematicVariables,
        array_1d<Matrix, 2>& rT, array_1d<Matrix, 2>& rT_hat
    )
    {
        // reference configuration

        double inv_det_g_ab = 1.0 /
            (rKinematicVariables.a_ab_covariant[0] * rKinematicVariables.a_ab_covariant[1]
                - rKinematicVariables.a_ab_covariant[2] * rKinematicVariables.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rKinematicVariables.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rKinematicVariables.a_ab_covariant[2];

        array_1d<double, 3> a_contravariant_1 = rKinematicVariables.a1*a_ab_contravariant[0] + rKinematicVariables.a2*a_ab_contravariant[2];
        array_1d<double, 3> a_contravariant_2 = rKinematicVariables.a1*a_ab_contravariant[2] + rKinematicVariables.a2*a_ab_contravariant[1];

        double l_a1 = norm_2(rKinematicVariables.a1);
        array_1d<double, 3> e1 = rKinematicVariables.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        // G_ij = e_i . a^j
        Matrix G = ZeroMatrix(2, 2);
        G(0, 0) = inner_prod(e1, a_contravariant_1);
        G(0, 1) = inner_prod(e1, a_contravariant_2);
        G(1, 0) = inner_prod(e2, a_contravariant_1);
        G(1, 1) = inner_prod(e2, a_contravariant_2);

        const auto& r_geometry = GetGeometry();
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

        // parametric derivatives of G_ij = e_i . a^j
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

        // T_hat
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

        // T_hat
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

    void SupportNitscheCondition::CalculateVariationCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rCurvatureCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationCurvatureCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationCurvatureCurvilinear,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        rCurvatureCurvilinear = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector[IntegrationPointIndex];

        Matrix da3 = ZeroMatrix(3, 3);
        Matrix dn = ZeroMatrix(3, 3);
        Matrix b = ZeroMatrix(3, mat_size);

        double inv_dA = 1 / rActualKinematic.dA;
        double inv_dA3 = 1 / std::pow(rActualKinematic.dA, 3);

        Matrix H = ZeroMatrix(3, 3);
        CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex));

        for (IndexType i = 0; i < number_of_control_points; i++)
        {
            IndexType index = 3 * i;
            da3(0, 0) = 0;
            da3(0, 1) = -r_DN_De(i, 0) * rActualKinematic.a2[2] + r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(0, 2) = r_DN_De(i, 0) * rActualKinematic.a2[1] - r_DN_De(i, 1) * rActualKinematic.a1[1];

            da3(1, 0) = r_DN_De(i, 0) * rActualKinematic.a2[2] - r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(1, 1) = 0;
            da3(1, 2) = -r_DN_De(i, 0) * rActualKinematic.a2[0] + r_DN_De(i, 1) * rActualKinematic.a1[0];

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

            // [K11, K22, K12] in curvilinear components
            rFirstVariationCurvatureCurvilinear[index][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[0] + H(0, 0) * dn(0, 0) + H(1, 0) * dn(0, 1) + H(2, 0) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[1] + H(0, 0) * dn(1, 0) + H(1, 0) * dn(1, 1) + H(2, 0) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][0] = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[2] + H(0, 0) * dn(2, 0) + H(1, 0) * dn(2, 1) + H(2, 0) * dn(2, 2));

            rFirstVariationCurvatureCurvilinear[index][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[0] + H(0, 1) * dn(0, 0) + H(1, 1) * dn(0, 1) + H(2, 1) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[1] + H(0, 1) * dn(1, 0) + H(1, 1) * dn(1, 1) + H(2, 1) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][1] = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[2] + H(0, 1) * dn(2, 0) + H(1, 1) * dn(2, 1) + H(2, 1) * dn(2, 2));

            rFirstVariationCurvatureCurvilinear[index][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[0] + H(0, 2) * dn(0, 0) + H(1, 2) * dn(0, 1) + H(2, 2) * dn(0, 2));
            rFirstVariationCurvatureCurvilinear[index + 1][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[1] + H(0, 2) * dn(1, 0) + H(1, 2) * dn(1, 1) + H(2, 2) * dn(1, 2));
            rFirstVariationCurvatureCurvilinear[index + 2][2] = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[2] + H(0, 2) * dn(2, 0) + H(1, 2) * dn(2, 1) + H(2, 2) * dn(2, 2));
        }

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

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> S_dg_1 = ZeroVector(3);
            array_1d<double, 3> S_dg_2 = ZeroVector(3);
            S_dg_1(dirr) = r_DN_De(kr, 0);
            S_dg_2(dirr) = r_DN_De(kr, 1);

            S_da3(0, r) = S_dg_1(1) * rActualKinematic.a2(2) - S_dg_1(2) * rActualKinematic.a2(1) + rActualKinematic.a1(1) * S_dg_2(2) - rActualKinematic.a1(2) * S_dg_2(1);
            S_da3(1, r) = S_dg_1(2) * rActualKinematic.a2(0) - S_dg_1(0) * rActualKinematic.a2(2) + rActualKinematic.a1(2) * S_dg_2(0) - rActualKinematic.a1(0) * S_dg_2(2);
            S_da3(2, r) = S_dg_1(0) * rActualKinematic.a2(1) - S_dg_1(1) * rActualKinematic.a2(0) + rActualKinematic.a1(0) * S_dg_2(1) - rActualKinematic.a1(1) * S_dg_2(0);

            S_a3_da3[r] = rActualKinematic.a3_tilde[0] * S_da3(0, r) + rActualKinematic.a3_tilde[1] * S_da3(1, r) + rActualKinematic.a3_tilde[2] * S_da3(2, r);
            S_a3_da3_l_a3_3[r] = S_a3_da3[r] * inv_l_a3_3;

            S_dn(0, r) = S_da3(0, r) * inv_l_a3 - rActualKinematic.a3_tilde[0] * S_a3_da3_l_a3_3[r];
            S_dn(1, r) = S_da3(1, r) * inv_l_a3 - rActualKinematic.a3_tilde[1] * S_a3_da3_l_a3_3[r];
            S_dn(2, r) = S_da3(2, r) * inv_l_a3 - rActualKinematic.a3_tilde[2] * S_a3_da3_l_a3_3[r];
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            for (IndexType s = 0; s <= r; s++)
            {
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

    void SupportNitscheCondition::CalculateVariationDerivativeCurvature(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>, 2>& rDerivativeCurvatureCurvilinear,
        array_1d<std::vector<array_1d<double, 3>>, 2>& rFirstVariationDerivativeCurvatureCurvilinear,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>, 2>& rSecondVariationDerivativeCurvatureCurvilinear,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());
        const Matrix& r_DDDN_DDDe = r_geometry.ShapeFunctionDerivatives(3, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

        Vector current_displacement = ZeroVector(mat_size);
        GetValuesVector(current_displacement);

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

        // derivatives of the surface normal - both reference (constant) and current (u-dependent).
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

        // reference minus current curvature
        rDerivativeCurvatureCurvilinear[0][0] = inner_prod(A1_11,rReferenceKinematic.a3) + inner_prod(A1_1,A3_1) - inner_prod(a1_11,rActualKinematic.a3) - inner_prod(a1_1,a3_1);
        rDerivativeCurvatureCurvilinear[0][1] = inner_prod(A2_21,rReferenceKinematic.a3) + inner_prod(A2_2,A3_1) - inner_prod(a2_21,rActualKinematic.a3) - inner_prod(a2_2,a3_1);
        rDerivativeCurvatureCurvilinear[0][2] = inner_prod(A1_12,rReferenceKinematic.a3) + inner_prod(A1_2,A3_1) - inner_prod(a1_12,rActualKinematic.a3) - inner_prod(a1_2,a3_1);

        rDerivativeCurvatureCurvilinear[1][0] = inner_prod(A1_12,rReferenceKinematic.a3) + inner_prod(A1_1,A3_2) - inner_prod(a1_12,rActualKinematic.a3) - inner_prod(a1_1,a3_2);
        rDerivativeCurvatureCurvilinear[1][1] = inner_prod(A2_22,rReferenceKinematic.a3) + inner_prod(A2_2,A3_2) - inner_prod(a2_22,rActualKinematic.a3) - inner_prod(a2_2,a3_2);
        rDerivativeCurvatureCurvilinear[1][2] = inner_prod(A2_21,rReferenceKinematic.a3) + inner_prod(A1_2,A3_2) - inner_prod(a2_21,rActualKinematic.a3) - inner_prod(a1_2,a3_2);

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

            tilde_a3_r[r] = MathUtils<double>::CrossProduct(a1_r,rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1,a2_r);
            bar_a3_r[r] = inner_prod(rActualKinematic.a3,tilde_a3_r[r]);
            a3_r[r] = tilde_a3_r[r]/norm_2(rActualKinematic.a3_tilde) - rActualKinematic.a3*bar_a3_r[r]/norm_2(rActualKinematic.a3_tilde);

            // variation of the derivative of the surface normal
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

                // second variation of the surface normal
                array_1d<double,3> tilde_a3_rs = MathUtils<double>::CrossProduct(a1_r,a2_s) + MathUtils<double>::CrossProduct(a1_s,a2_r);
                double bar_a3_rs = inner_prod(a3_r[s],tilde_a3_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_rs);

                array_1d<double,3> a3_rs = (tilde_a3_rs*norm_2(rActualKinematic.a3_tilde)
                                          -bar_a3_r[s]*tilde_a3_r[r])/pow(norm_2(rActualKinematic.a3_tilde),2)
                                         - (bar_a3_rs*rActualKinematic.a3_tilde + bar_a3_r[r]*tilde_a3_r[s])/pow(norm_2(rActualKinematic.a3_tilde),2)
                                         + 2.0*bar_a3_r[r]* bar_a3_r[s]*rActualKinematic.a3_tilde/pow(norm_2(rActualKinematic.a3_tilde),3);

                // second variation of the derivative of the surface normal
                array_1d<double,3> tilde_a3_1_rs = MathUtils<double>::CrossProduct(a1_1_r,a2_s) + MathUtils<double>::CrossProduct(a1_1_s,a2_r) + MathUtils<double>::CrossProduct(a1_r,a1_2_s) + MathUtils<double>::CrossProduct(a1_s,a1_2_r);
                array_1d<double,3> tilde_a3_2_rs = MathUtils<double>::CrossProduct(a1_2_r,a2_s) + MathUtils<double>::CrossProduct(a1_2_s,a2_r) + MathUtils<double>::CrossProduct(a1_r,a2_2_s) + MathUtils<double>::CrossProduct(a1_s,a2_2_r);
                double bar_a3_1_rs = inner_prod(a3_rs,tilde_a3_1) + inner_prod(a3_r[r],tilde_a3_1_r[s]) + inner_prod(a3_r[s],tilde_a3_1_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_1_rs);
                double bar_a3_2_rs = inner_prod(a3_rs,tilde_a3_2) + inner_prod(a3_r[r],tilde_a3_2_r[s]) + inner_prod(a3_r[s],tilde_a3_2_r[r]) + inner_prod(rActualKinematic.a3,tilde_a3_2_rs);

                // a3,a = F_a / d with F_a = a3~,a - a3 (a3.a3~,a) and d = |a3~|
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

                // variation of the derivative of the curvature
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][0] = -inner_prod(a1_11_r,a3_r[s]) - inner_prod(a1_11_s,a3_r[r]) - inner_prod(a1_11,a3_rs) - inner_prod(a1_1_r,a3_1_r[s]) - inner_prod(a1_1_s,a3_1_r[r]) - inner_prod(a1_1,a3_1_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][1] = -inner_prod(a2_21_r,a3_r[s]) - inner_prod(a2_21_s,a3_r[r]) - inner_prod(a2_21,a3_rs) - inner_prod(a2_2_r,a3_1_r[s]) - inner_prod(a2_2_s,a3_1_r[r]) - inner_prod(a2_2,a3_1_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[0][r][s][2] = -inner_prod(a1_12_r,a3_r[s]) - inner_prod(a1_12_s,a3_r[r]) - inner_prod(a1_12,a3_rs) - inner_prod(a1_2_r,a3_1_r[s]) - inner_prod(a1_2_s,a3_1_r[r]) - inner_prod(a1_2,a3_1_rs);

                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][0] = -inner_prod(a1_12_r,a3_r[s]) - inner_prod(a1_12_s,a3_r[r]) - inner_prod(a1_12,a3_rs) - inner_prod(a1_1_r,a3_2_r[s]) - inner_prod(a1_1_s,a3_2_r[r]) - inner_prod(a1_1,a3_2_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][1] = -inner_prod(a2_22_r,a3_r[s]) - inner_prod(a2_22_s,a3_r[r]) - inner_prod(a2_22,a3_rs) - inner_prod(a2_2_r,a3_2_r[s]) - inner_prod(a2_2_s,a3_2_r[r]) - inner_prod(a2_2,a3_2_rs);
                rSecondVariationDerivativeCurvatureCurvilinear[1][r][s][2] = -inner_prod(a2_21_r,a3_r[s]) - inner_prod(a2_21_s,a3_r[r]) - inner_prod(a2_21,a3_rs) - inner_prod(a1_2_r,a3_2_r[s]) - inner_prod(a1_2_s,a3_2_r[r]) - inner_prod(a1_2,a3_2_rs);
            }
        }
    }

    void SupportNitscheCondition::CalculateVariationMoment(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rMomentCurvilinear,
        array_1d<double, 3>& rMomentCartesian,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix T_patch = m_T_vector[IntegrationPointIndex];
        Matrix T_hat_patch = m_T_hat_vector[IntegrationPointIndex];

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
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature);

        array_1d<double, 3> K_cartesian = prod(T_patch, curvature_curvilinear);
        rMomentCartesian = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, K_cartesian);
        rMomentCurvilinear = prod(T_hat_patch, rMomentCartesian);

        for(IndexType i = 0; i < mat_size; i++)
        {
            array_1d<double, 3> dK_cartesian;
            dK_cartesian = prod(T_patch, first_variation_curvature_curvilinear[i]);

            rFirstVariationMomentCartesian[i] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dK_cartesian);
            rFirstVariationMomentCurvilinear[i] = prod(T_hat_patch, rFirstVariationMomentCartesian[i]);
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s <= r; s++)
            {
                array_1d<double, 3> ddK_cartesian = prod(T_patch, second_variation_curvature_curvilinear[r][s]);
                rSecondVariationMomentCartesian[r][s] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, ddK_cartesian);
                rSecondVariationMomentCurvilinear[r][s] = prod(T_hat_patch, rSecondVariationMomentCartesian[r][s]);
                rSecondVariationMomentCurvilinear[s][r] = rSecondVariationMomentCurvilinear[r][s];
            }
        }
    }

    void SupportNitscheCondition::CalculateVariationDerivativeMoment(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>,2>& rDerivativeMoment,
        array_1d<std::vector<array_1d<double, 3>>,2>& rFirstVariationDerivativeMoment,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>,2>& rSecondVariationDerivativeMoment,
        const array_1d<double, 3>& rMomentCartesian,
        const std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        const std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        Matrix T_patch = ZeroMatrix(3, 3);
        Matrix T_hat_patch = ZeroMatrix(3, 3);
        array_1d<Matrix, 2> variation_T_patch;
        array_1d<Matrix, 2> variation_T_hat_patch;
        variation_T_patch[0] = ZeroMatrix(3, 3);
        variation_T_patch[1] = ZeroMatrix(3, 3);
        variation_T_hat_patch[0] = ZeroMatrix(3, 3);
        variation_T_hat_patch[1] = ZeroMatrix(3, 3);

        CalculateVariationTransformation(IntegrationPointIndex, rReferenceKinematic, variation_T_patch, variation_T_hat_patch);

        T_patch = m_T_vector[IntegrationPointIndex];
        T_hat_patch = m_T_hat_vector[IntegrationPointIndex];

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
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature);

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
                                    second_variation_derivative_curvature_curvilinear, rReferenceKinematic, rActualKinematic);

        array_1d<double, 3> dk_1_cartesian = prod(T_patch,derivative_curvature_curvilinear[0]) + prod(variation_T_patch[0],curvature_curvilinear);
        array_1d<double, 3> dk_2_cartesian = prod(T_patch,derivative_curvature_curvilinear[1]) + prod(variation_T_patch[1],curvature_curvilinear);

        array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
        derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
        derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);

        rDerivativeMoment[0] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0],rMomentCartesian);
        rDerivativeMoment[1] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1],rMomentCartesian);

        for(IndexType r = 0; r < mat_size; r++)
        {
            array_1d<double, 3> dk_1_cartesian = prod(T_patch, first_variation_derivative_curvature_curvilinear[0][r]) +  prod(variation_T_patch[0], first_variation_curvature_curvilinear[r]);
            array_1d<double, 3> dk_2_cartesian = prod(T_patch, first_variation_derivative_curvature_curvilinear[1][r]) +  prod(variation_T_patch[1], first_variation_curvature_curvilinear[r]);

            array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
            derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
            derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);

            rFirstVariationDerivativeMoment[0][r] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0], rFirstVariationMomentCartesian[r]);
            rFirstVariationDerivativeMoment[1][r] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1], rFirstVariationMomentCartesian[r]);
        }

        for(IndexType r = 0;r < mat_size; r++)
        {
            for(IndexType s = 0; s <= r; s++)
            {
                array_1d<double, 3> dk_1_cartesian = prod(T_patch, second_variation_derivative_curvature_curvilinear[0][r][s]) +  prod(variation_T_patch[0], second_variation_curvature_curvilinear[r][s]);
                array_1d<double, 3> dk_2_cartesian = prod(T_patch, second_variation_derivative_curvature_curvilinear[1][r][s]) +  prod(variation_T_patch[1], second_variation_curvature_curvilinear[r][s]);

                array_1d<array_1d<double, 3>,2> derivative_moment_cartesian;
                derivative_moment_cartesian[0] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_1_cartesian);
                derivative_moment_cartesian[1] = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix, dk_2_cartesian);

                rSecondVariationDerivativeMoment[0][r][s] = prod(T_hat_patch, derivative_moment_cartesian[0]) + prod(variation_T_hat_patch[0], rSecondVariationMomentCartesian[r][s]);
                rSecondVariationDerivativeMoment[1][r][s] = prod(T_hat_patch, derivative_moment_cartesian[1]) + prod(variation_T_hat_patch[1], rSecondVariationMomentCartesian[r][s]);

                rSecondVariationDerivativeMoment[0][s][r] = rSecondVariationDerivativeMoment[0][r][s];
                rSecondVariationDerivativeMoment[1][s][r] = rSecondVariationDerivativeMoment[1][r][s];
            }
        }
    }

    void SupportNitscheCondition::CalculateVariationMixedCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 4>& rMixedCurvature,
        std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        // Mixed curvature b^a_b = a^{al} b_{lb} of the current configuration and its first and second variations
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 3> curvature_curvilinear = ZeroVector(3);
        std::vector<array_1d<double, 3>> first_variation_curvature_curvilinear(mat_size, ZeroVector(3));
        std::vector<std::vector<array_1d<double, 3>>> second_variation_curvature_curvilinear(mat_size, std::vector<array_1d<double, 3>>(mat_size, ZeroVector(3)));
        CalculateVariationCurvature(IntegrationPointIndex, curvature_curvilinear, first_variation_curvature_curvilinear,
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature);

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

    void SupportNitscheCondition::CalculateMomentT2WithVariations(
        IndexType IntegrationPointIndex,
        double& rMomentT2,
        Vector& rFirstVariationMomentT2,
        Matrix& rSecondVariationMomentT2,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();
        const SizeType mat_size = 3 * r_geometry.size();
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const array_1d<double, 2>& n_cov = m_n_covariant_vector[IntegrationPointIndex];

        // current unit conormal and its variations
        const array_1d<double, 3> T1 = rActualKinematic.n / norm_2(rActualKinematic.n);
        Matrix dT1 = ZeroMatrix(3, mat_size);
        CalculateFirstVariationT1(IntegrationPointIndex, dT1, rActualKinematic.n, rActualKinematic);
        std::vector<std::vector<array_1d<double, 3>>> ddT1(mat_size, std::vector<array_1d<double, 3>>(mat_size, ZeroVector(3)));
        CalculateSecondVariationT1(IntegrationPointIndex, ddT1, dT1, rActualKinematic.n, rActualKinematic);

        // moment M^{ab} (covariant components of the contravariant tensor) and its variations
        const array_1d<double, 3> M = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        Matrix dM = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, dM, rActualKinematic, rThisConstitutiveVariablesCurvature);
        std::vector<std::vector<array_1d<double, 3>>> ddM;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, ddM, rActualKinematic, rThisConstitutiveVariablesCurvature);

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
        {
            rFirstVariationMomentT2[r] = inner_prod(dM_vec[r], T1) + inner_prod(M_vec, column(dT1, r));
        }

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

    void SupportNitscheCondition::CalculateConjugateMomentRotation(
        IndexType IntegrationPointIndex,
        double& rMomentRef,
        Vector& rFirstVariationMomentRef,
        Matrix& rSecondVariationMomentRef,
        Vector& rThetaVariation,
        Matrix& rThetaSecondVariation,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();
        const array_1d<double, 2>& n_cov = m_n_covariant_vector[IntegrationPointIndex];
        const auto& r_A_con = m_reference_contravariant_base[IntegrationPointIndex];
        const Matrix& r_T_hat = m_T_hat_vector[IntegrationPointIndex];
        const SizeType mat_size = 3 * r_geometry.size();
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        // reference contravariant components n^g = (A^g . A^d) n_d of the unit conormal
        array_1d<double, 2> n_con;
        for (IndexType g = 0; g < 2; ++g)
            n_con[g] = inner_prod(r_A_con[g], r_A_con[0]) * n_cov[0] + inner_prod(r_A_con[g], r_A_con[1]) * n_cov[1];

        // M_ref = M^{ab} n_a n_b with M = (M^11, M^22, M^12) and its variations
        const array_1d<double, 3> M = prod(r_T_hat, rThisConstitutiveVariablesCurvature.StressVector);
        Matrix dM = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, dM, rActualKinematic, rThisConstitutiveVariablesCurvature);
        std::vector<std::vector<array_1d<double, 3>>> ddM;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, ddM, rActualKinematic, rThisConstitutiveVariablesCurvature);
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

    void SupportNitscheCondition::CalculateVariationShearPK2(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rShear,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        std::vector<std::vector<array_1d<double, 2>>>& rSecondVariationShear,
        double& rTwistingMomentGradient,
        Vector& rFirstVariationTwistingMomentGradient,
        Matrix& rSecondVariationTwistingMomentGradient,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;
        const Matrix& r_DDN_DDe = r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex, r_geometry.GetDefaultIntegrationMethod());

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
                                second_variation_moment_curvilinear, second_variation_moment_cartesian, rReferenceKinematic, rActualKinematic, rThisConstitutiveVariablesCurvature);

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
                                          moment_cartesian, first_variation_moment_cartesian, second_variation_moment_cartesian, rReferenceKinematic, rActualKinematic, rThisConstitutiveVariablesCurvature);

        array_1d<double, 3> A1_1 = ZeroVector(3);
        array_1d<double, 3> A1_2 = ZeroVector(3);
        array_1d<double, 3> A2_2 = ZeroVector(3);
        array_1d<double, 3> a_contravariant_1 = m_reference_contravariant_base[IntegrationPointIndex][0];
        array_1d<double, 3> a_contravariant_2 = m_reference_contravariant_base[IntegrationPointIndex][1];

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

        double gamma1_11 = inner_prod(A1_1, a_contravariant_1);
        double gamma1_12 = inner_prod(A1_2, a_contravariant_1);
        double gamma1_22 = inner_prod(A2_2, a_contravariant_1);
        double gamma2_11 = inner_prod(A1_1, a_contravariant_2);
        double gamma2_12 = inner_prod(A1_2, a_contravariant_2);
        double gamma2_22 = inner_prod(A2_2, a_contravariant_2);

        rShear[0] = derivative_moment_curvilinear[0][0] + derivative_moment_curvilinear[1][2]
                  + moment_curvilinear[0]*(gamma1_11 + gamma2_12) + moment_curvilinear[2]*(gamma1_12 + gamma2_22)
                  + moment_curvilinear[0]*gamma1_11 + moment_curvilinear[1]*gamma1_22 + moment_curvilinear[2]*gamma1_12 + moment_curvilinear[2]*gamma1_12;
        rShear[1] = derivative_moment_curvilinear[0][2] + derivative_moment_curvilinear[1][1]
                  + moment_curvilinear[2]*(gamma1_11 + gamma2_12) + moment_curvilinear[1]*(gamma1_12 + gamma2_22)
                  + moment_curvilinear[0]*gamma2_11 + moment_curvilinear[1]*gamma2_22 + moment_curvilinear[2]*gamma2_12 + moment_curvilinear[2]*gamma2_12;

        // Kirchhoff force (M^{ab} n_a t_b),t
        array_1d<double, 2> n_covariant_vector = m_n_covariant_vector[IntegrationPointIndex];
        array_1d<double, 2> t_covariant_vector = m_t_covariant_vector[IntegrationPointIndex];
        array_1d<double, 2> t_contravariant_vector = m_t_contravariant_vector[IntegrationPointIndex];

        array_1d<double, 2> derivative_tangent;
        array_1d<double, 2> derivative_normal;
        CalculateDerivativesTangentNormal(IntegrationPointIndex, derivative_tangent, derivative_normal, rReferenceKinematic);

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

            // M^{ab}_{,g} t^g
            const double dM11_t = dM_dtheta1_11*t1c + dM_dtheta2_11*t2c;
            const double dM22_t = dM_dtheta1_22*t1c + dM_dtheta2_22*t2c;
            const double dM12_t = dM_dtheta1_12*t1c + dM_dtheta2_12*t2c;

            // M^{ab}_{|g} t^g
            const double DM11_t = dM11_t + 2.0*(gammaC1_1*M11 + gammaC1_2*M12);
            const double DM22_t = dM22_t + 2.0*(gammaC2_1*M12 + gammaC2_2*M22);
            const double DM12_t = dM12_t + gammaC1_1*M12 + gammaC1_2*M22 + gammaC2_1*M11 + gammaC2_2*M12;

            // M^{ab}_{|g} n_a t_b t^g
            const double term1 = n_covariant_vector[0]*t_covariant_vector[0]*DM11_t
                        + (n_covariant_vector[0]*t_covariant_vector[1] + n_covariant_vector[1]*t_covariant_vector[0])*DM12_t
                        + n_covariant_vector[1]*t_covariant_vector[1]*DM22_t;

            // M^{ab} n_a * (t_{b|g} t^g)
            const double term2 = Mn1*derivative_tangent[0] + Mn2*derivative_tangent[1];

            // M^{ab} t_b * (n_{a|g} t^g)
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

        for(IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationShear[r][0] = first_variation_derivative_moment_curvilinear[0][r][0] + first_variation_derivative_moment_curvilinear[1][r][2]
                                    + first_variation_moment_curvilinear[r][0]*(gamma1_11 + gamma2_12) + first_variation_moment_curvilinear[r][2]*(gamma1_12 + gamma2_22) + first_variation_moment_curvilinear[r][0]*gamma1_11 + first_variation_moment_curvilinear[r][1]*gamma1_22
                                    + first_variation_moment_curvilinear[r][2]*gamma1_12 + first_variation_moment_curvilinear[r][2]*gamma1_12;
            rFirstVariationShear[r][1] = first_variation_derivative_moment_curvilinear[0][r][2] + first_variation_derivative_moment_curvilinear[1][r][1]
                                    + first_variation_moment_curvilinear[r][2]*(gamma1_11 + gamma2_12) + first_variation_moment_curvilinear[r][1]*(gamma1_12 + gamma2_22) + first_variation_moment_curvilinear[r][0]*gamma2_11 + first_variation_moment_curvilinear[r][1]*gamma2_22
                                    + first_variation_moment_curvilinear[r][2]*gamma2_12 + first_variation_moment_curvilinear[r][2]*gamma2_12;
        }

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

        // Q^a = M^{ab}_{,b} + Gamma^g_{gb}(reference) M^{ab} + Gamma^a_{lb}(current) M^{lb}.
        {
            const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
            Vector current_displacement = ZeroVector(mat_size);
            GetValuesVector(current_displacement);

            // current second derivatives of the position
            array_1d<double, 3> a1_1 = ZeroVector(3), a1_2 = ZeroVector(3), a2_2 = ZeroVector(3);
            for (SizeType i = 0; i < number_of_control_points; ++i)
            {
                const array_1d<double, 3> x = r_geometry.GetPoint(i).GetInitialPosition().Coordinates()
                    + array_1d<double, 3>({current_displacement[3*i], current_displacement[3*i+1], current_displacement[3*i+2]});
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

    void SupportNitscheCondition::CalculateSecondVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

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
                                    second_variation_curvature_curvilinear, rActualKinematic, rThisConstitutiveVariablesCurvature);

        Matrix T_patch = m_T_vector[IntegrationPointIndex];
        Matrix T_hat_patch = m_T_hat_vector[IntegrationPointIndex];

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

    void SupportNitscheCondition::CalculateConstitutiveVariables(
        IndexType IntegrationPointIndex,
        const KinematicVariables& rReferenceKinematic,
        KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        ConstitutiveLaw::Parameters& rValues,
        const ConstitutiveLaw::StressMeasure ThisStressMeasure
    )
    {
        rValues.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS);
        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

        // Green-Lagrange membrane strain E_ab = 0.5 (a_ab - A_ab)
        const array_1d<double, 3> strain_vector = 0.5 * (rActualKinematic.a_ab_covariant - rReferenceKinematic.a_ab_covariant);
        noalias(rThisConstitutiveVariablesMembrane.StrainVector) = prod(m_T_vector[IntegrationPointIndex], strain_vector);

        rValues.SetStrainVector(rThisConstitutiveVariablesMembrane.StrainVector);
        rValues.SetStressVector(rThisConstitutiveVariablesMembrane.StressVector);
        rValues.SetConstitutiveMatrix(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix);

        ConstitutiveLaw::Pointer constitutive_law = GetProperties().GetSubProperties().front()[CONSTITUTIVE_LAW];
        constitutive_law->InitializeMaterial(GetProperties(), GetGeometry(), row(GetGeometry().ShapeFunctionsValues(), IntegrationPointIndex));

        constitutive_law->CalculateMaterialResponse(rValues, ThisStressMeasure);
        rThisConstitutiveVariablesMembrane.ConstitutiveMatrix *= GetProperties().GetSubProperties().front()[THICKNESS];

        // change of curvature B_ab - b_ab
        {
            array_1d<double, 3> curvature_vector = - rActualKinematic.b_ab_covariant + m_B_ab_covariant_vector[IntegrationPointIndex];
            noalias(rThisConstitutiveVariablesCurvature.StrainVector) = prod(m_T_vector[IntegrationPointIndex], curvature_vector);
            noalias(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix) = rThisConstitutiveVariablesMembrane.ConstitutiveMatrix * (pow(GetProperties().GetSubProperties().front()[THICKNESS], 2) / 12);
        }

        // forces and moments in the local cartesian basis
        noalias(rThisConstitutiveVariablesMembrane.StressVector) = prod(
            trans(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix), rThisConstitutiveVariablesMembrane.StrainVector);

        {
            noalias(rThisConstitutiveVariablesCurvature.StressVector) = prod(
                trans(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix), rThisConstitutiveVariablesCurvature.StrainVector);
        }
    }

    // Prestress Transformation Matrix
    void SupportNitscheCondition::CalculateTransformationPrestress(
        Matrix& rTransformationPrestress,
        const KinematicVariables& rActualKinematic
    )
    {
        // base vectors in the reference plane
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

        double inv_det_g_ab = 1.0 /
            (rActualKinematic.a_ab_covariant[0] * rActualKinematic.a_ab_covariant[1]
                - rActualKinematic.a_ab_covariant[2] * rActualKinematic.a_ab_covariant[2]);

        array_1d<double, 3> a_ab_contravariant;
        a_ab_contravariant[0] =  inv_det_g_ab * rActualKinematic.a_ab_covariant[1];
        a_ab_contravariant[1] =  inv_det_g_ab * rActualKinematic.a_ab_covariant[0];
        a_ab_contravariant[2] = -inv_det_g_ab * rActualKinematic.a_ab_covariant[2];

        array_1d<double, 3> a_contravariant_2 = rActualKinematic.a1*a_ab_contravariant[2] + rActualKinematic.a2*a_ab_contravariant[1]; 

        // local cartesian basis, e1 along a1 of the reference configuration
        double l_a1 = norm_2(rActualKinematic.a1);
        array_1d<double, 3> e1 = rActualKinematic.a1 / l_a1;
        double l_a_contravariant_2 = norm_2(a_contravariant_2);
        array_1d<double, 3> e2 = a_contravariant_2 / l_a_contravariant_2;

        // Transformation matrix from the projected basis T to the local cartesian basis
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

    void SupportNitscheCondition::CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag)
    {
        KRATOS_TRY

        // span-wise factors of the stabilization process, otherwise the factors of the properties
        const bool element_wise_stabilization = this->Has(NITSCHE_STABILIZATION_FACTOR);
        const double stabilization_parameter = element_wise_stabilization
            ? this->GetValue(NITSCHE_STABILIZATION_FACTOR) : GetProperties()[NITSCHE_STABILIZATION_FACTOR];
        // out-of-plane gap; the in-plane factor is used if it is not set
        const double stabilization_parameter_t3 = element_wise_stabilization
            ? this->GetValue(NITSCHE_STABILIZATION_FACTOR_T3)
            : (GetProperties().Has(NITSCHE_STABILIZATION_FACTOR_T3)
               ? GetProperties()[NITSCHE_STABILIZATION_FACTOR_T3] : stabilization_parameter);
        double stabilization_rotation_parameter = 0.0;
        if (Is(IgaFlags::FIX_ROTATION_X))
        {
            stabilization_rotation_parameter = element_wise_stabilization
                ? this->GetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR) : GetProperties()[NITSCHE_STABILIZATION_ROTATION_FACTOR];
        }

        // linear limit: no tangent terms with the gap to the prescribed data
        const double gap_tangent_factor = (rCurrentProcessInfo.Has(NITSCHE_LINEAR_LIMIT)
            && rCurrentProcessInfo[NITSCHE_LINEAR_LIMIT]) ? 0.0 : 1.0;

        const auto& r_geometry = GetGeometry();

        const SizeType number_of_nodes = r_geometry.size();

        const SizeType mat_size = 3 * number_of_nodes;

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

        if (Has(DISPLACEMENT))
        {
            const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry.IntegrationPoints();

            Vector determinant_jacobian_vector_initial(integration_points.size());
            DeterminantOfJacobianInitial(r_geometry, determinant_jacobian_vector_initial);

            const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
            const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);

            for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
            {
                const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[point_number];

                KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
                CalculateReferenceQuantities(point_number, kinematic_variables_reference, shape_functions_gradients_i);

                KinematicVariables kinematic_variables(
                    r_geometry.WorkingSpaceDimension());
                CalculateKinematics(
                    point_number,
                    kinematic_variables,shape_functions_gradients_i, ConfigurationType::Current);

                ConstitutiveLaw::Parameters constitutive_law_parameters(
                    r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);

                ConstitutiveVariables constitutive_variables_membrane(3);
                ConstitutiveVariables constitutive_variables_curvature(3);

                CalculateConstitutiveVariables(
                    point_number,
                    kinematic_variables_reference,
                    kinematic_variables,
                    constitutive_variables_membrane,
                    constitutive_variables_curvature,
                    constitutive_law_parameters,
                    ConstitutiveLaw::StressMeasure_PK2);

                array_1d<double, 3> prestress = ZeroVector(3);

                if(this->GetProperties().Has(PRESTRESS))
                {
                    prestress = GetProperties().GetSubProperties().front()[PRESTRESS]*GetProperties().GetSubProperties().front()[THICKNESS];
                }
                array_1d<double, 3> transformed_prestress;

                Matrix T_pre = ZeroMatrix(3, 3);

                if (Has(LOCAL_PRESTRESS_AXIS_1))
                {
                    CalculateTransformationPrestress(T_pre, kinematic_variables);
                    transformed_prestress = prod(T_pre, prestress);
                }
                else
                {
                    transformed_prestress = prestress;
                }

                constitutive_variables_membrane.StressVector += transformed_prestress;

                array_1d<double, 2> shear_curvilinear = ZeroVector(2);
                std::vector<array_1d<double, 2>> first_variation_shear_curvilinear;
                std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear;
                first_variation_shear_curvilinear.resize(mat_size);
                second_variation_shear_curvilinear.resize(mat_size);
                for(IndexType i = 0; i < mat_size; i++)
                {
                    second_variation_shear_curvilinear[i].resize(mat_size);
                    first_variation_shear_curvilinear[i] = ZeroVector(2);
                    for(IndexType j = 0; j < mat_size; j++)
                    {
                        second_variation_shear_curvilinear[i][j] = ZeroVector(2);
                    }
                }
                double twisting_moment_gradient = 0.0;
                Vector first_variation_twisting_moment_gradient;
                Matrix second_variation_twisting_moment_gradient;
                CalculateVariationShearPK2(point_number, shear_curvilinear, first_variation_shear_curvilinear, second_variation_shear_curvilinear,
                                        twisting_moment_gradient, first_variation_twisting_moment_gradient, second_variation_twisting_moment_gradient,
                                        kinematic_variables_reference, kinematic_variables, constitutive_variables_curvature);

                // mixed curvature b^a_b
                array_1d<double, 4> mixed_curvature = ZeroVector(4);
                std::vector<array_1d<double, 4>> first_variation_mixed_curvature;
                std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature;
                first_variation_mixed_curvature.resize(mat_size);
                second_variation_mixed_curvature.resize(mat_size);
                for(IndexType i = 0; i < mat_size; i++)
                {
                    second_variation_mixed_curvature[i].resize(mat_size);
                    first_variation_mixed_curvature[i] = ZeroVector(4);
                    for(IndexType j = 0; j < mat_size; j++)
                    {
                        second_variation_mixed_curvature[i][j] = ZeroVector(4);
                    }
                }
                CalculateVariationMixedCurvature(point_number, mixed_curvature, first_variation_mixed_curvature, second_variation_mixed_curvature,
                                                kinematic_variables, constitutive_variables_curvature);

                array_1d<double, 3> traction_vector;
                double traction2;

                CalculateTraction(point_number, traction_vector, traction2, shear_curvilinear, twisting_moment_gradient, mixed_curvature, kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane, constitutive_variables_curvature);

                Matrix first_variations_stress_covariant = ZeroMatrix(3, 3*number_of_nodes);

                CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant, kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane);

                Matrix first_variations_traction = ZeroMatrix(3, 3*number_of_nodes);
                Vector first_variations_traction2;

                CalculateFirstVariationTraction(point_number, first_variations_traction, first_variations_traction2, traction2, first_variations_stress_covariant,
                                                first_variation_shear_curvilinear, first_variation_twisting_moment_gradient, mixed_curvature, first_variation_mixed_curvature,
                                                kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane, constitutive_variables_curvature);

                Matrix N = r_geometry.ShapeFunctionsValues();
                Matrix r_N = ZeroMatrix(3, 3*number_of_nodes);

                for (IndexType r = 0; r < number_of_nodes; r++)
                {
                    r_N(0, 3 * r) = N(0, r);
                    r_N(1, 3 * r + 1) = N(0, r);
                    r_N(2, 3 * r + 2) = N(0, r);
                }

                Vector current_displacement = ZeroVector(mat_size);

                GetValuesVector(current_displacement);

                array_1d<double, 3> displacement_vector;

                displacement_vector = prod(r_N, current_displacement);
                const array_1d<double, 3>& displacement = this->GetValue(DISPLACEMENT);
                displacement_vector -= displacement;

                // component-wise condition (symmetry edge): only P (u - u_hat) is imposed
                Matrix P_dir;
                const bool has_projection = GetDisplacementProjection(P_dir);
                if (has_projection) {
                    const array_1d<double, 3> g = displacement_vector;
                    noalias(displacement_vector) = prod(P_dir, g);
                }

                // second variation of the traction, contracted with the gap u - u_hat
                Matrix second_variations_traction = ZeroMatrix(3 * number_of_nodes, 3 * number_of_nodes);

                CalculateSecondVariationTraction(point_number, second_variations_traction, traction2, first_variations_traction2, second_variation_shear_curvilinear,
                                                second_variation_twisting_moment_gradient, mixed_curvature, first_variation_mixed_curvature, second_variation_mixed_curvature,
                                                kinematic_variables, first_variations_stress_covariant, constitutive_variables_membrane,
                                                constitutive_variables_curvature, displacement_vector);

                Matrix H = ZeroMatrix(3, mat_size);
                for (IndexType i = 0; i < number_of_nodes; i++)
                {
                    IndexType index = 3 * i;
                        H(0, index) = N(point_number, i);
                        H(1, index + 1) = N(point_number, i);
                        H(2, index + 2) = N(point_number, i);
                }
                if (has_projection) {
                    const Matrix H_full = H;
                    noalias(H) = prod(P_dir, H_full);
                }

                // penalty terms: alpha_3 for the out-of-plane gap (Hn), alpha for the tangential gap (H_tan)
                Vector Hn = ZeroVector(mat_size);
                for (IndexType r = 0; r < mat_size; r++)
                    for (IndexType d = 0; d < 3; d++)
                        Hn[r] += kinematic_variables_reference.a3[d] * H(d, r);

                Matrix H_tan = H;
                for (IndexType d = 0; d < 3; d++)
                    for (IndexType r = 0; r < mat_size; r++)
                        H_tan(d, r) -= kinematic_variables_reference.a3[d] * Hn[r];

                const double integration_weight = integration_points[point_number].Weight();
                const double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
                const double gammaTilde = 1.0;

                // Rotation condition
                if (Is(IgaFlags::FIX_ROTATION_X))
                {
                    Vector phi_r = ZeroVector(mat_size);
                    Matrix phi_rs = ZeroMatrix(mat_size, mat_size);
                    array_1d<double, 2> diff_phi;

                    CalculateRotationalShapeFunctions(point_number, phi_r, phi_rs, diff_phi);

                    // Consistency term with the conjugate pair M_ref = M^{ab} n_a n_b, theta_r = -a3 . (du/dn)_r; the symmetric and
                    // penalty terms use the rotation gap w - w_hat with w = omega_T2
                    double moment_ref = 0.0;
                    Vector d_moment_ref, theta_r;
                    Matrix dd_moment_ref, theta_rs;
                    CalculateConjugateMomentRotation(point_number, moment_ref, d_moment_ref, dd_moment_ref, theta_r, theta_rs,
                                                     kinematic_variables, constitutive_variables_curvature);

                    const double c = integration_weight * determinant_jacobian * -gammaTilde;
                    if (CalculateStiffnessMatrixFlag) {
                        for (IndexType i = 0; i < mat_size; ++i) {
                            for (IndexType j = 0; j < mat_size; ++j) {
                                // d/du_j of  (w - w_hat) M_ref,i + M_ref theta_i
                                rLeftHandSideMatrix(i, j) += (phi_r(j) * d_moment_ref(i) + gap_tangent_factor * diff_phi(0) * dd_moment_ref(i, j)
                                                            + d_moment_ref(j) * theta_r(i) + moment_ref * theta_rs(i, j)) * c;
                                rLeftHandSideMatrix(i, j) += (phi_r(i) * phi_r(j) + gap_tangent_factor * diff_phi(0) * phi_rs(i, j))
                                                            * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
                            }
                        }
                    }
                    if (CalculateResidualVectorFlag) {
                        for (IndexType i = 0; i < mat_size; ++i) {
                            rRightHandSideVector[i] -= (diff_phi(0) * d_moment_ref(i) + moment_ref * theta_r(i)) * c;
                            rRightHandSideVector[i] -= (diff_phi(0) * phi_r(i)) * integration_weight * determinant_jacobian * stabilization_rotation_parameter;
                        }
                    }
                }

                if (CalculateStiffnessMatrixFlag) {
                    noalias(rLeftHandSideMatrix) += (prod(trans(first_variations_traction), H) + prod(trans(H), first_variations_traction))
                        * integration_weight * determinant_jacobian * -gammaTilde;

                    for (IndexType i = 0; i < 3 * number_of_nodes; i++)
                    {
                        for (IndexType j = 0; j < 3 * number_of_nodes; j++)
                        {
                            rLeftHandSideMatrix(i, j) += gap_tangent_factor * second_variations_traction(i, j) * integration_weight * determinant_jacobian * -gammaTilde;
                        }
                    }

                    noalias(rLeftHandSideMatrix) += prod(trans(H_tan), H_tan)
                        * integration_weight * determinant_jacobian * stabilization_parameter;

                    // penalty of the out-of-plane gap
                    {
                        // corner conditions have zero weight
                        const double w_gp = integration_weight * determinant_jacobian;
                        if (w_gp > 0.0)
                            noalias(rLeftHandSideMatrix) += outer_prod(Hn, Hn) * w_gp * stabilization_parameter_t3;
                    }
                }

                if (CalculateResidualVectorFlag) {
                    const array_1d<double, 3>& displacement = this->GetValue(DISPLACEMENT);
                    Vector u(mat_size);
                    for (IndexType i = 0; i < number_of_nodes; i++)
                    {
                        const array_1d<double, 3> disp = r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT);
                        IndexType index = 3 * i;
                        u[index]     = (disp[0] - displacement[0]);
                        u[index + 1] = (disp[1] - displacement[1]);
                        u[index + 2] = (disp[2] - displacement[2]);
                    }

                    noalias(rRightHandSideVector) -= (prod(trans(H), traction_vector))
                        * integration_weight * determinant_jacobian * -gammaTilde;
                    noalias(rRightHandSideVector) -= (prod(trans(first_variations_traction), displacement_vector))
                        * integration_weight * determinant_jacobian * -gammaTilde;
                    noalias(rRightHandSideVector) -= prod(prod(trans(H_tan), H_tan), u)
                        * integration_weight * determinant_jacobian * stabilization_parameter;

                    {
                        const double w_gp = integration_weight * determinant_jacobian;
                        if (w_gp > 0.0)
                            noalias(rRightHandSideVector) -= Hn * (inner_prod(Hn, u) * w_gp * stabilization_parameter_t3);
                    }
                }

                // Corner force R u3 with R = [[M_nt]] and u3 = a3 . (u - u_hat) (point term, no integration weight). Between two supported
                // edges, the condition with the smaller Id assembles it. LOCAL_TANGENT: tangent of the adjacent free edge.
                bool corner_active = false;
                double R = 0.0;
                Vector dR;
                Matrix ddR;
                SizeType corner_size = mat_size;

                if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0)
                {
                    const auto* p_neighbour_const = dynamic_cast<const SupportNitscheCondition*>(
                        &GetValue(NEIGHBOUR_CONDITIONS)[0]);
                    KRATOS_ERROR_IF(p_neighbour_const == nullptr)
                        << "SupportNitscheCondition " << Id()
                        << ": NEIGHBOUR_CONDITIONS[0] is not a SupportNitscheCondition." << std::endl;
                    auto* p_neighbour = const_cast<SupportNitscheCondition*>(p_neighbour_const);

                    const auto& r_geometry_neighbour = p_neighbour->GetGeometry();
                    const SizeType neighbour_mat_size = 3 * r_geometry_neighbour.size();
                    const SizeType extended_mat_size = mat_size + neighbour_mat_size;
                    corner_size = extended_mat_size;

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
                        this->CalculateOwnTwistingMoment(0, mnt_own, d_mnt_own, dd_mnt_own, rCurrentProcessInfo);
                        p_neighbour->CalculateOwnTwistingMoment(0, mnt_neighbour, d_mnt_neighbour, dd_mnt_neighbour, rCurrentProcessInfo);

                        const double own_ends_here = this->CornerOrientationSign();
                        R = own_ends_here * (mnt_own - mnt_neighbour);

                        dR = ZeroVector(extended_mat_size);
                        for (IndexType r = 0; r < mat_size; ++r) dR[r] = own_ends_here * d_mnt_own[r];
                        for (IndexType r = 0; r < neighbour_mat_size; ++r) dR[mat_size + r] = -own_ends_here * d_mnt_neighbour[r];

                        ddR = ZeroMatrix(extended_mat_size, extended_mat_size);
                        for (IndexType r = 0; r < mat_size; ++r)
                            for (IndexType s = 0; s < mat_size; ++s)
                                ddR(r, s) = own_ends_here * dd_mnt_own(r, s);
                        for (IndexType r = 0; r < neighbour_mat_size; ++r)
                            for (IndexType s = 0; s < neighbour_mat_size; ++s)
                                ddR(mat_size + r, mat_size + s) = -own_ends_here * dd_mnt_neighbour(r, s);
                        corner_active = true;
                    }
                }
                else if (Has(LOCAL_TANGENT))
                {
                    const array_1d<double, 3> free_tangent = GetValue(LOCAL_TANGENT);
                    double mnt_own, mnt_free;
                    Vector d_mnt_own, d_mnt_free;
                    Matrix dd_mnt_own, dd_mnt_free;
                    this->CalculateOwnTwistingMoment(0, mnt_own, d_mnt_own, dd_mnt_own, rCurrentProcessInfo);
                    this->CalculateOwnTwistingMoment(0, mnt_free, d_mnt_free, dd_mnt_free, rCurrentProcessInfo, &free_tangent);

                    const double own_ends_here = this->CornerOrientationSign();
                    R = own_ends_here * (mnt_own - mnt_free);
                    dR = own_ends_here * (d_mnt_own - d_mnt_free);
                    ddR = own_ends_here * (dd_mnt_own - dd_mnt_free);
                    corner_active = true;
                }

                if (corner_active)
                {
                    // gap u3 along the reference normal
                    const double u3 = inner_prod(displacement_vector, kinematic_variables_reference.a3);

                    Vector dU3 = ZeroVector(corner_size);
                    for (IndexType r = 0; r < 3 * number_of_nodes; ++r)
                        for (IndexType d = 0; d < 3; ++d)
                            dU3[r] += kinematic_variables_reference.a3[d] * H(d, r);

                    // consistency term R (a3 . du) with the current normal, symmetric and penalty terms with the reference normal
                    const array_1d<double, 3>& a3c = kinematic_variables.a3;
                    const array_1d<double, 3>& ca1 = kinematic_variables.a1;
                    const array_1d<double, 3>& ca2 = kinematic_variables.a2;
                    const double cg11 = inner_prod(ca1, ca1), cg12 = inner_prod(ca1, ca2), cg22 = inner_prod(ca2, ca2);
                    const double cdet = cg11 * cg22 - cg12 * cg12;
                    const array_1d<double, 3> cacon1 = (cg22 * ca1 - cg12 * ca2) / cdet;
                    const array_1d<double, 3> cacon2 = (cg11 * ca2 - cg12 * ca1) / cdet;
                    const Matrix& r_DN_corner = r_geometry.ShapeFunctionLocalGradient(point_number);
                    Vector dU3c = ZeroVector(corner_size);
                    Matrix ddU3c = ZeroMatrix(corner_size, corner_size);
                    for (IndexType r = 0; r < 3 * number_of_nodes; ++r)
                        for (IndexType d = 0; d < 3; ++d)
                            dU3c[r] += a3c[d] * H(d, r);
                    // d(dU3c_r)/du_s = (d a3)_s . H e_r, (d a3)_s = -(a3 . a_g,s) a^g = -a3[dir_s] (N_ks,g a^g)
                    for (IndexType s = 0; s < 3 * number_of_nodes; ++s) {
                        const IndexType ks = s / 3, dirs = s % 3;
                        array_1d<double, 3> da3_s = -a3c[dirs] * (r_DN_corner(ks, 0) * cacon1 + r_DN_corner(ks, 1) * cacon2);
                        for (IndexType r = 0; r < 3 * number_of_nodes; ++r)
                            for (IndexType d = 0; d < 3; ++d)
                                ddU3c(r, s) += da3_s[d] * H(d, r);
                    }

                    if (CalculateResidualVectorFlag) {
                        for (IndexType r = 0; r < corner_size; ++r)
                            rRightHandSideVector[r] -= (dR[r] * u3 + R * dU3c[r]);
                    }
                    if (CalculateStiffnessMatrixFlag) {
                        for (IndexType r = 0; r < corner_size; ++r)
                            for (IndexType s = 0; s < corner_size; ++s)
                                rLeftHandSideMatrix(r, s) += gap_tangent_factor * ddR(r, s) * u3 + dR[r] * dU3[s] + dR[s] * dU3c[r] + R * ddU3c(r, s);
                    }

                    // point penalty on u3, h_e_corner: reference length of the knot span at the corner
                    double h_e_corner = 0.0;
                    {
                        const auto& r_parent = GetGeometry().GetGeometryParent(0);
                        std::vector<double> spans;
                        r_parent.SpansLocalSpace(spans, 0);
                        const double t_corner = GetGeometry().IntegrationPoints()[0][0];
                        IndexType k = 0;
                        while (k + 2 < spans.size() && t_corner > spans[k + 1]) ++k;
                        h_e_corner = determinant_jacobian * (spans[k + 1] - spans[k]);
                    }
                    // bending scaling (Benzaken et al. 2021)
                    const double stabilization_parameter_corner = stabilization_parameter_t3 * h_e_corner;

                    if (CalculateStiffnessMatrixFlag) {
                        for (IndexType r = 0; r < corner_size; ++r)
                            for (IndexType s = 0; s < corner_size; ++s)
                                rLeftHandSideMatrix(r, s) += dU3[r] * dU3[s] * stabilization_parameter_corner;
                    }
                    if (CalculateResidualVectorFlag) {
                        for (IndexType r = 0; r < corner_size; ++r)
                            rRightHandSideVector[r] -= u3 * dU3[r] * stabilization_parameter_corner;
                    }
                }
            }
        }
        KRATOS_CATCH("")
    }

    bool SupportNitscheCondition::GetDisplacementProjection(Matrix& rP) const
    {
        if (!this->Has(DIRECTION)) return false;
        const array_1d<double, 3>& e = this->GetValue(DIRECTION);
        const double ee = inner_prod(e, e);
        KRATOS_ERROR_IF(ee <= 0.0) << "SupportNitscheCondition " << Id() << ": DIRECTION must be nonzero" << std::endl;
        rP = outer_prod(e, e) / ee;
        return true;
    }

    // [[M_nt]]_C = M_nt(edge ending at C) - M_nt(edge starting at C): +1 if the own edge ends at the corner, else -1
    double SupportNitscheCondition::CornerOrientationSign() const
    {
        std::vector<double> spans_own;
        GetGeometry().GetGeometryParent(0).SpansLocalSpace(spans_own, 0);
        const double t_own = GetGeometry().IntegrationPoints()[0][0];
        return (std::abs(t_own - spans_own.front()) < std::abs(t_own - spans_own.back())) ? -1.0 : 1.0;
    }

    void SupportNitscheCondition::DeterminantOfJacobianInitial(
        const GeometryType& rGeometry,
        Vector& rDeterminantOfJacobian)
    {
        const IndexType nb_integration_points = rGeometry.IntegrationPointsNumber();
        if (rDeterminantOfJacobian.size() != nb_integration_points) {
            rDeterminantOfJacobian.resize(nb_integration_points, false);
        }

        const SizeType working_space_dimension = rGeometry.WorkingSpaceDimension();
        const SizeType local_space_dimension = rGeometry.LocalSpaceDimension();
        const SizeType number_of_nodes = rGeometry.PointsNumber();

        Matrix J = ZeroMatrix(working_space_dimension, local_space_dimension);
        for (IndexType point_number = 0; point_number < nb_integration_points; ++point_number)
        {
            const Matrix& r_DN_De = rGeometry.ShapeFunctionsLocalGradients()[point_number];
            J.clear();
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                const array_1d<double, 3>& r_coordinates = rGeometry[i].GetInitialPosition();
                for (IndexType k = 0; k < working_space_dimension; ++k) {
                    for (IndexType m = 0; m < local_space_dimension; ++m) {
                        J(k, m) += r_coordinates[k] * r_DN_De(i, m);
                    }
                }
            }

            array_1d<double, 3> local_tangent;
            GetGeometry().Calculate(LOCAL_TANGENT, local_tangent);

            array_1d<double, 3> a_1 = column(J, 0);
            array_1d<double, 3> a_2 = column(J, 1);

            rDeterminantOfJacobian[point_number] = norm_2(a_1 * local_tangent[0] + a_2 * local_tangent[1]);
        }
    }

    void SupportNitscheCondition::CalculateNitscheStabilizationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY
        MatrixType q_t3_unused;
        CalculateNitscheStabilizationMatrixSplit(rLeftHandSideMatrix, q_t3_unused, rCurrentProcessInfo);
        const SizeType mat_size = rLeftHandSideMatrix.size1();
        if (rRightHandSideVector.size() != mat_size) rRightHandSideVector.resize(mat_size, false);
        rRightHandSideVector = ZeroVector(mat_size);
        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateNitscheStabilizationMatrixT3(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY
        MatrixType q_t_hat_unused;
        CalculateNitscheStabilizationMatrixSplit(q_t_hat_unused, rLeftHandSideMatrix, rCurrentProcessInfo);
        const SizeType mat_size = rLeftHandSideMatrix.size1();
        if (rRightHandSideVector.size() != mat_size) rRightHandSideVector.resize(mat_size, false);
        rRightHandSideVector = ZeroVector(mat_size);
        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateNitscheStabilizationMatrixSplit(
        MatrixType& rQTHat,
        MatrixType& rQT3,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();

        const SizeType number_of_nodes = r_geometry.size();

        const SizeType mat_size = 3 * (number_of_nodes);

        if (rQTHat.size1() != mat_size) {
            rQTHat.resize(mat_size, mat_size, false);
        }
        noalias(rQTHat) = ZeroMatrix(mat_size, mat_size);
        if (rQT3.size1() != mat_size) {
            rQT3.resize(mat_size, mat_size, false);
        }
        noalias(rQT3) = ZeroMatrix(mat_size, mat_size);

        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry.IntegrationPoints();

        Vector determinant_jacobian_vector_initial(integration_points.size());
        DeterminantOfJacobianInitial(r_geometry, determinant_jacobian_vector_initial);

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);

        for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
        {
            const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[point_number];

            KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
            CalculateReferenceQuantities(point_number, kinematic_variables_reference, shape_functions_gradients_i);

            KinematicVariables kinematic_variables(
                r_geometry.WorkingSpaceDimension());
            CalculateKinematics(
                point_number,
                kinematic_variables,shape_functions_gradients_i, ConfigurationType::Current);

            ConstitutiveLaw::Parameters constitutive_law_parameters(
                r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
            ConstitutiveVariables constitutive_variables_membrane(3);
            ConstitutiveVariables constitutive_variables_curvature(3);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_reference,
                kinematic_variables,
                constitutive_variables_membrane,
                constitutive_variables_curvature,
                constitutive_law_parameters,
                ConstitutiveLaw::StressMeasure_PK2);

            array_1d<double, 3> prestress = ZeroVector(3);

            if(this->GetProperties().Has(PRESTRESS))
            {
                prestress = GetProperties().GetSubProperties().front()[PRESTRESS]*GetProperties().GetSubProperties().front()[THICKNESS];
            }
            array_1d<double, 3> transformed_prestress;

            Matrix T_pre = ZeroMatrix(3, 3);

            if (Has(LOCAL_PRESTRESS_AXIS_1))
            {
                CalculateTransformationPrestress(T_pre, kinematic_variables);
                transformed_prestress = prod(T_pre, prestress);
            }
            else
            {
                transformed_prestress = prestress;
            }

            constitutive_variables_membrane.StressVector += transformed_prestress;

            array_1d<double, 2> shear_curvilinear = ZeroVector(2);
            std::vector<array_1d<double, 2>> first_variation_shear_curvilinear;
            std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear;
            first_variation_shear_curvilinear.resize(mat_size);
            second_variation_shear_curvilinear.resize(mat_size);
            for(IndexType i = 0; i < mat_size; i++)
            {
                second_variation_shear_curvilinear[i].resize(mat_size);
                first_variation_shear_curvilinear[i] = ZeroVector(2);
                for(IndexType j = 0; j < mat_size; j++)
                {
                    second_variation_shear_curvilinear[i][j] = ZeroVector(2);
                }
            }
            double twisting_moment_gradient = 0.0;
            Vector first_variation_twisting_moment_gradient;
            Matrix second_variation_twisting_moment_gradient;
            CalculateVariationShearPK2(point_number, shear_curvilinear, first_variation_shear_curvilinear, second_variation_shear_curvilinear,
                                    twisting_moment_gradient, first_variation_twisting_moment_gradient, second_variation_twisting_moment_gradient,
                                    kinematic_variables_reference, kinematic_variables, constitutive_variables_curvature);

            array_1d<double, 4> mixed_curvature = ZeroVector(4);
            std::vector<array_1d<double, 4>> first_variation_mixed_curvature;
            std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature;
            first_variation_mixed_curvature.resize(mat_size);
            second_variation_mixed_curvature.resize(mat_size);
            for(IndexType i = 0; i < mat_size; i++)
            {
                second_variation_mixed_curvature[i].resize(mat_size);
                first_variation_mixed_curvature[i] = ZeroVector(4);
                for(IndexType j = 0; j < mat_size; j++)
                {
                    second_variation_mixed_curvature[i][j] = ZeroVector(4);
                }
            }
            CalculateVariationMixedCurvature(point_number, mixed_curvature, first_variation_mixed_curvature, second_variation_mixed_curvature,
                                            kinematic_variables, constitutive_variables_curvature);

            array_1d<double, 3> traction_vector;
            double traction2;

            CalculateTraction(point_number, traction_vector, traction2, shear_curvilinear, twisting_moment_gradient, mixed_curvature, kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane, constitutive_variables_curvature);

            Matrix first_variations_stress_covariant = ZeroMatrix(3, 3*number_of_nodes);

            CalculateFirstVariationStressCovariant(point_number, first_variations_stress_covariant, kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane);

            Matrix first_variations_traction = ZeroMatrix(3, 3*number_of_nodes);
            Vector first_variations_traction2;

            CalculateFirstVariationTraction(point_number, first_variations_traction, first_variations_traction2, traction2, first_variations_stress_covariant,
                                            first_variation_shear_curvilinear, first_variation_twisting_moment_gradient, mixed_curvature, first_variation_mixed_curvature,
                                            kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane, constitutive_variables_curvature);

            const double integration_weight = integration_points[point_number].Weight();
            const double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
            const double gammaTilde = 1.0;
            const double factor = 2.0 * integration_weight * determinant_jacobian * gammaTilde * gammaTilde;

            // |T|^2 = |T_hat|^2 + (T^3)^2 with T_hat = T - T^3 a3. 
            const SizeType n_dofs = 3 * number_of_nodes;
            const double dA = kinematic_variables.dA;
            Matrix first_variations_T_hat = first_variations_traction;
            for (IndexType r = 0; r < n_dofs; ++r)
            {
                const IndexType kr = r / 3;
                const IndexType dirr = r % 3;
                array_1d<double, 3> a1_r = ZeroVector(3);
                array_1d<double, 3> a2_r = ZeroVector(3);
                a1_r[dirr] = shape_functions_gradients_i(kr, 0);
                a2_r[dirr] = shape_functions_gradients_i(kr, 1);
                const array_1d<double, 3> tilde_a3_r = MathUtils<double>::CrossProduct(a1_r, kinematic_variables.a2) + MathUtils<double>::CrossProduct(kinematic_variables.a1, a2_r);
                const array_1d<double, 3> a3_r = (tilde_a3_r - kinematic_variables.a3 * inner_prod(kinematic_variables.a3, tilde_a3_r)) / dA;
                for (IndexType d = 0; d < 3; ++d)
                    first_variations_T_hat(d, r) -= kinematic_variables.a3[d] * first_variations_traction2[r] + a3_r[d] * traction2;
            }

            // component-wise condition: only the projected flux P T enters
            Matrix P_dir;
            const bool has_projection = GetDisplacementProjection(P_dir);
            double t3_weight = 1.0;
            if (has_projection) {
                const Matrix tmp = first_variations_T_hat;
                noalias(first_variations_T_hat) = prod(P_dir, tmp);
                t3_weight = inner_prod(kinematic_variables.a3, prod(P_dir, kinematic_variables.a3));
            }
            noalias(rQTHat) += factor * prod(trans(first_variations_T_hat), first_variations_T_hat);

            array_1d<double, 3> T_hat = traction_vector - traction2 * kinematic_variables.a3;
            if (has_projection) {
                const array_1d<double, 3> tmp = T_hat;
                noalias(T_hat) = prod(P_dir, tmp);
            }
            Matrix T_hat_second_variation = ZeroMatrix(n_dofs, n_dofs);
            CalculateSecondVariationTraction(point_number, T_hat_second_variation, traction2, first_variations_traction2, second_variation_shear_curvilinear,
                                            second_variation_twisting_moment_gradient, mixed_curvature, first_variation_mixed_curvature, second_variation_mixed_curvature,
                                            kinematic_variables, first_variations_stress_covariant, constitutive_variables_membrane,
                                            constitutive_variables_curvature, T_hat, false);
            noalias(rQTHat) += factor * T_hat_second_variation;

            const array_1d<double, 2>& n_cov = m_n_covariant_vector[point_number];
            for (IndexType i = 0; i < n_dofs; i++)
            {
                for (IndexType j = 0; j < n_dofs; j++)
                {
                    const double T3_ij = second_variation_shear_curvilinear[i][j][0] * n_cov[0]
                                       + second_variation_shear_curvilinear[i][j][1] * n_cov[1]
                                       + second_variation_twisting_moment_gradient(i, j);
                    rQT3(i, j) += t3_weight * factor * (first_variations_traction2[i] * first_variations_traction2[j] + traction2 * T3_ij);
                }
            }
        }
        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateNitscheStabilizationRotationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();

        const SizeType number_of_nodes = r_geometry.size();

        const SizeType mat_size = 3 * (number_of_nodes);

        if (rLeftHandSideMatrix.size1() != mat_size) {
            rLeftHandSideMatrix.resize(mat_size, mat_size, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);

        if (rRightHandSideVector.size() != mat_size) {
                rRightHandSideVector.resize(mat_size, false);
            }
            rRightHandSideVector = ZeroVector(mat_size);
     
        const GeometryType::IntegrationPointsArrayType& integration_points = r_geometry.IntegrationPoints();

        Vector determinant_jacobian_vector_initial(integration_points.size());
        DeterminantOfJacobianInitial(r_geometry, determinant_jacobian_vector_initial);

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);

        for (IndexType point_number = 0; point_number < integration_points.size(); point_number++)
        {
            const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[point_number];

            KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
            CalculateReferenceQuantities(point_number, kinematic_variables_reference, shape_functions_gradients_i);

            KinematicVariables kinematic_variables(
                r_geometry.WorkingSpaceDimension());
            CalculateKinematics(
                point_number,
                kinematic_variables,shape_functions_gradients_i, ConfigurationType::Current);
            
            ConstitutiveLaw::Parameters constitutive_law_parameters(
                r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
            ConstitutiveVariables constitutive_variables_membrane(3);
            ConstitutiveVariables constitutive_variables_curvature(3);

            CalculateConstitutiveVariables(
                point_number,
                kinematic_variables_reference,
                kinematic_variables,
                constitutive_variables_membrane,
                constitutive_variables_curvature,
                constitutive_law_parameters,
                ConstitutiveLaw::StressMeasure_PK2);

            array_1d<double, 3> prestress = ZeroVector(3);
            
            if(this->GetProperties().Has(PRESTRESS))
            {
                prestress = GetProperties().GetSubProperties().front()[PRESTRESS]*GetProperties().GetSubProperties().front()[THICKNESS];
            }
            array_1d<double, 3> transformed_prestress;

            Matrix T_pre = ZeroMatrix(3, 3);

            if (Has(LOCAL_PRESTRESS_AXIS_1))
            {
                CalculateTransformationPrestress(T_pre, kinematic_variables);
                transformed_prestress = prod(T_pre, prestress);
            }
            else
            {
                transformed_prestress = prestress;
            }
            
            constitutive_variables_membrane.StressVector += transformed_prestress;
            
            // Normal bending moment M_nn and its variations (as in CalculateAll)
            double moment_T2 = 0.0;
            Vector first_variations_moment_T2 = ZeroVector(mat_size);
            Matrix second_variations_moment_T2 = ZeroMatrix(mat_size, mat_size);
            CalculateMomentT2WithVariations(point_number, moment_T2, first_variations_moment_T2, second_variations_moment_T2,
                                            kinematic_variables, constitutive_variables_curvature);

            const double integration_weight = integration_points[point_number].Weight();
            const double determinant_jacobian = determinant_jacobian_vector_initial[point_number];
            // Hessian of M_nn^2: 2 (M_nn,r M_nn,s + M_nn M_nn,rs)
            for (IndexType i = 0; i < mat_size; ++i)
            {
                for (IndexType j = 0; j < mat_size; ++j)
                {
                    rLeftHandSideMatrix(i, j) += 2.0 * (first_variations_moment_T2(i) * first_variations_moment_T2(j) + moment_T2 * second_variations_moment_T2(i, j))
                        * integration_weight * determinant_jacobian;
                }
            }
        }
        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateTraction(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rTraction,
        double& rTraction2,
        array_1d<double, 2> rShear,
        const double TwistingMomentGradient,
        array_1d<double, 4>& rMixedCurvature,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        // covariant components of the stresses and moments
        array_1d<double, 3> stress_vector_covariant;
        array_1d<double, 3> moment_vector_covariant;
        array_1d<double, 2> n_covariant_vector;
        array_1d<double, 2> t_covariant_vector;
        array_1d<double, 2> t_contravariant_vector;

        stress_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
        moment_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);
        n_covariant_vector = m_n_covariant_vector[IntegrationPointIndex];
        t_covariant_vector = m_t_covariant_vector[IntegrationPointIndex];
        t_contravariant_vector = m_t_contravariant_vector[IntegrationPointIndex];

        Matrix Palphabeta = ZeroMatrix(3, 3);
        Palphabeta(0,0) = stress_vector_covariant[0];
        Palphabeta(1,1) = stress_vector_covariant[1];
        Palphabeta(0,1) = stress_vector_covariant[2];
        Palphabeta(1,0) = Palphabeta(0,1);
        Palphabeta(0,2) = rShear[0];
        Palphabeta(1,2) = rShear[1];
        Palphabeta(2,0) = rShear[0];
        Palphabeta(2,1) = rShear[1];

        Matrix Malphabeta = ZeroMatrix(2, 2);
        Malphabeta(0,0) = moment_vector_covariant[0];
        Malphabeta(1,1) = moment_vector_covariant[1];
        Malphabeta(0,1) = moment_vector_covariant[2];
        Malphabeta(1,0) = Malphabeta(0,1);

        // Ersatz force: membrane force N^{ab} n_b, bending correction -b^a_g M^{gb} n_b and twisting part -M_nt b^a_g t^g, with
        // reference components n_a, t_a, t^a
        double traction_0_membrane = Palphabeta(0,0)*n_covariant_vector[0]+Palphabeta(0,1)*n_covariant_vector[1];
        double traction_1_membrane = Palphabeta(1,0)*n_covariant_vector[0]+Palphabeta(1,1)*n_covariant_vector[1];

        double traction_0_rest = - Malphabeta(0,0)*n_covariant_vector[0]*rMixedCurvature[0]
                          - Malphabeta(0,1)*n_covariant_vector[1]*rMixedCurvature[0]
                          - Malphabeta(1,0)*n_covariant_vector[0]*rMixedCurvature[2]
                          - Malphabeta(1,1)*n_covariant_vector[1]*rMixedCurvature[2];
        double traction_1_rest = - Malphabeta(0,0)*n_covariant_vector[0]*rMixedCurvature[3]
                          - Malphabeta(0,1)*n_covariant_vector[1]*rMixedCurvature[3]
                          - Malphabeta(1,0)*n_covariant_vector[0]*rMixedCurvature[1]
                          - Malphabeta(1,1)*n_covariant_vector[1]*rMixedCurvature[1];
        double traction_2 = Palphabeta(2,0)*n_covariant_vector[0]+Palphabeta(2,1)*n_covariant_vector[1] + TwistingMomentGradient;

        const double Mt1 = Malphabeta(0,0)*t_covariant_vector[0] + Malphabeta(0,1)*t_covariant_vector[1]; // M^{1b} t_b
        const double Mt2 = Malphabeta(1,0)*t_covariant_vector[0] + Malphabeta(1,1)*t_covariant_vector[1]; // M^{2b} t_b
        double Mnt = n_covariant_vector[0]*Mt1 + n_covariant_vector[1]*Mt2;

        const double b1t = rMixedCurvature[0]*t_contravariant_vector[0] + rMixedCurvature[2]*t_contravariant_vector[1]; // b^1_1 t^1 + b^1_2 t^2
        const double b2t = rMixedCurvature[3]*t_contravariant_vector[0] + rMixedCurvature[1]*t_contravariant_vector[1]; // b^2_1 t^1 + b^2_2 t^2

        traction_0_rest += -Mnt * b1t;
        traction_1_rest += -Mnt * b2t;

        // T = T^a a_a + T^3 a3 with the current base vectors
        rTraction[0] = rActualKinematic.a1[0]*traction_0_membrane + rActualKinematic.a2[0]*traction_1_membrane
                     + rActualKinematic.a1[0]*traction_0_rest + rActualKinematic.a2[0]*traction_1_rest + rActualKinematic.a3[0]*traction_2;
        rTraction[1] = rActualKinematic.a1[1]*traction_0_membrane + rActualKinematic.a2[1]*traction_1_membrane
                     + rActualKinematic.a1[1]*traction_0_rest + rActualKinematic.a2[1]*traction_1_rest + rActualKinematic.a3[1]*traction_2;
        rTraction[2] = rActualKinematic.a1[2]*traction_0_membrane + rActualKinematic.a2[2]*traction_1_membrane
                     + rActualKinematic.a1[2]*traction_0_rest + rActualKinematic.a2[2]*traction_1_rest + rActualKinematic.a3[2]*traction_2;
        rTraction2 = traction_2;
    }

    void SupportNitscheCondition::CalculateFirstVariationStressCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationStressCovariant,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        // first variation of the Green-Lagrange strain
        Matrix dE_cartesian = ZeroMatrix(3, mat_size);
        Matrix T_patch = ZeroMatrix(3, 3);

        T_patch = m_T_vector[IntegrationPointIndex];

        for (IndexType r = 0; r < mat_size; r++)
        {
            IndexType kr = r / 3;
            IndexType dirr = r % 3;

            array_1d<double, 3> dE_curvilinear;
            dE_curvilinear[0] = r_DN_De(kr, 0)*rActualKinematic.a1(dirr);
            dE_curvilinear[1] = r_DN_De(kr, 1)*rActualKinematic.a2(dirr);
            dE_curvilinear[2] = 0.5*(r_DN_De(kr, 0)*rActualKinematic.a2(dirr) + rActualKinematic.a1(dirr)*r_DN_De(kr, 1));

            dE_cartesian(0, r) = T_patch(0, 0)*dE_curvilinear[0] + T_patch(0, 1)*dE_curvilinear[1] + T_patch(0, 2)*dE_curvilinear[2];
            dE_cartesian(1, r) = T_patch(1, 0)*dE_curvilinear[0] + T_patch(1, 1)*dE_curvilinear[1] + T_patch(1, 2)*dE_curvilinear[2];
            dE_cartesian(2, r) = T_patch(2, 0)*dE_curvilinear[0] + T_patch(2, 1)*dE_curvilinear[1] + T_patch(2, 2)*dE_curvilinear[2];
        }

        // local cartesian components
        Matrix first_variations_stress_cartesian = ZeroMatrix(3, mat_size);
        first_variations_stress_cartesian = prod(rThisConstitutiveVariablesMembrane.ConstitutiveMatrix,dE_cartesian);

        // covariant components
        rFirstVariationStressCovariant = prod(m_T_hat_vector[IntegrationPointIndex], first_variations_stress_cartesian);
    }

    void SupportNitscheCondition::CalculateFirstVariationTraction(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationTraction,
        Vector& rFirstVariationTraction2,
        const double Traction2,
        Matrix& rFirstVariationStressCovariant,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        const Vector& rFirstVariationTwistingMomentGradient,
        const array_1d<double, 4>& rMixedCurvature,
        const std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);

        array_1d<double, 2> n_covariant_vector = m_n_covariant_vector[IntegrationPointIndex];
        array_1d<double, 2> t_covariant_vector = m_t_covariant_vector[IntegrationPointIndex];
        array_1d<double, 2> t_contravariant_vector = m_t_contravariant_vector[IntegrationPointIndex];

        // membrane: N^{ab}_{,r} n_b a_a + N^{ab} n_b a_{a,r} (current base vectors)
        Matrix n_a = ZeroMatrix(3, 3);

        for (IndexType r = 0; r < 3; r++)
        {
            n_a (r, 0) = rActualKinematic.a1[r] * n_covariant_vector[0];
            n_a (r, 1) = rActualKinematic.a2[r] * n_covariant_vector[1];
            n_a (r, 2) = rActualKinematic.a1[r] * n_covariant_vector[1] + rActualKinematic.a2[r] * n_covariant_vector[0];
        }

        rFirstVariationTraction = prod(n_a, rFirstVariationStressCovariant);

        {
            const array_1d<double, 3> stress_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.StressVector);
            const double Nn1 = n_covariant_vector[0]*stress_vector_covariant[0] + n_covariant_vector[1]*stress_vector_covariant[2];
            const double Nn2 = n_covariant_vector[1]*stress_vector_covariant[1] + n_covariant_vector[0]*stress_vector_covariant[2];
            for (IndexType r = 0; r < mat_size; r++)
            {
                const IndexType kr = r / 3;
                const IndexType dirr = r % 3;
                rFirstVariationTraction(dirr, r) += r_DN_De(kr, 0) * Nn1 + r_DN_De(kr, 1) * Nn2;
            }
        }

        // out-of-plane part: (T^3 a3),r = T^3,r a3 + T^3 a3,r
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

        // T^3 * a3,r, a3,r = (a3~,r - a3 (a3.a3~,r)) / |a3~|, a3~,r = a1,r x a2 + a1 x a2,r
        const double dA = rActualKinematic.dA;
        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            array_1d<double, 3> a1_r = ZeroVector(3);
            array_1d<double, 3> a2_r = ZeroVector(3);
            a1_r[dirr] = r_DN_De(kr, 0);
            a2_r[dirr] = r_DN_De(kr, 1);
            const array_1d<double, 3> tilde_a3_r = MathUtils<double>::CrossProduct(a1_r, rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1, a2_r);
            const array_1d<double, 3> a3_r = (tilde_a3_r - rActualKinematic.a3 * inner_prod(rActualKinematic.a3, tilde_a3_r)) / dA;
            for (IndexType d = 0; d < 3; d++)
                rFirstVariationTraction(d, r) += a3_r[d] * Traction2;
        }

        // T^3,r, also used in CalculateSecondVariationTraction
        if (rFirstVariationTraction2.size() != mat_size)
            rFirstVariationTraction2.resize(mat_size, false);
        for (IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationTraction2[r] = n_covariant_vector[0]*rFirstVariationShear[r][0]
                                        + n_covariant_vector[1]*rFirstVariationShear[r][1]
                                        + rFirstVariationTwistingMomentGradient[r];
        }

        array_1d<double, 3> moment_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);

        // bending and twisting part: (T^a a_a),r = T^a_,r a_a + T^a a_a,r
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

        const double b1t = b11 * t_contravariant_vector[0] + b12 * t_contravariant_vector[1]; // b^1_1 t^1 + b^1_2 t^2
        const double b2t = b21 * t_contravariant_vector[0] + b22 * t_contravariant_vector[1]; // b^2_1 t^1 + b^2_2 t^2

        const double bending_T1 = -(b11 * Mn1 + b12 * Mn2);
        const double bending_T2 = -(b21 * Mn1 + b22 * Mn2);

        const double twisting_T1 = -Mnt * b1t;
        const double twisting_T2 = -Mnt * b2t;

        Matrix first_variations_moment_covariant = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, first_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature);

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

            // (bending + twisting part) * a_a,r
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            rFirstVariationTraction(dirr, r) += r_DN_De(kr, 0) * (bending_T1 + twisting_T1) + r_DN_De(kr, 1) * (bending_T2 + twisting_T2);
        }
    }

    void SupportNitscheCondition::CalculateSecondVariationTraction(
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
        const Matrix& rFirstVariationStressCovariant,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const array_1d<double, 3>& rGap,
        const bool IncludeOutOfPlane)
    {
        const auto& r_geometry = GetGeometry();
        const SizeType mat_size = 3 * r_geometry.size();
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(IntegrationPointIndex);
        const array_1d<double, 2> n_covariant_vector = m_n_covariant_vector[IntegrationPointIndex];

        // membrane: T_m = N^{ab} n_b a_a, with N from the Green-Lagrange strain
        Matrix n_a = ZeroMatrix(3, 3);
        for (IndexType d = 0; d < 3; d++)
        {
            n_a(d, 0) = rActualKinematic.a1[d] * n_covariant_vector[0];
            n_a(d, 1) = rActualKinematic.a2[d] * n_covariant_vector[1];
            n_a(d, 2) = rActualKinematic.a1[d] * n_covariant_vector[1] + rActualKinematic.a2[d] * n_covariant_vector[0];
        }
        Matrix Pi = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesMembrane.ConstitutiveMatrix);
        Pi = prod(Pi, m_T_vector[IntegrationPointIndex]);
        Pi = prod(n_a, Pi);
        const array_1d<double, 3> pi_g = prod(trans(Pi), rGap);

        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            const double dN1_r = rFirstVariationStressCovariant(0, r) * n_covariant_vector[0] + rFirstVariationStressCovariant(2, r) * n_covariant_vector[1];
            const double dN2_r = rFirstVariationStressCovariant(2, r) * n_covariant_vector[0] + rFirstVariationStressCovariant(1, r) * n_covariant_vector[1];
            const double a1r_g = r_DN_De(kr, 0) * rGap[dirr];
            const double a2r_g = r_DN_De(kr, 1) * rGap[dirr];
            for (IndexType s = 0; s < mat_size; s++)
            {
                const IndexType ks = s / 3;
                const IndexType dirs = s % 3;
                const double dN1_s = rFirstVariationStressCovariant(0, s) * n_covariant_vector[0] + rFirstVariationStressCovariant(2, s) * n_covariant_vector[1];
                const double dN2_s = rFirstVariationStressCovariant(2, s) * n_covariant_vector[0] + rFirstVariationStressCovariant(1, s) * n_covariant_vector[1];
                const double a1s_g = r_DN_De(ks, 0) * rGap[dirs];
                const double a2s_g = r_DN_De(ks, 1) * rGap[dirs];

                if (dirr == dirs)
                {
                    const double E11_rs = r_DN_De(kr, 0) * r_DN_De(ks, 0);
                    const double E22_rs = r_DN_De(kr, 1) * r_DN_De(ks, 1);
                    const double E12_rs = 0.5 * (r_DN_De(kr, 0) * r_DN_De(ks, 1) + r_DN_De(ks, 0) * r_DN_De(kr, 1));
                    rSecondVariationTraction(r, s) += pi_g[0] * E11_rs + pi_g[1] * E22_rs + pi_g[2] * E12_rs;
                }
                rSecondVariationTraction(r, s) += dN1_r * a1s_g + dN2_r * a2s_g + dN1_s * a1r_g + dN2_s * a2r_g;
            }
        }
        // bending correction and twisting part: T_b = T^a_b a_a 
        {
            const array_1d<double, 2> t_covariant_vector = m_t_covariant_vector[IntegrationPointIndex];
            const array_1d<double, 2> t_contravariant_vector = m_t_contravariant_vector[IntegrationPointIndex];
            const array_1d<double, 3> moment_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], rThisConstitutiveVariablesCurvature.StressVector);

            const double M11 = moment_vector_covariant[0];
            const double M22 = moment_vector_covariant[1];
            const double M12 = moment_vector_covariant[2];
            const double b11 = rMixedCurvature[0];
            const double b22 = rMixedCurvature[1];
            const double b12 = rMixedCurvature[2];
            const double b21 = rMixedCurvature[3];

            const double Mn1 = M11 * n_covariant_vector[0] + M12 * n_covariant_vector[1];
            const double Mn2 = M12 * n_covariant_vector[0] + M22 * n_covariant_vector[1];
            const double Mt1 = M11 * t_covariant_vector[0] + M12 * t_covariant_vector[1];
            const double Mt2 = M12 * t_covariant_vector[0] + M22 * t_covariant_vector[1];
            double Mnt = n_covariant_vector[0] * Mt1 + n_covariant_vector[1] * Mt2;
            const double b1t = b11 * t_contravariant_vector[0] + b12 * t_contravariant_vector[1];
            const double b2t = b21 * t_contravariant_vector[0] + b22 * t_contravariant_vector[1];

            Matrix first_variations_moment_covariant = ZeroMatrix(3, mat_size);
            CalculateFirstVariationMomentCovariant(IntegrationPointIndex, first_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature);
            std::vector<std::vector<array_1d<double, 3>>> second_variations_moment_covariant;
            CalculateSecondVariationMomentCovariant(IntegrationPointIndex, second_variations_moment_covariant, rActualKinematic, rThisConstitutiveVariablesCurvature);

            Vector dMn1(mat_size), dMn2(mat_size), dMnt(mat_size), db1t(mat_size), db2t(mat_size);
            Vector T1_r(mat_size), T2_r(mat_size), a1r_g(mat_size), a2r_g(mat_size);
            for (IndexType r = 0; r < mat_size; r++)
            {
                const double dM11 = first_variations_moment_covariant(0, r);
                const double dM22 = first_variations_moment_covariant(1, r);
                const double dM12 = first_variations_moment_covariant(2, r);
                dMn1[r] = dM11 * n_covariant_vector[0] + dM12 * n_covariant_vector[1];
                dMn2[r] = dM12 * n_covariant_vector[0] + dM22 * n_covariant_vector[1];
                dMnt[r] = n_covariant_vector[0] * (dM11 * t_covariant_vector[0] + dM12 * t_covariant_vector[1])
                        + n_covariant_vector[1] * (dM12 * t_covariant_vector[0] + dM22 * t_covariant_vector[1]);
                const array_1d<double, 4>& db = rFirstVariationMixedCurvature[r];
                db1t[r] = db[0] * t_contravariant_vector[0] + db[2] * t_contravariant_vector[1];
                db2t[r] = db[3] * t_contravariant_vector[0] + db[1] * t_contravariant_vector[1];
                T1_r[r] = -(db[0] * Mn1 + db[2] * Mn2) - (b11 * dMn1[r] + b12 * dMn2[r]) - (dMnt[r] * b1t + Mnt * db1t[r]);
                T2_r[r] = -(db[3] * Mn1 + db[1] * Mn2) - (b21 * dMn1[r] + b22 * dMn2[r]) - (dMnt[r] * b2t + Mnt * db2t[r]);
                const IndexType kr = r / 3;
                const IndexType dirr = r % 3;
                a1r_g[r] = r_DN_De(kr, 0) * rGap[dirr];
                a2r_g[r] = r_DN_De(kr, 1) * rGap[dirr];
            }
            const double a1_g = inner_prod(rActualKinematic.a1, rGap);
            const double a2_g = inner_prod(rActualKinematic.a2, rGap);

            for (IndexType r = 0; r < mat_size; r++)
            {
                for (IndexType s = 0; s < mat_size; s++)
                {
                    const array_1d<double, 4>& db_rs = rSecondVariationMixedCurvature[r][s];
                    const array_1d<double, 4>& db_r = rFirstVariationMixedCurvature[r];
                    const array_1d<double, 4>& db_s = rFirstVariationMixedCurvature[s];
                    const array_1d<double, 3>& dM_rs = second_variations_moment_covariant[r][s];
                    const double dMn1_rs = dM_rs[0] * n_covariant_vector[0] + dM_rs[2] * n_covariant_vector[1];
                    const double dMn2_rs = dM_rs[2] * n_covariant_vector[0] + dM_rs[1] * n_covariant_vector[1];
                    double dMnt_rs = n_covariant_vector[0] * (dM_rs[0] * t_covariant_vector[0] + dM_rs[2] * t_covariant_vector[1])
                                         + n_covariant_vector[1] * (dM_rs[2] * t_covariant_vector[0] + dM_rs[1] * t_covariant_vector[1]);
                    const double db1t_rs = db_rs[0] * t_contravariant_vector[0] + db_rs[2] * t_contravariant_vector[1];
                    const double db2t_rs = db_rs[3] * t_contravariant_vector[0] + db_rs[1] * t_contravariant_vector[1];

                    const double T1_rs = -(db_rs[0] * Mn1 + db_rs[2] * Mn2)
                                         - (db_r[0] * dMn1[s] + db_r[2] * dMn2[s])
                                         - (db_s[0] * dMn1[r] + db_s[2] * dMn2[r])
                                         - (b11 * dMn1_rs + b12 * dMn2_rs)
                                         - (dMnt_rs * b1t + dMnt[r] * db1t[s] + dMnt[s] * db1t[r] + Mnt * db1t_rs);
                    const double T2_rs = -(db_rs[3] * Mn1 + db_rs[1] * Mn2)
                                         - (db_r[3] * dMn1[s] + db_r[1] * dMn2[s])
                                         - (db_s[3] * dMn1[r] + db_s[1] * dMn2[r])
                                         - (b21 * dMn1_rs + b22 * dMn2_rs)
                                         - (dMnt_rs * b2t + dMnt[r] * db2t[s] + dMnt[s] * db2t[r] + Mnt * db2t_rs);

                    rSecondVariationTraction(r, s) += T1_rs * a1_g + T2_rs * a2_g
                                                    + T1_r[r] * a1r_g[s] + T1_r[s] * a1r_g[r]
                                                    + T2_r[r] * a2r_g[s] + T2_r[s] * a2r_g[r];
                }
            }
        }

        // out-of-plane: T^3 a3 with the current a3.
        // (T^3 a3),rs . g = T^3,rs (a3.g) + T^3,r (a3,s.g) + T^3,s (a3,r.g) + T^3 (a3,rs.g)
        if (!IncludeOutOfPlane)
            return;

        const double dA = rActualKinematic.dA;
        const double a3_dot_g = inner_prod(rActualKinematic.a3, rGap);
        std::vector<array_1d<double, 3>> a1_r_vec(mat_size), a2_r_vec(mat_size), tilde_a3_r(mat_size), a3_r(mat_size);
        std::vector<double> bar_a3_r(mat_size);
        for (IndexType r = 0; r < mat_size; r++)
        {
            const IndexType kr = r / 3;
            const IndexType dirr = r % 3;
            a1_r_vec[r] = ZeroVector(3);
            a2_r_vec[r] = ZeroVector(3);
            a1_r_vec[r][dirr] = r_DN_De(kr, 0);
            a2_r_vec[r][dirr] = r_DN_De(kr, 1);
            tilde_a3_r[r] = MathUtils<double>::CrossProduct(a1_r_vec[r], rActualKinematic.a2) + MathUtils<double>::CrossProduct(rActualKinematic.a1, a2_r_vec[r]);
            bar_a3_r[r] = inner_prod(rActualKinematic.a3, tilde_a3_r[r]);
            a3_r[r] = tilde_a3_r[r] / dA - rActualKinematic.a3 * bar_a3_r[r] / dA;
        }

        for (IndexType r = 0; r < mat_size; r++)
        {
            for (IndexType s = 0; s < mat_size; s++)
            {
                const double T3_rs = rSecondVariationShear[r][s][0] * n_covariant_vector[0]
                                   + rSecondVariationShear[r][s][1] * n_covariant_vector[1]
                                   + rSecondVariationTwistingMomentGradient(r, s);

                const array_1d<double, 3> tilde_a3_rs = MathUtils<double>::CrossProduct(a1_r_vec[r], a2_r_vec[s]) + MathUtils<double>::CrossProduct(a1_r_vec[s], a2_r_vec[r]);
                const double bar_a3_rs = inner_prod(a3_r[s], tilde_a3_r[r]) + inner_prod(rActualKinematic.a3, tilde_a3_rs);
                const array_1d<double, 3> a3_rs = (tilde_a3_rs * dA - bar_a3_r[s] * tilde_a3_r[r]) / (dA * dA)
                                                - (bar_a3_rs * rActualKinematic.a3_tilde + bar_a3_r[r] * tilde_a3_r[s]) / (dA * dA)
                                                + 2.0 * bar_a3_r[r] * bar_a3_r[s] * rActualKinematic.a3_tilde / (dA * dA * dA);

                rSecondVariationTraction(r, s) += T3_rs * a3_dot_g
                                                + rFirstVariationTraction2[r] * inner_prod(a3_r[s], rGap)
                                                + rFirstVariationTraction2[s] * inner_prod(a3_r[r], rGap)
                                                + Traction2 * inner_prod(a3_rs, rGap);
            }
        }
    }

    void SupportNitscheCondition::CalculateFirstVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature)
    {
        const auto& r_geometry = GetGeometry();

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
        CalculateHessian(H, r_geometry.ShapeFunctionDerivatives(2, IntegrationPointIndex));

        // first variation of the curvature
        Matrix dK_curvilinear = ZeroMatrix(3, mat_size);
        Matrix dK_cartesian = ZeroMatrix(3, mat_size);
        Matrix T_patch = ZeroMatrix(3, 3);

        T_patch = m_T_vector[IntegrationPointIndex];

        for (IndexType i = 0; i < number_of_control_points; i++)
        {
            IndexType index = 3 * i;
            da3(0, 0) = 0;
            da3(0, 1) = -r_DN_De(i, 0) * rActualKinematic.a2[2] + r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(0, 2) = r_DN_De(i, 0) * rActualKinematic.a2[1] - r_DN_De(i, 1) * rActualKinematic.a1[1];

            da3(1, 0) = r_DN_De(i, 0) * rActualKinematic.a2[2] - r_DN_De(i, 1) * rActualKinematic.a1[2];
            da3(1, 1) = 0;
            da3(1, 2) = -r_DN_De(i, 0) * rActualKinematic.a2[0] + r_DN_De(i, 1) * rActualKinematic.a1[0];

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

            // [K11, K22, K12] in curvilinear components
            dK_curvilinear(0, index) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[0] + H(0, 0) * dn(0, 0) + H(1, 0) * dn(0, 1) + H(2, 0) * dn(0, 2));
            dK_curvilinear(0, index + 1) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[1] + H(0, 0) * dn(1, 0) + H(1, 0) * dn(1, 1) + H(2, 0) * dn(1, 2));
            dK_curvilinear(0, index + 2) = 0 - (r_DDN_DDe(i, 0) * rActualKinematic.a3[2] + H(0, 0) * dn(2, 0) + H(1, 0) * dn(2, 1) + H(2, 0) * dn(2, 2));

            dK_curvilinear(1, index) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[0] + H(0, 1) * dn(0, 0) + H(1, 1) * dn(0, 1) + H(2, 1) * dn(0, 2));
            dK_curvilinear(1, index + 1) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[1] + H(0, 1) * dn(1, 0) + H(1, 1) * dn(1, 1) + H(2, 1) * dn(1, 2));
            dK_curvilinear(1, index + 2) = 0 - (r_DDN_DDe(i, 2) * rActualKinematic.a3[2] + H(0, 1) * dn(2, 0) + H(1, 1) * dn(2, 1) + H(2, 1) * dn(2, 2));

            dK_curvilinear(2, index) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[0] + H(0, 2) * dn(0, 0) + H(1, 2) * dn(0, 1) + H(2, 2) * dn(0, 2));
            dK_curvilinear(2, index + 1) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[1] + H(0, 2) * dn(1, 0) + H(1, 2) * dn(1, 1) + H(2, 2) * dn(1, 2));
            dK_curvilinear(2, index + 2) = 0 - (r_DDN_DDe(i, 1) * rActualKinematic.a3[2] + H(0, 2) * dn(2, 0) + H(1, 2) * dn(2, 1) + H(2, 2) * dn(2, 2));
        }

        noalias(dK_cartesian) = prod(T_patch, dK_curvilinear);

        // local cartesian components
        Matrix first_variations_moment_cartesian = ZeroMatrix(3, mat_size);
        first_variations_moment_cartesian = prod(rThisConstitutiveVariablesCurvature.ConstitutiveMatrix,dK_cartesian);

        // covariant components
        rFirstVariationMomentCovariant = prod(m_T_hat_vector[IntegrationPointIndex], first_variations_moment_cartesian);
    }

    void SupportNitscheCondition::CalculateRotationalShapeFunctions(
        IndexType IntegrationPointIndex,
        Vector &phi_r, 
        Matrix &phi_rs, 
        array_1d<double, 2> &diff_phi)
    {
        array_1d<double, 3> local_tangent_support;
        GetGeometry().Calculate(LOCAL_TANGENT, local_tangent_support);

        const IntegrationMethod integration_method_support = GetGeometry().GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients_support = GetGeometry().ShapeFunctionsLocalGradients(integration_method_support);
        const Matrix& shape_functions_gradients_support = r_shape_functions_gradients_support(IntegrationPointIndex);

        const SizeType number_of_nodes_support = GetGeometry().size();

        Vector phi_r_support = ZeroVector(number_of_nodes_support * 3);
        Matrix phi_rs_support = ZeroMatrix(number_of_nodes_support * 3, number_of_nodes_support * 3);
        array_1d<double, 2> phi_support;
        array_1d<double, 3> trim_tangents_support;

        CalculateRotation(IntegrationPointIndex, shape_functions_gradients_support, phi_r_support, phi_rs_support, phi_support, trim_tangents_support, local_tangent_support);

        const double target_rotation = Has(TARGET_ROTATION) ? GetValue(TARGET_ROTATION) : 0.0;
        diff_phi = phi_support;
        diff_phi(0) -= target_rotation;
        
        for (IndexType i = 0; i < phi_r_support.size(); i++)
        {
            phi_r(i) = phi_r_support(i);
        }

        for (IndexType i = 0; i < phi_rs_support.size1(); i++)
        {
            for (IndexType j = 0; j < phi_rs_support.size2(); j++)
            {
                phi_rs(i, j) = phi_rs_support(i, j);
            }
        }
    } 

    void SupportNitscheCondition::CalculateRotation(
        IndexType IntegrationPointIndex,
        const Matrix &rShapeFunctionGradientValues,
        Vector &phi_r,
        Matrix &phi_rs,
        array_1d<double, 2> &phi,
        array_1d<double, 3> &trim_tangent,
        const Vector &local_tangent)
    {
        KRATOS_TRY

        const SizeType number_of_points = rShapeFunctionGradientValues.size1();
        
        // reference base vectors
        Vector g10 = ZeroVector(3);
        Vector g20 = ZeroVector(3);
        Vector g30 = ZeroVector(3);

        for (SizeType i = 0; i < GetGeometry().size(); ++i){
            g10[0] += (GetGeometry().GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 0);
            g10[1] += (GetGeometry().GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 0);
            g10[2] += (GetGeometry().GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 0);

            g20[0] += (GetGeometry().GetPoint( i ).X0()) * rShapeFunctionGradientValues(i, 1);
            g20[1] += (GetGeometry().GetPoint( i ).Y0()) * rShapeFunctionGradientValues(i, 1);
            g20[2] += (GetGeometry().GetPoint( i ).Z0()) * rShapeFunctionGradientValues(i, 1);

            MathUtils<double>::CrossProduct(g30, g10, g20);
            g30 = g30 / norm_2(g30);
        }
    
        // current base vectors
        array_1d<double, 3> g1, g2, g3;
        Matrix J;

        GetGeometry().Jacobian(J, IntegrationPointIndex);

        g1 = column(J, 0);
        g2 = column(J, 1);

        MathUtils<double>::CrossProduct(g3, g1, g2);
        g3 = g3 / norm_2(g3);

        // tangent T2 and conormal T1 of the boundary
        array_1d<double, 3> T1, T2;
        T2 = local_tangent[0] * g10 + local_tangent[1] * g20;
        trim_tangent = T2;
        MathUtils<double>::CrossProduct(T1, T2, g30);
        T2 = T2 / norm_2(T2);
        T1 = T1 / norm_2(T1);

        // rotation of a3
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

        // variation of a3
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

                array_1d<double, 3> a1_r = ZeroVector(3);
                array_1d<double, 3> a2_r = ZeroVector(3);

                a1_r(i) = rShapeFunctionGradientValues(n, 0);
                a2_r(i) = rShapeFunctionGradientValues(n, 1);
                
                array_1d<double, 3> a1_r__g2, g1__a2_r = ZeroVector(3);
                MathUtils<double>::CrossProduct(a1_r__g2, a1_r, g2);
                MathUtils<double>::CrossProduct(g1__a2_r, g1, a2_r);

                tilde_3_r[nb_dof] = a1_r__g2 + g1__a2_r;
                line_t3_r[nb_dof] = inner_prod(t3, tilde_3_r[nb_dof]);
                t3_r[nb_dof] = tilde_3_r[nb_dof] / length_t3 - line_t3_r[nb_dof] * t3 / length_t3;

                MathUtils<double>::CrossProduct(sinus_omega_r[nb_dof], g30, t3_r[nb_dof]);
                phi_r(nb_dof) = 1.0 / sqrt(1.0 - pow(sinus_omega(0), 2))*inner_prod(sinus_omega_r[nb_dof], T2);
            }
        }

        for (IndexType n = 0; n < number_of_points; n++)
        {
            for (IndexType i = 0; i < 3; i++)
            {
                int nb_dof_n = n * 3 + i;
                
                array_1d<double, 3> a1_r_n = ZeroVector(3);
                array_1d<double, 3> a2_r_n = ZeroVector(3);

                a1_r_n(i) = rShapeFunctionGradientValues(n, 0);
                a2_r_n(i) = rShapeFunctionGradientValues(n, 1);

                for (IndexType m = 0; m < number_of_points; m++)
                {
                    for (IndexType j = 0; j < 3; j++)
                    {
                        int nb_dof_m = m * 3 + j;

                        array_1d<double, 3> a1_r_m = ZeroVector(3);
                        array_1d<double, 3> a2_r_m = ZeroVector(3);

                        a1_r_m(j) = rShapeFunctionGradientValues(m, 0);
                        a2_r_m(j) = rShapeFunctionGradientValues(m, 1);

                        array_1d<double, 3> a1_r_n__a2_r_m, a1_r_m__a2_r_n = ZeroVector(3);
                        MathUtils<double>::CrossProduct(a1_r_n__a2_r_m, a1_r_n, a2_r_m);
                        MathUtils<double>::CrossProduct(a1_r_m__a2_r_n, a1_r_m, a2_r_n);

                        array_1d<double, 3> tilde_t3_rs = a1_r_n__a2_r_m + a1_r_m__a2_r_n;
                        double line_t3_rs = inner_prod(t3_r[nb_dof_m], tilde_3_r[nb_dof_n]) + inner_prod(t3, tilde_t3_rs);

                        array_1d<double, 3> t3_rs = (tilde_t3_rs*length_t3 - line_t3_r[nb_dof_m] * tilde_3_r[nb_dof_n]) / pow(length_t3, 2)
                            - line_t3_rs * t3 / length_t3 - line_t3_r[nb_dof_n] * (t3_r[nb_dof_m] * length_t3 - line_t3_r[nb_dof_m] * t3) / pow(length_t3, 2);

                        array_1d<double, 3> sinus_omega_rs = ZeroVector(3);
                        MathUtils<double>::CrossProduct(sinus_omega_rs, g30, t3_rs);

                        phi_rs(n * 3 + i, m * 3 + j) = inner_prod(sinus_omega_rs, T2) / sqrt(1.0 - pow(sinus_omega(0), 2))
                            + inner_prod(sinus_omega_r[nb_dof_m], T2)*inner_prod(sinus_omega_r[nb_dof_n], T2)*sinus_omega(0) / pow(1.0
                                - pow(sinus_omega(0), 2), 1.5);
                    }
                }
            }
        }
        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateHessian(
        Matrix& Hessian,
        const Matrix& rDDN_DDe,
        bool UseInitialPosition) const
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_points = r_geometry.size();
        const SizeType working_space_dimension = r_geometry.WorkingSpaceDimension();

        Hessian.resize(working_space_dimension, working_space_dimension);
        Hessian = ZeroMatrix(working_space_dimension, working_space_dimension);

        for (IndexType k = 0; k < number_of_points; k++)
        {
            const array_1d<double, 3> coords = UseInitialPosition
                ? r_geometry[k].GetInitialPosition()
                : r_geometry[k].Coordinates();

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

    void SupportNitscheCondition::GetValuesVector(
        Vector& rValues,
        int Step) const
    {
        const auto& r_geometry = GetGeometry();

        const SizeType number_of_control_points = r_geometry.size();
        const SizeType mat_size = number_of_control_points * 3;

        if (rValues.size() != mat_size)
            rValues.resize(mat_size, false);

        for (IndexType i = 0; i < number_of_control_points; ++i)
        {
            const array_1d<double, 3 >& displacement = r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT, Step);
            IndexType index = i * 3;

            rValues[index] = displacement[0];
            rValues[index + 1] = displacement[1];
            rValues[index + 2] = displacement[2];
        }
    }

    void SupportNitscheCondition::CalculateOwnTwistingMoment(
        IndexType IntegrationPointIndex,
        double& rMnt,
        Vector& rFirstVariationMnt,
        Matrix& rSecondVariationMnt,
        const ProcessInfo& rCurrentProcessInfo,
        const array_1d<double, 3>* pLocalTangent)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();
        const SizeType number_of_nodes = r_geometry.size();
        const SizeType mat_size = 3 * number_of_nodes;

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);
        const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[IntegrationPointIndex];

        KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
        CalculateReferenceQuantities(IntegrationPointIndex, kinematic_variables_reference, shape_functions_gradients_i);

        KinematicVariables kinematic_variables(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_variables,
            shape_functions_gradients_i, ConfigurationType::Current);

        ConstitutiveLaw::Parameters constitutive_law_parameters(
            r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);

        ConstitutiveVariables constitutive_variables_membrane(3);
        ConstitutiveVariables constitutive_variables_curvature(3);

        CalculateConstitutiveVariables(
            IntegrationPointIndex,
            kinematic_variables_reference,
            kinematic_variables,
            constitutive_variables_membrane,
            constitutive_variables_curvature,
            constitutive_law_parameters,
            ConstitutiveLaw::StressMeasure_PK2);

        // M_nt = M^{ab} n_a t_b and its first and second variations
        const array_1d<double, 3> moment_vector_covariant = prod(m_T_hat_vector[IntegrationPointIndex], constitutive_variables_curvature.StressVector);
        array_1d<double, 2> n_covariant_vector = m_n_covariant_vector[IntegrationPointIndex];
        array_1d<double, 2> t_covariant_vector = m_t_covariant_vector[IntegrationPointIndex];
        if (pLocalTangent != nullptr) {
            // direction of the adjacent free edge: t = (lt^1 A1 + lt^2 A2)/|.|, n = t x A3
            const auto& r_ref = kinematic_variables_reference;
            const array_1d<double, 3> t_vec = (*pLocalTangent)[0] * r_ref.a1 + (*pLocalTangent)[1] * r_ref.a2;
            const double t_norm = norm_2(t_vec);
            array_1d<double, 3> n_vec;
            MathUtils<double>::CrossProduct(n_vec, t_vec / t_norm, r_ref.a3);
            n_covariant_vector[0] = inner_prod(r_ref.a1, n_vec);
            n_covariant_vector[1] = inner_prod(r_ref.a2, n_vec);
            t_covariant_vector[0] = inner_prod(r_ref.a1, t_vec) / t_norm;
            t_covariant_vector[1] = inner_prod(r_ref.a2, t_vec) / t_norm;
        }

        auto mnt = [&](const double m11, const double m22, const double m12) {
            return n_covariant_vector[0] * (m11 * t_covariant_vector[0] + m12 * t_covariant_vector[1])
                 + n_covariant_vector[1] * (m12 * t_covariant_vector[0] + m22 * t_covariant_vector[1]);
        };
        rMnt = mnt(moment_vector_covariant[0], moment_vector_covariant[1], moment_vector_covariant[2]);

        Matrix first_variations_moment_covariant = ZeroMatrix(3, mat_size);
        CalculateFirstVariationMomentCovariant(IntegrationPointIndex, first_variations_moment_covariant, kinematic_variables, constitutive_variables_curvature);
        std::vector<std::vector<array_1d<double, 3>>> second_variations_moment_covariant;
        CalculateSecondVariationMomentCovariant(IntegrationPointIndex, second_variations_moment_covariant, kinematic_variables, constitutive_variables_curvature);

        if (rFirstVariationMnt.size() != mat_size)
            rFirstVariationMnt.resize(mat_size, false);
        if (rSecondVariationMnt.size1() != mat_size || rSecondVariationMnt.size2() != mat_size)
            rSecondVariationMnt.resize(mat_size, mat_size, false);

        for (IndexType r = 0; r < mat_size; r++)
        {
            rFirstVariationMnt[r] = mnt(first_variations_moment_covariant(0, r), first_variations_moment_covariant(1, r), first_variations_moment_covariant(2, r));
            for (IndexType s = 0; s < mat_size; s++)
            {
                const array_1d<double, 3>& dd = second_variations_moment_covariant[r][s];
                rSecondVariationMnt(r, s) = mnt(dd[0], dd[1], dd[2]);
            }
        }

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateOwnTraction(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rTraction,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();
        const SizeType number_of_nodes = r_geometry.size();
        const SizeType mat_size = 3 * number_of_nodes;

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);
        const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[IntegrationPointIndex];

        KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
        CalculateReferenceQuantities(IntegrationPointIndex, kinematic_variables_reference, shape_functions_gradients_i);

        KinematicVariables kinematic_variables(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_variables,
            shape_functions_gradients_i, ConfigurationType::Current);

        ConstitutiveLaw::Parameters constitutive_law_parameters(
            r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
        ConstitutiveVariables constitutive_variables_membrane(3);
        ConstitutiveVariables constitutive_variables_curvature(3);

        CalculateConstitutiveVariables(
            IntegrationPointIndex,
            kinematic_variables_reference,
            kinematic_variables,
            constitutive_variables_membrane,
            constitutive_variables_curvature,
            constitutive_law_parameters,
            ConstitutiveLaw::StressMeasure_PK2);

        array_1d<double, 3> prestress = ZeroVector(3);
        if (this->GetProperties().Has(PRESTRESS))
        {
            prestress = GetProperties().GetSubProperties().front()[PRESTRESS] * GetProperties().GetSubProperties().front()[THICKNESS];
        }
        array_1d<double, 3> transformed_prestress;
        Matrix T_pre = ZeroMatrix(3, 3);
        if (Has(LOCAL_PRESTRESS_AXIS_1))
        {
            CalculateTransformationPrestress(T_pre, kinematic_variables);
            transformed_prestress = prod(T_pre, prestress);
        }
        else
        {
            transformed_prestress = prestress;
        }
        constitutive_variables_membrane.StressVector += transformed_prestress;

        array_1d<double, 2> shear_curvilinear = ZeroVector(2);
        std::vector<array_1d<double, 2>> first_variation_shear_curvilinear;
        std::vector<std::vector<array_1d<double, 2>>> second_variation_shear_curvilinear;
        first_variation_shear_curvilinear.resize(mat_size);
        second_variation_shear_curvilinear.resize(mat_size);
        for (IndexType i = 0; i < mat_size; i++)
        {
            second_variation_shear_curvilinear[i].resize(mat_size);
            first_variation_shear_curvilinear[i] = ZeroVector(2);
            for (IndexType j = 0; j < mat_size; j++)
                second_variation_shear_curvilinear[i][j] = ZeroVector(2);
        }
        double twisting_moment_gradient = 0.0;
        Vector first_variation_twisting_moment_gradient;
        Matrix second_variation_twisting_moment_gradient;
        CalculateVariationShearPK2(IntegrationPointIndex, shear_curvilinear, first_variation_shear_curvilinear, second_variation_shear_curvilinear,
                                twisting_moment_gradient, first_variation_twisting_moment_gradient, second_variation_twisting_moment_gradient,
                                kinematic_variables_reference, kinematic_variables, constitutive_variables_curvature);

        array_1d<double, 4> mixed_curvature = ZeroVector(4);
        std::vector<array_1d<double, 4>> first_variation_mixed_curvature;
        std::vector<std::vector<array_1d<double, 4>>> second_variation_mixed_curvature;
        first_variation_mixed_curvature.resize(mat_size);
        second_variation_mixed_curvature.resize(mat_size);
        for (IndexType i = 0; i < mat_size; i++)
        {
            second_variation_mixed_curvature[i].resize(mat_size);
            first_variation_mixed_curvature[i] = ZeroVector(4);
            for (IndexType j = 0; j < mat_size; j++)
                second_variation_mixed_curvature[i][j] = ZeroVector(4);
        }
        CalculateVariationMixedCurvature(IntegrationPointIndex, mixed_curvature, first_variation_mixed_curvature, second_variation_mixed_curvature,
                                        kinematic_variables, constitutive_variables_curvature);

        double traction2;
        CalculateTraction(IntegrationPointIndex, rTraction, traction2, shear_curvilinear, twisting_moment_gradient, mixed_curvature,
            kinematic_variables_reference, kinematic_variables, constitutive_variables_membrane, constitutive_variables_curvature);

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateOwnMomentT2WithVariations(
        IndexType IntegrationPointIndex,
        double& rMomentT2,
        Vector& rFirstVariationMomentT2,
        Matrix& rSecondVariationMomentT2,
        const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);
        const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[IntegrationPointIndex];

        KinematicVariables kinematic_variables_reference(r_geometry.WorkingSpaceDimension());
        CalculateReferenceQuantities(IntegrationPointIndex, kinematic_variables_reference, shape_functions_gradients_i);

        KinematicVariables kinematic_variables(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_variables,
            shape_functions_gradients_i, ConfigurationType::Current);

        ConstitutiveLaw::Parameters constitutive_law_parameters(
            r_geometry, GetProperties().GetSubProperties().front(), rCurrentProcessInfo);
        ConstitutiveVariables constitutive_variables_membrane(3);
        ConstitutiveVariables constitutive_variables_curvature(3);

        CalculateConstitutiveVariables(
            IntegrationPointIndex,
            kinematic_variables_reference,
            kinematic_variables,
            constitutive_variables_membrane,
            constitutive_variables_curvature,
            constitutive_law_parameters,
            ConstitutiveLaw::StressMeasure_PK2);

        CalculateMomentT2WithVariations(IntegrationPointIndex, rMomentT2, rFirstVariationMomentT2, rSecondVariationMomentT2,
                                        kinematic_variables, constitutive_variables_curvature);

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::CalculateOwnT1WithVariations(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rT1,
        Matrix& rFirstVariationT1,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationT1)
    {
        KRATOS_TRY

        const auto& r_geometry = GetGeometry();
        const SizeType number_of_nodes = r_geometry.size();
        const SizeType mat_size = 3 * number_of_nodes;

        const IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();
        const GeometryType::ShapeFunctionsGradientsType& r_shape_functions_gradients = r_geometry.ShapeFunctionsLocalGradients(integration_method);
        const Matrix& shape_functions_gradients_i = r_shape_functions_gradients[IntegrationPointIndex];

        KinematicVariables kinematic_variables(r_geometry.WorkingSpaceDimension());
        CalculateKinematics(IntegrationPointIndex, kinematic_variables,
            shape_functions_gradients_i, ConfigurationType::Current);

        rT1 = kinematic_variables.n / norm_2(kinematic_variables.n);

        if (rFirstVariationT1.size1() != 3 || rFirstVariationT1.size2() != mat_size)
            rFirstVariationT1.resize(3, mat_size, false);
        rFirstVariationT1 = ZeroMatrix(3, mat_size);
        CalculateFirstVariationT1(IntegrationPointIndex, rFirstVariationT1, kinematic_variables.n, kinematic_variables);

        rSecondVariationT1.resize(mat_size);
        for (SizeType i = 0; i < mat_size; i++)
            rSecondVariationT1[i].resize(mat_size);
        CalculateSecondVariationT1(IntegrationPointIndex, rSecondVariationT1, rFirstVariationT1, kinematic_variables.n, kinematic_variables);

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::GetOwnEquationIdVector(
        EquationIdVectorType& rResult) const
    {
        KRATOS_TRY;

        const auto& r_geometry = GetGeometry();

        const SizeType number_of_nodes= r_geometry.size();

        if (rResult.size() != 3 * number_of_nodes)
            rResult.resize(3 * number_of_nodes, false);

        for (IndexType i = 0; i < number_of_nodes; ++i) {
            const IndexType index = i * 3;
            const auto& r_node = r_geometry[i];
            rResult[index]     = r_node.GetDof(DISPLACEMENT_X).EquationId();
            rResult[index + 1] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
            rResult[index + 2] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
        }

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::GetOwnDofList(
        DofsVectorType& rElementalDofList) const
    {
        KRATOS_TRY;

        const auto r_geometry = GetGeometry();

        const SizeType number_of_nodes = r_geometry.size();

        rElementalDofList.resize(0);
        rElementalDofList.reserve(3 * number_of_nodes);

        for (IndexType i = 0; i < number_of_nodes; ++i) {
            const auto& r_node = r_geometry.GetPoint(i);
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        }

        KRATOS_CATCH("")
    }

    // order of the DOFs at a corner: own, neighbour
    void SupportNitscheCondition::EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const
    {
        KRATOS_TRY;

        GetOwnEquationIdVector(rResult);

        if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0) {
            const auto* p_neighbour = dynamic_cast<const SupportNitscheCondition*>(
                &GetValue(NEIGHBOUR_CONDITIONS)[0]);
            KRATOS_ERROR_IF(p_neighbour == nullptr)
                << "SupportNitscheCondition " << Id()
                << ": NEIGHBOUR_CONDITIONS[0] is not a SupportNitscheCondition." << std::endl;

            EquationIdVectorType neighbour_result;
            p_neighbour->GetOwnEquationIdVector(neighbour_result);

            const SizeType own_size = rResult.size();
            rResult.resize(own_size + neighbour_result.size(), true);
            for (SizeType i = 0; i < neighbour_result.size(); ++i)
                rResult[own_size + i] = neighbour_result[i];
        }

        KRATOS_CATCH("")
    }

    void SupportNitscheCondition::GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const
    {
        KRATOS_TRY;

        GetOwnDofList(rElementalDofList);

        if (Has(NEIGHBOUR_CONDITIONS) && GetValue(NEIGHBOUR_CONDITIONS).size() != 0) {
            const auto* p_neighbour = dynamic_cast<const SupportNitscheCondition*>(
                &GetValue(NEIGHBOUR_CONDITIONS)[0]);
            KRATOS_ERROR_IF(p_neighbour == nullptr)
                << "SupportNitscheCondition " << Id()
                << ": NEIGHBOUR_CONDITIONS[0] is not a SupportNitscheCondition." << std::endl;

            DofsVectorType neighbour_dofs;
            p_neighbour->GetOwnDofList(neighbour_dofs);

            rElementalDofList.insert(rElementalDofList.end(), neighbour_dofs.begin(), neighbour_dofs.end());
        }

        KRATOS_CATCH("")
    }
} // Namespace Kratos
