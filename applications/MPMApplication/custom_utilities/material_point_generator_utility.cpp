//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Bodhinanda Chandra
//

// System includes

// External includes

// Project includes
#include "custom_utilities/material_point_generator_utility.h"
#include "custom_utilities/mpm_math_utilities.h"
#include "includes/checks.h"
#include "integration/integration_point_utilities.h"
#include "utilities/quadrature_points_utility.h"
#include "utilities/variable_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"


namespace Kratos::MaterialPointGeneratorUtility
{

    template<SizeType TDimension>
    void GenerateMaterialPointElement(  ModelPart& rBackgroundGridModelPart,
                                        ModelPart& rInitialModelPart,
                                        ModelPart& rMPMModelPart,
                                        bool IsMixedFormulation) {
        const bool IsAxisSymmetry = (rBackgroundGridModelPart.GetProcessInfo().Has(IS_AXISYMMETRIC))
            ? rBackgroundGridModelPart.GetProcessInfo().GetValue(IS_AXISYMMETRIC)
            : false;

        // Initialize zero the variables needed
        std::vector<array_1d<double, 3>> xg = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mp_displacement = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mp_velocity = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mp_acceleration = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mp_volume_acceleration = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mp_body_force = { ZeroVector(3) };

        std::vector<double> mp_pressure = { 0.0 };

        std::vector<double> mp_mass(1);
        std::vector<double> mp_volume(1);

        // Determine element index: This convention is done in order for the purpose of visualization in GiD
        const unsigned int number_elements = rBackgroundGridModelPart.NumberOfElements() + rInitialModelPart.NumberOfElements();
        const unsigned int number_nodes = rBackgroundGridModelPart.NumberOfNodes();
        unsigned int last_element_id = (number_nodes > number_elements) ? (number_nodes + 1) : (number_elements + 1);

        BinBasedFastPointLocator<TDimension> SearchStructure(rBackgroundGridModelPart);
        SearchStructure.UpdateSearchDatabase();
        typename BinBasedFastPointLocator<TDimension>::ResultContainerType results(100);

        // Loop over the submodelpart of rInitialModelPart
        for (auto& submodelpart : rInitialModelPart.SubModelParts())
        {
            std::string submodelpart_name = submodelpart.Name();

            rMPMModelPart.CreateSubModelPart(submodelpart_name);

            // Loop over the element of submodelpart and generate mpm element to be appended to the rMPMModelPart
            for (ModelPart::ElementIterator i = submodelpart.ElementsBegin();
                i != submodelpart.ElementsEnd(); i++)
            {
                if (i->IsDefined(ACTIVE))
                {
                    Properties::Pointer properties = i->pGetProperties();
                    const double density = i->GetProperties()[DENSITY];

                    // Check number of material point per element to be created
                    unsigned int material_points_per_element;
                    if (i->GetProperties().Has(MATERIAL_POINTS_PER_ELEMENT)) {
                        material_points_per_element = i->GetProperties()[MATERIAL_POINTS_PER_ELEMENT];
                    }
                    else {
                        std::string error_msg = "\"MATERIAL_POINTS_PER_ELEMENT\" is not specified in Properties";
                        KRATOS_ERROR << error_msg << std::endl;
                    }

                    // Get geometry and dimension of the background grid
                    const GeometryData::KratosGeometryType background_geo_type = rBackgroundGridModelPart.ElementsBegin()->GetGeometry().GetGeometryType();
                    const std::size_t domain_size = rBackgroundGridModelPart.GetProcessInfo()[DOMAIN_SIZE];
                    const Geometry< Node >& r_geometry = i->GetGeometry(); // current element's geometry

                    // Get integration method and shape function values
                    IntegrationMethod int_method = GeometryData::IntegrationMethod::GI_GAUSS_1;
                    Matrix shape_functions_values;
                    DetermineIntegrationMethodAndShapeFunctionValues(r_geometry, material_points_per_element,
                        int_method, shape_functions_values);

                    // Get volumes of the material points
                    const unsigned int integration_point_per_elements = shape_functions_values.size1();
                    Vector int_volumes (integration_point_per_elements);
                    GetIntegrationPointVolumes(r_geometry, int_method, int_volumes);
                    if (domain_size == 2 && i->GetProperties().Has(THICKNESS)) {
                        for (size_t j = 0; j < integration_point_per_elements; ++j) int_volumes[j] *= i->GetProperties()[THICKNESS];
                    }

                    // Set element type
                    std::string element_type_name = "MPMUpdatedLagrangian";
                    if (IsMixedFormulation) {
                        if (background_geo_type == GeometryData::KratosGeometryType::Kratos_Triangle2D3 ||
                            background_geo_type == GeometryData::KratosGeometryType::Kratos_Quadrilateral2D4) {
                            element_type_name = "MPMUpdatedLagrangianUP";
                        } else {
                            KRATOS_ERROR << "Element for mixed U-P formulation is only implemented for 2D Triangle and Quadrilateral Elements." << std::endl;
                        }
                    }
                    else if (IsAxisSymmetry && domain_size == 3) KRATOS_ERROR << "Axisymmetric elements must be used in a 2D domain. You specified a 3D domain." << std::endl;
                    else if (rBackgroundGridModelPart.GetProcessInfo().Has(IS_PQMPM)) {
                        if (rBackgroundGridModelPart.GetProcessInfo().GetValue(IS_PQMPM)) {
                            element_type_name = "MPMUpdatedLagrangianPQ";
                            KRATOS_ERROR_IF(IsAxisSymmetry) << "PQMPM is not implemented for axisymmetric elements yet." << std::endl;
                        }
                    }

                    // Get new element
                    const Element& new_element = KratosComponents<Element>::Get(element_type_name);

                    // Loop over the material points that fall in each grid element
                    unsigned int new_element_id = 0;
                    for (unsigned int PointNumber = 0; PointNumber < integration_point_per_elements; PointNumber++)
                    {
                        mp_volume[0] = int_volumes[PointNumber];
                        mp_mass[0] = int_volumes[PointNumber]*density;

                        std::vector<double> MP_density = { density };

                        xg[0].clear();

                        // Loop over the nodes of the grid element
                        for (unsigned int dimension = 0; dimension < r_geometry.WorkingSpaceDimension(); dimension++)
                        {
                            for (unsigned int j = 0; j < r_geometry.size(); j++)
                            {
                                xg[0][dimension] = xg[0][dimension] + shape_functions_values(PointNumber, j) * r_geometry[j].Coordinates()[dimension];
                            }
                        }
                        if (IsAxisSymmetry) {
                            mp_volume[0] *= 2.0 * Globals::Pi * xg[0][0];
                            mp_mass[0] = mp_volume[0] * density;
                        }

                        typename BinBasedFastPointLocator<TDimension>::ResultIteratorType result_begin = results.begin();
                        Element::Pointer pelem;
                        Vector N;

                        // FindPointOnMesh find the background element in which a given point falls and the relative shape functions
                        bool is_found = SearchStructure.FindPointOnMesh(xg[0], N, pelem, result_begin, results.size());
                        std::string error_msg = "Search failed: unable to find a background grid ";
                        error_msg += "geometry containing the material point element having coordinates ";
                        KRATOS_ERROR_IF_NOT(is_found) << error_msg << xg[0] << std::endl;

                        pelem->Set(ACTIVE);
                        auto p_new_geometry = CreateQuadraturePointsUtility<Node>::CreateFromCoordinates(
                            pelem->pGetGeometry(), xg[0],
                            mp_volume[0]);

                        // Create new material point element
                        new_element_id = last_element_id + PointNumber;
                        Element::Pointer p_element = new_element.Create(
                            new_element_id, p_new_geometry, properties);

                        const ProcessInfo process_info = ProcessInfo();

                        const SizeType strain_size = i->GetProperties().Has(CONSTITUTIVE_LAW) ?
                            i->GetProperties()[CONSTITUTIVE_LAW]->GetStrainSize() : 6;

                        // Setting material point element initial condition
                        p_element->SetValuesOnIntegrationPoints(MP_DENSITY, MP_density, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_MASS, mp_mass, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_VOLUME, mp_volume, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_COORD, xg, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_DISPLACEMENT, mp_displacement, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_VELOCITY, mp_velocity, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_ACCELERATION, mp_acceleration, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_VOLUME_ACCELERATION, mp_volume_acceleration, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_BODY_FORCE, mp_body_force, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_CAUCHY_STRESS_VECTOR, { ZeroVector(strain_size) }, process_info);
                        p_element->SetValuesOnIntegrationPoints(MP_ALMANSI_STRAIN_VECTOR, { ZeroVector(strain_size) }, process_info);

                        if (IsMixedFormulation)
                        {
                            p_element->SetValuesOnIntegrationPoints(MP_PRESSURE, mp_pressure, process_info);
                        }

                        // Add the MP Element to the model part
                        rMPMModelPart.GetSubModelPart(submodelpart_name).AddElement(p_element);
                    }

                    last_element_id += integration_point_per_elements;

                }
            }
        }
    }
    /**
     * @brief Function to Initiate material point condition.
     * @details Generating material point condition using a designated shape functions
     */

    template <SizeType TDimension>
    void GenerateMaterialPointCondition(ModelPart& rBackgroundGridModelPart,
                                            ModelPart& rInitialModelPart,
                                            ModelPart& rMPMModelPart){
        // Initialize zero the variables needed
        std::vector<array_1d<double, 3>> mpc_xg = { ZeroVector(3) };
        array_1d<double,3> mpc_normal = ZeroVector(3);
        std::vector<array_1d<double, 3>> mpc_displacement = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_delta_displacement = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_imposed_displacement = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_velocity = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_imposed_velocity = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_acceleration = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_imposed_acceleration = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> mpc_contact_force = { ZeroVector(3) };
        std::vector<array_1d<double, 3>> point_load = { ZeroVector(3) };

        std::vector<double> mpc_area(1);
        std::vector<double> mpc_penalty_coefficient(1);
        PointerVector<Condition> MaterialPointConditions;

        // Determine condition index: This convention is done in order for the purpose of visualization in GiD
        // The maximum Id (not the number) of the grid conditions is considered, since grid conditions
        // are also added to the MPM model part and their Ids must not be reused
        const unsigned int number_conditions = block_for_each<MaxReduction<IndexType>>(
            rBackgroundGridModelPart.Conditions(), [](const Condition& rCondition) { return rCondition.Id(); });
        const unsigned int number_elements = rBackgroundGridModelPart.NumberOfElements() + rInitialModelPart.NumberOfElements() + rMPMModelPart.NumberOfElements();
        const unsigned int number_nodes = rBackgroundGridModelPart.NumberOfNodes();
        unsigned int condition_id;
        if (number_elements > number_nodes && number_elements > number_conditions)
            condition_id = number_elements+1;
        else if (number_nodes > number_elements && number_nodes > number_conditions)
            condition_id = number_nodes+1;
        else
            condition_id = number_conditions+1;


        BinBasedFastPointLocator<TDimension> SearchStructure(rBackgroundGridModelPart);
        SearchStructure.UpdateSearchDatabase();
        typename BinBasedFastPointLocator<TDimension>::ResultContainerType results(100);

        const bool friction_active = rBackgroundGridModelPart.GetProcessInfo()[FRICTION_ACTIVE];

        // initialize NODAL_AREA for SLIP nodes on NonHistorialVariable
        // [ since NODAL_AREA may not be incl. as solution step variable for conforming conditions ]
        if (friction_active) VariableUtils().SetNonHistoricalVariable<double>(NODAL_AREA, 0.0, rBackgroundGridModelPart.Nodes(), SLIP);


        // Loop over the submodelpart of rBackgroundGridModelPart
        for (auto& submodelpart : rBackgroundGridModelPart.SubModelParts())
        {
            // For submodelpart without condition, exit
            if (submodelpart.NumberOfConditions() != 0){

                std::string submodelpart_name = submodelpart.Name();

                // For regular conditions: straight copy all conditions
                if (!submodelpart.ConditionsBegin()->Is(BOUNDARY)){
                    if (submodelpart.NodesBegin()->Is(SLIP)){
                        // Do not copy conditions, this is a slip condition applied directly
                        // to the background grid nodes.
                        // Check 'apply_mpm_slip_boundary_process.py'

                        // Compute NODAL_AREA and perform checks for conforming friction
                        if (friction_active) {
                            for (auto& r_cond : submodelpart.Conditions()) {
                                const Geometry<Node>& r_geometry = r_cond.GetGeometry(); // current condition's geometry

                                const double condition_area = r_geometry.DomainSize();
                                const auto number_of_nodes = static_cast<double>(r_geometry.PointsNumber());

                                // assume equal contribution to all constituent nodes
                                for (Node& r_node : r_geometry.Points()) {
                                    double& r_nodal_area = r_node.GetValue(NODAL_AREA);
                                    r_nodal_area += condition_area / number_of_nodes;

                                    // if required, flip normal direction
                                    if (r_node.Is(MODIFIED)) {
                                        array_1d<double, 3>& r_normal = r_node.FastGetSolutionStepValue(NORMAL);
                                        r_normal *= -1.0;
                                        r_node.Reset(MODIFIED);
                                    }

                                    // check required variables are present for friction
                                    KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(FRICTION_STATE, r_node);
                                    KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(STICK_FORCE, r_node);
                                }
                            }
                        }
                    }
                    else {
                        // Add the grid conditions to the corresponding sub model part (and thus to its parents),
                        // without replacing the conditions container of the MPM model part
                        rMPMModelPart.CreateSubModelPart(submodelpart_name).AddConditions(
                            submodelpart.ConditionsBegin(), submodelpart.ConditionsEnd());
                    }
                }
                 // For boundary conditions: create material point conditions for all the necessary conditions
                else{
                    MaterialPointConditions.clear();
                    // NOTE: To create material point Condition, we consider both the nodal position as well as the position of integration point
                    // Loop over the conditions of submodelpart and generate mpm condition to be appended to the rMPMModelPart
                    rMPMModelPart.CreateSubModelPart(submodelpart_name);
                    for (auto& r_cond : submodelpart.Conditions())
                    {
                        // Reset the condition values, so that they are not inherited from the previous condition
                        mpc_normal = ZeroVector(3);
                        mpc_imposed_displacement[0] = ZeroVector(3);
                        mpc_imposed_velocity[0] = ZeroVector(3);
                        mpc_imposed_acceleration[0] = ZeroVector(3);
                        mpc_penalty_coefficient[0] = 0.0;
                        point_load[0] = ZeroVector(3);

                        Properties::Pointer properties = r_cond.pGetProperties();
                        // Flag whether condition is Neumann or Dirichlet
                        const bool is_neumann_condition = r_cond.GetValue(MPC_IS_NEUMANN);
                        const int boundary_condition_type = r_cond.GetValue(MPC_BOUNDARY_CONDITION_TYPE);

                        // Check number of material points per condition to be created
                        unsigned int material_points_per_condition;
                        if (r_cond.Has( MATERIAL_POINTS_PER_CONDITION )){
                            material_points_per_condition = r_cond.GetValue(MATERIAL_POINTS_PER_CONDITION);
                        }
                        else{
                            std::string error_msg = "Variable \"MATERIAL_POINTS_PER_CONDITION\" is not specified ";
                            error_msg += "for conditions of submodelpart \"" + submodelpart_name + "\".";
                            KRATOS_ERROR << error_msg << std::endl;
                        }

                        // Get condition variables:
                        // Normal vector
                        if (r_cond.Has(NORMAL)) mpc_normal = r_cond.GetValue(NORMAL);
                        MPMMathUtilities<double>::Normalize(mpc_normal);

                        // Get shape_function_values from defined material_points_per_condition
                        const Geometry< Node >& r_geometry = r_cond.GetGeometry(); // current condition's geometry

                        // Check number of material points per condition to be created
                        bool is_equal_int_volumes = false; // default GAUSS
                        if (r_cond.Has( IS_EQUAL_DISTRIBUTED )){
                            is_equal_int_volumes = r_cond.GetValue(IS_EQUAL_DISTRIBUTED);
                        }

                        std::vector<IntegrationPoint<3>> integration_points;
                        IndexType number_of_points_per_span;
                        array_1d<double, 3> local_coordinates;

                        const GeometryData::KratosGeometryType geo_type = r_geometry.GetGeometryType();
                        IntegrationMethod integration_method = r_geometry.GetDefaultIntegrationMethod();

                        if (is_equal_int_volumes){
                            if (geo_type == GeometryData::KratosGeometryType::Kratos_Line2D2  || geo_type == GeometryData::KratosGeometryType::Kratos_Line3D2)
                            {
                                number_of_points_per_span = material_points_per_condition;
                                std::vector<double> spans = {-1, 1};

                                auto integration_info = IntegrationInfo(r_geometry.LocalSpaceDimension(), number_of_points_per_span, IntegrationInfo::QuadratureMethod::GRID);

                                IntegrationPointUtilities::CreateIntegrationPoints1D(
                                            integration_points, spans, integration_info);

                            }
                            else{
                                KRATOS_ERROR << "Equal distribution of material point conditions only available for line segments"  << std::endl;
                            }
                        }
                        else{
                            if (geo_type != GeometryData::KratosGeometryType::Kratos_Point2D  && geo_type != GeometryData::KratosGeometryType::Kratos_Point3D)
                            {
                                DetermineGeometryIntegrationMethod(r_geometry, material_points_per_condition,
                                number_of_points_per_span);

                                auto integration_info = IntegrationInfo(r_geometry.LocalSpaceDimension(), number_of_points_per_span, IntegrationInfo::QuadratureMethod::GAUSS);
                                r_geometry.CreateIntegrationPoints(integration_points,integration_info);
                                integration_method = integration_info.GetIntegrationMethod(0);
                            } else {
                                KRATOS_WARNING_IF("MaterialPointGeneratorUtility",material_points_per_condition!=1) <<
                                    "When using a material point load condition, only 1 material point per condition (geometrical point) can be used" << std::endl;
                            }
                        }

                        // Check condition variables
                        if (r_cond.Has(DISPLACEMENT))
                            mpc_imposed_displacement[0] = r_cond.GetValue(DISPLACEMENT);
                        if (r_cond.Has(VELOCITY))
                            mpc_imposed_velocity[0] = r_cond.GetValue(VELOCITY);
                        if (r_cond.Has(ACCELERATION))
                            mpc_imposed_acceleration[0] = r_cond.GetValue(ACCELERATION);
                        if (r_cond.Has(PENALTY_COEFFICIENT))
                            mpc_penalty_coefficient[0] = r_cond.GetValue(PENALTY_COEFFICIENT);

                        const bool is_slip = r_cond.Is(SLIP);
                        const bool is_contact = r_cond.Is(CONTACT);
                        const bool is_interface = r_cond.Is(INTERFACE);
                        const bool flip_normal_direction = r_cond.Is(MODIFIED);

                        std::string condition_type_name;

                        // If dirichlet boundary or coupling interface
                        if (!is_neumann_condition){
                            if(boundary_condition_type==1)
                                condition_type_name = "MPMParticlePenaltyDirichletCondition";
                            else if(boundary_condition_type==2 ){
                                condition_type_name = "MPMParticleLagrangeDirichletCondition";

                                // error in case of triangular/hexahedral background elements --> causes boundary locking
                                const GeometryData::KratosGeometryType background_geo_type = rBackgroundGridModelPart.ElementsBegin()->GetGeometry().GetGeometryType();
                                if(background_geo_type == GeometryData::KratosGeometryType::Kratos_Triangle2D3 || background_geo_type == GeometryData::KratosGeometryType::Kratos_Tetrahedra3D4)
                                    KRATOS_ERROR << "Lagrange multiplier condition is currently only suitable for quadrilateral/hexahedral elements. Boundary locking effect in case of triangular/tetrahedral background grid elements"  << std::endl;
                            }
                            else if(boundary_condition_type==3)
                                condition_type_name = "MPMParticleLagrangeDirichletCondition";
                            else{
                                KRATOS_ERROR << "boundary_condition_type in material_point_generator_utility.cpp is not correctly defined." << std::endl;
                            }
                        }
                        else{
                            if(r_cond.Has( POINT_LOAD ) ){
                                point_load[0] = r_cond.GetValue( POINT_LOAD );
                                condition_type_name = "MPMParticlePointLoadCondition";
                            }
                            else{
                                KRATOS_ERROR << "Material Point line load / surface load condition is not yet implemented." << std::endl;
                            }
                        }
                        // Get new condition
                        const Condition& new_condition = KratosComponents<Condition>::Get(condition_type_name);

                        // Check Normal direction
                        if (flip_normal_direction) mpc_normal *= -1.0;

                        // Create Material Point Point Load Condition
                        if (condition_type_name == "MPMParticlePointLoadCondition" ){
                            // create point load condition
                            mpc_area[0] = 1;


                            mpc_xg[0].clear();

                            for (unsigned int dimension = 0; dimension < r_geometry.WorkingSpaceDimension(); dimension++){
                                mpc_xg[0][dimension] = r_geometry[0].Coordinates()[dimension];
                            }

                            typename BinBasedFastPointLocator<TDimension>::ResultIteratorType result_begin = results.begin();
                            Element::Pointer pelem;
                            Vector N;

                            // FindPointOnMesh find the background element in which a given point falls and the relative shape functions
                            bool is_found = SearchStructure.FindPointOnMesh(mpc_xg[0], N, pelem, result_begin, results.size());
                            std::string error_msg = "Search failed: unable to find a background grid ";
                            error_msg += "geometry containing the material point condition having coordinates ";
                            KRATOS_ERROR_IF_NOT(is_found) << error_msg << mpc_xg[0] << std::endl;

                            auto p_new_geometry = CreateQuadraturePointsUtility<Node>::CreateFromCoordinates(
                                pelem->pGetGeometry(), mpc_xg[0],
                                mpc_area[0]);

                            Condition::Pointer p_condition = new_condition.Create(
                                condition_id, p_new_geometry, properties);


                            ProcessInfo process_info = ProcessInfo();
                            if (is_interface){
                                p_condition->Set(INTERFACE);
                            }

                            // Setting material point condition's initial condition
                            p_condition->SetValuesOnIntegrationPoints(MPC_COORD, mpc_xg , process_info);
                            p_condition->SetValuesOnIntegrationPoints(MPC_AREA, mpc_area, process_info);
                            p_condition->SetValuesOnIntegrationPoints(POINT_LOAD, { point_load }, process_info);
                            p_condition->SetValuesOnIntegrationPoints(MPC_DISPLACEMENT, { mpc_displacement }, process_info);
                            p_condition->SetValuesOnIntegrationPoints(MPC_DELTA_DISPLACEMENT, { mpc_delta_displacement }, process_info);
                            p_condition->SetValuesOnIntegrationPoints(MPC_VELOCITY, { mpc_velocity }, process_info);
                            p_condition->SetValuesOnIntegrationPoints(MPC_ACCELERATION, { mpc_acceleration }, process_info);
                            // Mark as boundary condition
                            p_condition->Set(BOUNDARY, true);

                            // Add the MP Condition to the model part
                            rMPMModelPart.GetSubModelPart(submodelpart_name).AddCondition(p_condition);
                            condition_id +=1;

                        }
                        // Loop over the conditions to create inner material point condition (except point load condition)
                        else{
                            std::vector<array_1d<double, 3>> xg_tmp;
                            std::vector<double> area_temp(1);
                            for ( IndexType i_integration_point = 0; i_integration_point < integration_points.size(); ++i_integration_point )
                            {
                                local_coordinates = integration_points[i_integration_point];

                                r_geometry.GlobalCoordinates(mpc_xg[0], local_coordinates);

                                mpc_area[0] = integration_points[i_integration_point].Weight() * r_geometry.DeterminantOfJacobian(i_integration_point, integration_method);

                                typename BinBasedFastPointLocator<TDimension>::ResultIteratorType result_begin = results.begin();
                                Element::Pointer pelem;
                                Vector N;
                                bool is_found = SearchStructure.FindPointOnMesh(mpc_xg[0], N, pelem, result_begin, results.size());
                                std::string error_msg = "Search failed: unable to find a background grid ";
                                error_msg += "geometry containing the material point condition having coordinates ";
                                KRATOS_ERROR_IF_NOT(is_found) << error_msg << mpc_xg[0] << std::endl;

                                pelem->Set(ACTIVE);
                                auto p_quadrature_point_geometry = CreateQuadraturePointsUtility<Node>::CreateFromCoordinates(
                                    pelem->pGetGeometry(), mpc_xg[0],
                                    mpc_area[0]);

                                // Material point condition are not created twice
                                bool create_condition = true;
                                // loop only necessary for equal material points distribution to avoid doubled conditions
                                if (is_equal_int_volumes){
                                    for(auto it=MaterialPointConditions.begin(); it!=MaterialPointConditions.end(); ++it)
                                    {
                                        it->CalculateOnIntegrationPoints(MPC_COORD, xg_tmp, rMPMModelPart.GetProcessInfo());

                                        if (mpc_xg[0][0] == xg_tmp[0][0] && mpc_xg[0][1] == xg_tmp[0][1]  && mpc_xg[0][2] == xg_tmp[0][2] )
                                        {
                                            create_condition = false;
                                        }
                                    }
                                }

                                if (create_condition){

                                    Condition::Pointer p_condition = new_condition.Create(
                                        condition_id, p_quadrature_point_geometry, properties);

                                    MaterialPointConditions.push_back(p_condition);

                                    ProcessInfo process_info = ProcessInfo();

                                    // Setting material points condition's initial condition
                                    //p_condition->SetValuesOnIntegrationPoints(MPC_CONDITION_ID, mpc_condition_id, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_COORD, mpc_xg , process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_AREA,  mpc_area  , process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_NORMAL, { mpc_normal }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_DISPLACEMENT, { mpc_displacement }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_IMPOSED_DISPLACEMENT, { mpc_imposed_displacement }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_VELOCITY, { mpc_velocity }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_IMPOSED_VELOCITY, { mpc_imposed_velocity }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_ACCELERATION, { mpc_acceleration }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_IMPOSED_ACCELERATION, { mpc_imposed_acceleration }, process_info);
                                    p_condition->SetValuesOnIntegrationPoints(MPC_CONTACT_FORCE,  mpc_contact_force , process_info);

                                    // Mark as boundary condition
                                    p_condition->Set(BOUNDARY, true);

                                    if (boundary_condition_type == 1 || boundary_condition_type == 2 || boundary_condition_type == 3)
                                    {
                                        p_condition->SetValuesOnIntegrationPoints(PENALTY_COEFFICIENT, mpc_penalty_coefficient , process_info);
                                    }

                                    if (is_slip)
                                        p_condition->Set(SLIP);
                                    if (is_contact)
                                        p_condition->Set(CONTACT);
                                    if (is_interface)
                                        p_condition->Set(INTERFACE);

                                    // Add the MP Condition to the model part
                                    rMPMModelPart.GetSubModelPart(submodelpart_name).AddCondition(p_condition);
                                    condition_id +=1;
                                }
                                else{
                                    // update integration area for those particles which are at the same position but not created twice
                                    for(auto it=MaterialPointConditions.begin(); it!=MaterialPointConditions.end(); ++it)
                                    {
                                        it->CalculateOnIntegrationPoints(MPC_COORD, xg_tmp, rMPMModelPart.GetProcessInfo());

                                        if (mpc_xg[0][0] == xg_tmp[0][0] && mpc_xg[0][1] == xg_tmp[0][1]  && mpc_xg[0][2] == xg_tmp[0][2] )
                                        {
                                            it->CalculateOnIntegrationPoints(MPC_AREA, area_temp, rMPMModelPart.GetProcessInfo());
                                            area_temp[0] += mpc_area[0];
                                            it->SetValuesOnIntegrationPoints(MPC_AREA, area_temp, rMPMModelPart.GetProcessInfo());
                                        }
                                    }
                                }

                            }

                        }

                    }

                }

            }

        }

        // Scale TANGENTIAL_PENALTY_COEFFICIENT by NODAL_AREA (in effect incorporating the integration weight)
        block_for_each(rBackgroundGridModelPart.Nodes(), [&](Node& rNode)
        {
            const Node& rConstNode = rNode; // const Node reference to avoid issues with previously unset GetValue()
            double modified_tangential_penalty_coefficient;

            if (rNode.Is(SLIP)){
                modified_tangential_penalty_coefficient = rConstNode.GetValue(NODAL_AREA) * rConstNode.GetValue(TANGENTIAL_PENALTY_COEFFICIENT);
                rNode.SetValue(TANGENTIAL_PENALTY_COEFFICIENT, modified_tangential_penalty_coefficient);
            }
        });

    }

/***********************************************************************************/
/***********************************************************************************/

    void GetIntegrationPointVolumes(const GeometryType& rGeom, const IntegrationMethod IntegrationMethod, Vector& rIntVolumes)
    {
        auto int_points = rGeom.IntegrationPoints(IntegrationMethod);
        if (rIntVolumes.size() != int_points.size()) rIntVolumes.resize(int_points.size(),false);
        DenseVector<Matrix> jac_vec(int_points.size());
        rGeom.Jacobian(jac_vec, IntegrationMethod);
        for (size_t i = 0; i < int_points.size(); ++i) {
            rIntVolumes[i] = MathUtils<double>::Det(jac_vec[i]) * int_points[i].Weight();
        }
    }


    void DetermineIntegrationMethodAndShapeFunctionValues(const GeometryType& rGeom, const SizeType MaterialPointsPerElement,
        IntegrationMethod& rIntegrationMethod, Matrix& rN)
    {
        const GeometryData::KratosGeometryType geo_type = rGeom.GetGeometryType();

        if (geo_type == GeometryData::KratosGeometryType::Kratos_Triangle2D3)
        {
            switch (MaterialPointsPerElement)
            {
            case 1:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
                break;
            case 3:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
                break;
            case 6:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_4;
                break;
            case 12:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_5;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_ELEMENT ";
                err_msg += "(" + std::to_string(MaterialPointsPerElement) + ")";
                err_msg += " is not available for Triangular elements\n";
                err_msg += "Available options are: 1, 3, 6, 12.\n";
                KRATOS_ERROR <<  err_msg << std::endl;
                break;
            }
        }
        else if (geo_type == GeometryData::KratosGeometryType::Kratos_Tetrahedra3D4)
        {
            switch (MaterialPointsPerElement)
            {
            case 1:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
                break;
            case 4:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
                break;
            case 8:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_3;
                break;
            case 14:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_4;
                break;
            case 24:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_5;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_ELEMENT ";
                err_msg += "(" + std::to_string(MaterialPointsPerElement) + ")";
                err_msg += " is not available for Tetrahedral elements\n";
                err_msg += "Available options are: 1, 4, 8, 14 and 24.\n";
                KRATOS_ERROR <<  err_msg << std::endl;
                break;
            }
        }
        else if (geo_type == GeometryData::KratosGeometryType::Kratos_Quadrilateral2D4)
        {
            switch (MaterialPointsPerElement)
            {
            case 1:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
                break;
            case 4:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
                break;
            case 9:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_3;
                break;
            case 16:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_4;
                break;
            case 25:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_5;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_ELEMENT ";
                err_msg += "(" + std::to_string(MaterialPointsPerElement) + ")";
                err_msg += " is not available for Quadrilateral elements\n";
                err_msg += "Available options are: 1, 4, 9, 16 and 25.\n";
                KRATOS_ERROR <<  err_msg << std::endl;
                break;
            }
        }
        else if (geo_type == GeometryData::KratosGeometryType::Kratos_Hexahedra3D8)
        {
            switch (MaterialPointsPerElement)
            {
            case 1:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
                break;
            case 8:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
                break;
            case 27:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_3;
                break;
            case 64:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_4;
                break;
            case 125:
                rIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_5;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_ELEMENT ";
                err_msg += "(" + std::to_string(MaterialPointsPerElement) + ")";
                err_msg += " is not available for Hexahedral elements\n";
                err_msg += "Available options are: 1, 8, 27, 64 and 125.\n";
                KRATOS_ERROR <<  err_msg << std::endl;
                break;
            }
        }
        else
        {
            KRATOS_ERROR << "Material point generation is not available for element geometry type "
                << rGeom.Name() << ". Available geometries are: Triangle2D3, Quadrilateral2D4, "
                << "Tetrahedra3D4 and Hexahedra3D8." << std::endl;
        }
        rN = rGeom.ShapeFunctionsValues(rIntegrationMethod);
    }

    void DetermineGeometryIntegrationMethod(const GeometryType& rGeom, const SizeType MaterialPointsPerCondition,
        IndexType& rNumPointsPerSpan)
    {
        const GeometryData::KratosGeometryType geo_type = rGeom.GetGeometryType();
        const SizeType domain_size = rGeom.WorkingSpaceDimension();

        if (geo_type == GeometryData::KratosGeometryType::Kratos_Line2D2  || geo_type == GeometryData::KratosGeometryType::Kratos_Line3D2)
        {
            if (MaterialPointsPerCondition>0 && MaterialPointsPerCondition<6)
                rNumPointsPerSpan = MaterialPointsPerCondition;
            else{
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_CONDITION ";
                err_msg += "(" + std::to_string(MaterialPointsPerCondition) + ")";
                err_msg += " is not available for Line" + std::to_string(domain_size) + "D.\n";
                err_msg += "Available options are: 1, 2, 3, 4 and 5.";
                KRATOS_ERROR <<  err_msg << std::endl;
            }

        }
        else if (geo_type == GeometryData::KratosGeometryType::Kratos_Triangle3D3)
        {
            switch (MaterialPointsPerCondition)
            {
            case 1:
                rNumPointsPerSpan = 1;
                break;
            case 3:
                rNumPointsPerSpan = 2;
                break;
            case 6:
                rNumPointsPerSpan = 4;
                break;
            case 12:
                rNumPointsPerSpan = 5;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_CONDITION: ";
                err_msg += "(" + std::to_string(MaterialPointsPerCondition) + ")";
                err_msg += " is not available for triangles (3D).\n";
                err_msg += "Available options are: 1, 3, 6 and 12.";
                KRATOS_ERROR << err_msg << std::endl;
                break;
            }

        }
        else if (geo_type == GeometryData::KratosGeometryType::Kratos_Quadrilateral3D4)
        {
            switch (MaterialPointsPerCondition)
            {
            case 1:
                rNumPointsPerSpan = 1;
                break;
            case 4:
                rNumPointsPerSpan = 2;
                break;
            case 9:
                rNumPointsPerSpan = 3;
                break;
            case 16:
                rNumPointsPerSpan = 4;
                break;
            default:
                std::string err_msg = "The input number of MATERIAL_POINTS_PER_CONDITION ";
                err_msg += "(" + std::to_string(MaterialPointsPerCondition) + ")";
                err_msg += " is not available for quadrilaterals (3D).\n";
                err_msg += "Available options are: 1, 4, 9 and 16.";
                KRATOS_ERROR <<  err_msg << std::endl;
                break;
            }

        }
        else
        {
            KRATOS_ERROR << "Material point condition generation is not available for condition geometry type "
                << rGeom.Name() << ". Available geometries are: Line2D2, Line3D2, Triangle3D3 and "
                << "Quadrilateral3D4." << std::endl;
        }
    }

    void GenerateLagrangeNodes(ModelPart& rBackgroundGridModelPart)
    {
        for (int i = 0; i < static_cast<int>(rBackgroundGridModelPart.Elements().size()); ++i)
        {
            const auto element_itr = (rBackgroundGridModelPart.ElementsBegin() + i);

            // Lagrange nodes may have been already created (e.g. by another Lagrange condition process)
            if (element_itr->GetGeometry().Has(MPC_LAGRANGE_NODE)) continue;

            const auto coord = element_itr->GetGeometry().Center();
            const int id = rBackgroundGridModelPart.GetRootModelPart().Nodes().back().Id();
            auto const p_new_node = rBackgroundGridModelPart.CreateNewNode(id + 1, coord[0], coord[1], coord[2]);

            p_new_node->AddDof(VECTOR_LAGRANGE_MULTIPLIER_X,WEIGHTED_VECTOR_RESIDUAL_X);
            p_new_node->AddDof(VECTOR_LAGRANGE_MULTIPLIER_Y,WEIGHTED_VECTOR_RESIDUAL_Y);
            p_new_node->AddDof(VECTOR_LAGRANGE_MULTIPLIER_Z,WEIGHTED_VECTOR_RESIDUAL_Z);

            p_new_node->AddDof(DISPLACEMENT_X,REACTION_X);
            p_new_node->AddDof(DISPLACEMENT_Y,REACTION_Y);
            p_new_node->AddDof(DISPLACEMENT_Z,REACTION_Z);

            element_itr->GetGeometry().SetValue(MPC_LAGRANGE_NODE, p_new_node);
        }
    }
    //
    // Specializing the functions for the templates
    //


    template void GenerateMaterialPointElement<2>(ModelPart& rBackgroundGridModelPart,
                                        ModelPart& rInitialModelPart,
                                        ModelPart& rMPMModelPart,
                                        bool IsMixedFormulation);
    template void GenerateMaterialPointElement<3>(ModelPart& rBackgroundGridModelPart,
                                        ModelPart& rInitialModelPart,
                                        ModelPart& rMPMModelPart,
                                        bool IsMixedFormulation);

    template void GenerateMaterialPointCondition<2>(ModelPart& rBackgroundGridModelPart,
                                            ModelPart& rInitialModelPart,
                                            ModelPart& rMPMModelPart);
    template void GenerateMaterialPointCondition<3>(ModelPart& rBackgroundGridModelPart,
                                            ModelPart& rInitialModelPart,
                                            ModelPart& rMPMModelPart);

} // end namespace Kratos::MaterialPointGeneratorUtility
