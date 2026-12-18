//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Pooyan Dadvand
//
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "testing/testing.h"
#include "includes/model_part_io.h"

namespace Kratos {
namespace Testing {

KRATOS_TEST_CASE_IN_SUITE(
    ModelPartIOSubModelPartsDivision, KratosCoreFastSuite) {
    Kratos::shared_ptr<std::iostream> p_input(new std::stringstream(
        R"input(
				Begin ModelPartData
                    DENSITY 2700.000000
				    BODY_FORCE [3] (0.000000,0.000000,0.000000)
				End ModelPartData

                Begin Properties  1
                    DENSITY 2700.000000
                    YOUNG_MODULUS 7000000.000000
                    POISSON_RATIO 0.300000
                    BODY_FORCE [3] (0.000000,0.000000,0.000000)
                    THICKNESS 1.000000
                End Properties

				Begin Nodes
                    1        0.0        0.0         0.0                               //node number, coord x, cord y, coord z
                    2        1.0        0.0         0.0                               //node number, coord x, cord y, coord z
                    3        1.0        1.0         0.0                               //node number, coord x, cord y, coord z
                    4        0.0        1.0         0.0                               //node number, coord x, cord y, coord z
				End Nodes

				Begin Elements Element2D3N
                    1 1 1 2 4  //the first column is the property
                    2 1 3 4 2
				End Elements

				Begin NodalData BOUNDARY
				    3
				End NodalData

				Begin NodalData DISPLACEMENT_X          //be careful, variables are case sensitive!
				    1 1 100.0                // pos1 is the node, pos2 (a 1) means that the DOF is fixed, then (position 3) we write the fixed displacement (in this case, temperature)
				End NodalData

				Begin NodalData DISPLACEMENT_Y
				    1 1 100.0
				End NodalData

				Begin NodalData FORCE_Y
				    3    0    5.0             //fixing it or not does not change anything since it is not a degree of freedom, it's just info that will be used by the condition
				End NodalData

				Begin Conditions LineCondition2D2N
				    1 1 1 2
                    2 1 3 4
				End Conditions

				Begin SubModelPart BasePart // Note that this would be a sub sub modelpart
                    Begin SubModelPartData
                        DENSITY 1700.000000
                        BODY_FORCE [3] (1.000000,1.000000,1.000000)
                    End SubModelPartData
                    Begin SubModelPartNodes
                        1
                        2
                    End SubModelPartNodes
                    Begin SubModelPart inner_part
                        Begin SubModelPartNodes
                                1
                        End SubModelPartNodes
                        Begin SubModelPartConditions
                                1
                        End SubModelPartConditions
                    End SubModelPart
                End SubModelPart
			)input"));

    Model current_model;

    ModelPartIO model_part_io(p_input);

    Kratos::shared_ptr<std::stringstream> p_output_0(new std::stringstream);
    Kratos::shared_ptr<std::stringstream> p_output_1(new std::stringstream);
    Kratos::shared_ptr<std::iostream> streams[2] = {p_output_0, p_output_1};

    constexpr std::size_t number_of_partitions = 2;
    constexpr std::size_t number_of_colors = 1;
    IO::GraphType domains_colored_graph(number_of_partitions, number_of_colors);
    domains_colored_graph(0, 0) = 1;
    domains_colored_graph(1, 0) = 0;

    IO::PartitioningInfo part_info;
    part_info.Graph = domains_colored_graph;
    part_info.NodesPartitions = {0, 0, 1, 1};
    part_info.ElementsPartitions = {0, 1};
    part_info.ConditionsPartitions = {0, 1};
    part_info.NodesAllPartitions = {{0}, {0, 1}, {1}, {0, 1}};
    part_info.ElementsAllPartitions = {{0}, {1}};
    part_info.ConditionsAllPartitions = {{0}, {1}};

    model_part_io.DivideInputToPartitions(streams, number_of_partitions, part_info);

    ModelPart& model_part_0 = current_model.CreateModelPart("Partition 0");
    model_part_0.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_0.AddNodalSolutionStepVariable(FORCE);
    model_part_0.AddNodalSolutionStepVariable(PARTITION_INDEX);
    model_part_0.GetCommunicator().SetNumberOfColors(number_of_colors);

    ModelPartIO * model_part_io_0 = new ModelPartIO(p_output_0);
    model_part_io_0->ReadModelPart(model_part_0);

    KRATOS_EXPECT_EQ(model_part_0.NumberOfNodes(), 3);
    KRATOS_EXPECT_EQ(model_part_0.NumberOfElements(), 1);
    KRATOS_EXPECT_EQ(model_part_0.NumberOfConditions(), 1);
    KRATOS_EXPECT_EQ(model_part_0.NumberOfSubModelParts(), 1);
    KRATOS_EXPECT_TRUE(model_part_0.HasSubModelPart("BasePart"));
    KRATOS_EXPECT_EQ(
        model_part_0.GetSubModelPart("BasePart").NumberOfNodes(), 2);
    KRATOS_EXPECT_EQ(
        model_part_0.GetSubModelPart("BasePart").NumberOfElements(), 0);
    KRATOS_EXPECT_EQ(
        model_part_0.GetSubModelPart("BasePart").NumberOfConditions(), 1);

    ModelPart& model_part_1 = current_model.CreateModelPart("Partition 1");
    model_part_1.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_1.AddNodalSolutionStepVariable(FORCE);
    model_part_1.AddNodalSolutionStepVariable(PARTITION_INDEX);
    model_part_1.GetCommunicator().SetNumberOfColors(number_of_colors + 1);

    ModelPartIO * model_part_io_1 = new ModelPartIO(p_output_1);
    model_part_io_1->ReadModelPart(model_part_1);

    KRATOS_EXPECT_TRUE(model_part_1.GetNode(3).Is(BOUNDARY));
    KRATOS_EXPECT_EQ(model_part_1.NumberOfNodes(), 3);
    KRATOS_EXPECT_EQ(model_part_1.NumberOfElements(), 1);
    KRATOS_EXPECT_EQ(model_part_1.NumberOfConditions(), 1);
    KRATOS_EXPECT_EQ(model_part_1.NumberOfSubModelParts(), 1);
    KRATOS_EXPECT_TRUE(model_part_1.HasSubModelPart("BasePart"));
    KRATOS_EXPECT_EQ(
        model_part_1.GetSubModelPart("BasePart").NumberOfNodes(), 1);
    KRATOS_EXPECT_EQ(
        model_part_1.GetSubModelPart("BasePart").NumberOfElements(), 0);
    KRATOS_EXPECT_EQ(
        model_part_1.GetSubModelPart("BasePart").NumberOfConditions(), 0);

    // Free the modelparts to prevent files still being opened
    delete model_part_io_0;
    delete model_part_io_1;

    //KRATOS_EXPECT_HAS_SUBSTRING(p_output_1->str(), R"/(Begin SubModelPart BaseNodes
    //Begin SubModelPartNodes
    //2
    //End SubModelPartNodes
    //End Mesh)/");
}

KRATOS_TEST_CASE_IN_SUITE(ModelPartIOWriteModelPart, KratosCoreFastSuite) {

    Model current_model;

    // Create a model part to write
    ModelPart& main_model_part = current_model.CreateModelPart("MainModelPart");
    main_model_part.SetBufferSize(1);
    Properties::Pointer p_properties_1(new Properties(1));
    p_properties_1->SetValue(DENSITY, 1000.0);
    p_properties_1->SetValue(VISCOSITY, 1E-05);
    main_model_part.AddProperties(p_properties_1);

    main_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    main_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    main_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    main_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);

    std::vector<ModelPart::IndexType> elem_nodes_1 = {1,2,4};
    std::vector<ModelPart::IndexType> elem_nodes_2 = {3,4,2};
    main_model_part.CreateNewElement("Element2D3N", 1, elem_nodes_1, p_properties_1);
    main_model_part.CreateNewElement("Element2D3N", 2, elem_nodes_2, p_properties_1);

    //elemental data
    Matrix stress = ScalarMatrix(2,2, 1.00);
    main_model_part.GetMesh().GetElement(1).SetValue(CAUCHY_STRESS_TENSOR,stress);
    bool is_restarted = true;
    main_model_part.GetMesh().GetElement(1).SetValue(IS_RESTARTED,is_restarted);
    int domain_size =2;
    main_model_part.GetMesh().GetElement(1).SetValue(DOMAIN_SIZE,domain_size);
    double temperature = 34.7;
    main_model_part.GetMesh().GetElement(1).SetValue(TEMPERATURE, temperature);
    double displacement_x = 1.2;
    main_model_part.GetMesh().GetElement(1).SetValue(DISPLACEMENT_X, displacement_x);


    std::vector<ModelPart::IndexType> cond_nodes_1 = {1,2};
    std::vector<ModelPart::IndexType> cond_nodes_2 = {3,4};
    std::vector<ModelPart::IndexType> cond_nodes_3 = {4};
    main_model_part.CreateNewCondition("LineCondition2D2N", 1, cond_nodes_1, p_properties_1);
    main_model_part.CreateNewCondition("LineCondition2D2N", 2, cond_nodes_2, p_properties_1);
    main_model_part.CreateNewCondition("PointCondition2D1N", 3, cond_nodes_3, p_properties_1);

    //conditional data
    main_model_part.GetMesh().GetCondition(1).SetValue(CAUCHY_STRESS_TENSOR,stress);
    main_model_part.GetMesh().GetCondition(1).SetValue(IS_RESTARTED,is_restarted);
    main_model_part.GetMesh().GetCondition(1).SetValue(DOMAIN_SIZE,domain_size);
    main_model_part.GetMesh().GetCondition(1).SetValue(TEMPERATURE, temperature);
    main_model_part.GetMesh().GetCondition(1).SetValue(DISPLACEMENT_X, displacement_x);

    ModelPart* p_sub_model_part = &main_model_part.CreateSubModelPart("SubModelPart");
    std::vector<ModelPart::IndexType> sub_model_part_nodes = {1,2,4};
    std::vector<ModelPart::IndexType> sub_model_part_elems = {1};
    std::vector<ModelPart::IndexType> sub_model_part_conds = {1,3};
    p_sub_model_part->AddNodes(sub_model_part_nodes);
    p_sub_model_part->AddElements(sub_model_part_elems);
    p_sub_model_part->AddConditions(sub_model_part_conds);

    // Create the output .mdpa file
    std::string output_file_name = "main_model_part_output";
    std::fstream output_file;
    output_file.open(output_file_name + ".mdpa", std::fstream::out);
    output_file.close();

    // Fill the output .mdpa file
    ModelPartIO * model_part_io_write = new ModelPartIO(output_file_name, IO::WRITE);
    model_part_io_write->WriteModelPart(main_model_part);

    // Read and check the written .mdpa file
    ModelPartIO * model_part_io_output = new ModelPartIO(output_file_name);
    ModelPart& main_model_part_output = current_model.CreateModelPart("MainModelPartOutput");
    model_part_io_output->ReadModelPart(main_model_part_output);

    // Assert results
    KRATOS_EXPECT_EQ(main_model_part_output.NumberOfProperties(), 1);
    KRATOS_EXPECT_EQ(main_model_part_output.NumberOfSubModelParts() ,1);
    KRATOS_EXPECT_EQ(main_model_part_output.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(main_model_part_output.NumberOfElements(), 2);
    KRATOS_EXPECT_EQ(main_model_part_output.NumberOfConditions(), 3);
    KRATOS_EXPECT_EQ(main_model_part_output.GetSubModelPart("SubModelPart").NumberOfNodes(), 3);
    KRATOS_EXPECT_EQ(main_model_part_output.GetSubModelPart("SubModelPart").NumberOfElements(), 1);
    KRATOS_EXPECT_EQ(main_model_part_output.GetSubModelPart("SubModelPart").NumberOfConditions(), 2);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetElement(1).GetValue(CAUCHY_STRESS_TENSOR)(1,1),1);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetElement(1).GetValue(IS_RESTARTED),is_restarted);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetElement(1).GetValue(DOMAIN_SIZE),domain_size);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetElement(1).GetValue(TEMPERATURE), temperature);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetElement(1).GetValue(DISPLACEMENT_X), displacement_x);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetCondition(1).GetValue(CAUCHY_STRESS_TENSOR)(1,1),1);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetCondition(1).GetValue(IS_RESTARTED),is_restarted);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetCondition(1).GetValue(DOMAIN_SIZE),domain_size);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetCondition(1).GetValue(TEMPERATURE), temperature);
    KRATOS_EXPECT_EQ(main_model_part_output.GetMesh().GetCondition(1).GetValue(DISPLACEMENT_X), displacement_x);

    // Free the modelparts to prevent files still being opened
    delete model_part_io_write;
    delete model_part_io_output;

    // Remove the generated files
    std::string aux_string_mdpa = output_file_name + ".mdpa";
    std::string aux_string_time = output_file_name + ".time";
    const char *mdpa_to_remove = aux_string_mdpa.c_str();
    const char *time_to_remove = aux_string_time.c_str();
    std::string error_msg = "Error deleting test output file: " + output_file_name;
    if (remove(mdpa_to_remove) != 0) {
        KRATOS_ERROR << error_msg + ".mdpa";
    }
    if (remove(time_to_remove) != 0) {
        KRATOS_ERROR << error_msg + ".time";
    }
}


KRATOS_TEST_CASE_IN_SUITE(ModelPartIOVariableNotInSolutionStepData, KratosCoreFastSuite) {
    Kratos::shared_ptr<std::iostream> p_input(new std::stringstream(
        R"input(
			    Begin Properties  0
                End Properties

				Begin Nodes
				       1        0.0        0.0         0.0
				       2        1.0        0.0         0.0
				       3        1.0        1.0         0.0
				       4        0.0        1.0         0.0
				End Nodes

				Begin Elements Element2D3N
				  1 0 1 2 4
				  2 0 3 4 2
				End Elements

				Begin NodalData DISPLACEMENT_X
				1 1 100.0
				End NodalData

				Begin NodalData DISPLACEMENT_Y
				1 1 100.0
				End NodalData

				Begin NodalData PRESSURE
				2 0 50.0
				End NodalData

				Begin NodalData TEMPERATURE
				4 0 33.0
				End NodalData

				Begin NodalData FORCE_Y
				3    0    5.0
				End NodalData
			)input"));

    Model current_model;

    // 1. Reading without IGNORE flag -> Error
    ModelPartIO default_model_part_io(p_input);

    ModelPart& model_part_0 = current_model.CreateModelPart("ErrorForce");
    model_part_0.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_0.AddNodalSolutionStepVariable(PRESSURE);
    model_part_0.AddNodalSolutionStepVariable(TEMPERATURE);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        default_model_part_io.ReadModelPart(model_part_0),
        "The nodal solution step container does not have this variable: FORCE_Y");

    ModelPart& model_part_1 = current_model.CreateModelPart("ErrorTemperature");
    model_part_1.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_1.AddNodalSolutionStepVariable(FORCE);
    model_part_1.AddNodalSolutionStepVariable(PRESSURE);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        default_model_part_io.ReadModelPart(model_part_1),
        "The nodal solution step container does not have this variable: TEMPERATURE");

    // 2. Reading with IGNORE flag -> Not set
    ModelPartIO ignore_model_part_io(p_input,ModelPartIO::READ|ModelPartIO::IGNORE_VARIABLES_ERROR);

    ModelPart& model_part_2 = current_model.CreateModelPart("IgnoreForce");
    model_part_0.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_0.AddNodalSolutionStepVariable(PRESSURE);
    model_part_0.AddNodalSolutionStepVariable(TEMPERATURE);

    ignore_model_part_io.ReadModelPart(model_part_2);
    KRATOS_EXPECT_EQ(model_part_2.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(model_part_2.NodesBegin()->Has(FORCE), false);

    ModelPart& model_part_3 = current_model.CreateModelPart("IgnoreTemperature");
    model_part_1.AddNodalSolutionStepVariable(DISPLACEMENT);
    model_part_1.AddNodalSolutionStepVariable(FORCE);
    model_part_1.AddNodalSolutionStepVariable(PRESSURE);

    ignore_model_part_io.ReadModelPart(model_part_3);
    KRATOS_EXPECT_EQ(model_part_3.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(model_part_3.NodesBegin()->Has(TEMPERATURE), false);
}

KRATOS_TEST_CASE_IN_SUITE(ModelPartIOReadConstraintsMasterVariables, KratosCoreFastSuite) {
    Kratos::shared_ptr<std::iostream> p_input(new std::stringstream(
        R"input(
                Begin Nodes
                    1    0.0    0.0    0.0
                    2    1.0    0.0    0.0
                    3    2.0    0.0    0.0
                    4    3.0    0.0    0.0
                End Nodes

                Begin Constraints LinearMasterSlaveConstraint ROTATION_X DISPLACEMENT_X DISPLACEMENT_Y DISPLACEMENT_Z
                    1 0.0 [0.5, 0.25, 0.25] 1 2 3 4
                End Constraints
            )input"));

    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(ROTATION);

    ModelPartIO(p_input).ReadModelPart(r_model_part);

    KRATOS_EXPECT_EQ(r_model_part.NumberOfMasterSlaveConstraints(), 1);
    const auto& r_constraint = r_model_part.GetMasterSlaveConstraint(1);

    const auto& r_slave_dofs = r_constraint.GetSlaveDofsVector();
    KRATOS_EXPECT_EQ(r_slave_dofs.size(), 1);
    KRATOS_EXPECT_EQ(r_slave_dofs[0]->Id(), 1);
    KRATOS_EXPECT_EQ(r_slave_dofs[0]->GetVariable().Name(), "ROTATION_X");

    const auto& r_master_dofs = r_constraint.GetMasterDofsVector();
    KRATOS_EXPECT_EQ(r_master_dofs.size(), 3);
    KRATOS_EXPECT_EQ(r_master_dofs[0]->Id(), 2);
    KRATOS_EXPECT_EQ(r_master_dofs[0]->GetVariable().Name(), "DISPLACEMENT_X");
    KRATOS_EXPECT_EQ(r_master_dofs[1]->Id(), 3);
    KRATOS_EXPECT_EQ(r_master_dofs[1]->GetVariable().Name(), "DISPLACEMENT_Y");
    KRATOS_EXPECT_EQ(r_master_dofs[2]->Id(), 4);
    KRATOS_EXPECT_EQ(r_master_dofs[2]->GetVariable().Name(), "DISPLACEMENT_Z");
}

KRATOS_TEST_CASE_IN_SUITE(ModelPartIOWriteConstraintsDifferentVariables, KratosCoreFastSuite) {
    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_node_1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_node_2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    // The third constraint has the variables of the previous ones swapped
    r_model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 1, *p_node_1, DISPLACEMENT_Y, *p_node_2, DISPLACEMENT_X, 1.0, 0.0);
    r_model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 2, *p_node_1, DISPLACEMENT_Y, *p_node_2, DISPLACEMENT_X, 1.0, 0.0);
    r_model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 3, *p_node_1, DISPLACEMENT_X, *p_node_2, DISPLACEMENT_Y, 1.0, 0.0);

    Kratos::shared_ptr<std::iostream> p_stream(new std::stringstream());
    ModelPartIO(p_stream, IO::WRITE | IO::SKIP_TIMER).WriteModelPart(r_model_part);

    ModelPart& r_read_model_part = current_model.CreateModelPart("Read");
    r_read_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    ModelPartIO(p_stream, IO::READ | IO::SKIP_TIMER).ReadModelPart(r_read_model_part);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfMasterSlaveConstraints(), 3);
    for (const auto& r_constraint : r_model_part.MasterSlaveConstraints()) {
        const auto& r_read_constraint = r_read_model_part.GetMasterSlaveConstraint(r_constraint.Id());

        const auto& r_slave_dof = *r_constraint.GetSlaveDofsVector()[0];
        const auto& r_read_slave_dof = *r_read_constraint.GetSlaveDofsVector()[0];
        KRATOS_EXPECT_EQ(r_read_slave_dof.Id(), r_slave_dof.Id());
        KRATOS_EXPECT_EQ(r_read_slave_dof.GetVariable().Name(), r_slave_dof.GetVariable().Name());

        const auto& r_master_dof = *r_constraint.GetMasterDofsVector()[0];
        const auto& r_read_master_dof = *r_read_constraint.GetMasterDofsVector()[0];
        KRATOS_EXPECT_EQ(r_read_master_dof.Id(), r_master_dof.Id());
        KRATOS_EXPECT_EQ(r_read_master_dof.GetVariable().Name(), r_master_dof.GetVariable().Name());
    }
}

KRATOS_TEST_CASE_IN_SUITE(ModelPartIOEmptyConstraintDeclarationThrows, KratosCoreFastSuite) {
    // The line after "Begin Constraints <Name>" carries the slave (first word) and
    // master variables. With an empty line, words.size()-1 underflows to ~SizeType(0)
    // (and words[0] reads out of bounds), used to read an absurd number of master
    // DOFs. Note that a single word is legal (1x0 constraints): only the empty case
    // must be rejected.
    Kratos::shared_ptr<std::iostream> p_input(new std::stringstream(
        R"input(
                Begin ModelPartData
                End ModelPartData

                Begin Constraints LinearMasterSlaveConstraint

                End Constraints
        )input"));

    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main");

    ModelPartIO model_part_io(p_input);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        model_part_io.ReadModelPart(r_model_part),
        "Empty constraint declaration line");
}

}  // namespace Testing.
}  // namespace Kratos.
