//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license:
// kratos/license.txt
//
//  Main authors:    Pooyan Dadvand
//
//

// System includes
#include <sstream>
#include <unordered_set>

// External includes

// Project includes
#include "containers/variables_list_data_value_container.h"
#include "includes/serializer.h"
#include "includes/stream_serializer.h"
#include "includes/variables.h"
#include "testing/testing.h"

namespace Kratos {
namespace Testing {

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerHas, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list=Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(NODAL_AREA);
    VariablesListDataValueContainer container(p_variables_list);

    KRATOS_EXPECT_TRUE(container.Has(NODAL_AREA));
    KRATOS_EXPECT_FALSE(container.Has(DISPLACEMENT));
}

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerHasComponent, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list=Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(DISPLACEMENT);
    VariablesListDataValueContainer container(p_variables_list);
 
    KRATOS_EXPECT_FALSE(container.Has(VELOCITY_X));
    KRATOS_EXPECT_FALSE(container.Has(VELOCITY_Y));
    KRATOS_EXPECT_FALSE(container.Has(VELOCITY_Z));

    KRATOS_EXPECT_TRUE(container.Has(DISPLACEMENT_X));
    KRATOS_EXPECT_TRUE(container.Has(DISPLACEMENT_Y));
    KRATOS_EXPECT_TRUE(container.Has(DISPLACEMENT_Z));
}

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerGetValue, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list=Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(ELEMENTAL_DISTANCES);
    VariablesListDataValueContainer container(p_variables_list);
    Vector original_distances(4);
    original_distances[0] = 0.00;
    original_distances[1] = 0.10;
    original_distances[2] = 0.20;
    original_distances[3] = 0.30;
    container.SetValue(ELEMENTAL_DISTANCES, original_distances);
    auto& distances = container.GetValue(ELEMENTAL_DISTANCES);

    for (std::size_t i = 0; i < distances.size(); i++)
        KRATOS_EXPECT_EQ(distances[i], original_distances[i]);
}

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerAddComponent, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list=Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(VELOCITY_Y);
    VariablesListDataValueContainer container(p_variables_list);
    array_1d<double, 3> original_velocity;
    original_velocity[0] = 0.00;
    original_velocity[1] = 0.10;
    original_velocity[2] = 0.20;

    container.SetValue(VELOCITY, original_velocity);

    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_X), original_velocity[0]);
    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_Y), original_velocity[1]);
    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_Z), original_velocity[2]);
}

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerGetComponentValue, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list=Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(VELOCITY);
    VariablesListDataValueContainer container(p_variables_list);
    array_1d<double, 3> original_velocity;
    original_velocity[0] = 0.00;
    original_velocity[1] = 0.10;
    original_velocity[2] = 0.20;

    container.SetValue(VELOCITY, original_velocity);

    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_X), original_velocity[0]);
    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_Y), original_velocity[1]);
    KRATOS_EXPECT_EQ(container.GetValue(VELOCITY_Z), original_velocity[2]);
}

KRATOS_TEST_CASE_IN_SUITE(VariablesListDataValueContainerDataOnlyReload, KratosCoreFastSuite) {
    VariablesList::Pointer p_variables_list = Kratos::make_intrusive<VariablesList>();
    p_variables_list->Add(DISPLACEMENT);
    p_variables_list->Add(NODAL_AREA);
    p_variables_list->Add(ELEMENTAL_DISTANCES);
    VariablesListDataValueContainer container(p_variables_list, 2);

    const array_1d<double, 3> disp_0{1.0, 2.0, 3.0};
    const array_1d<double, 3> disp_1{4.0, 5.0, 6.0};
    Vector dist_0(3);
    dist_0[0] = 0.1; dist_0[1] = 0.2; dist_0[2] = 0.3;
    Vector dist_1(3);
    dist_1[0] = 0.4; dist_1[1] = 0.5; dist_1[2] = 0.6;
    container.SetValue(DISPLACEMENT, disp_0, 0);
    container.SetValue(DISPLACEMENT, disp_1, 1);
    container.SetValue(NODAL_AREA, 1.5, 0);
    container.SetValue(NODAL_AREA, 2.5, 1);
    container.SetValue(ELEMENTAL_DISTANCES, dist_0, 0);
    container.SetValue(ELEMENTAL_DISTANCES, dist_1, 1);

    Serializer data_only_serializer(new std::stringstream(std::ios::binary | std::ios::in | std::ios::out), Serializer::SERIALIZER_NO_TRACE, true);
    data_only_serializer.save("Container", container);

    const auto* p_initial_data = container.Data();
    container.SetValue(DISPLACEMENT, array_1d<double, 3>{9.0, 9.0, 9.0}, 0);
    container.SetValue(NODAL_AREA, 99.0, 1);
    container.SetValue(ELEMENTAL_DISTANCES, Vector(2, 7.0), 0);

    // DataOnly reload with matching layout reuses the buffer in place.
    data_only_serializer.SetLoadState();
    data_only_serializer.load("Container", container);

    KRATOS_EXPECT_EQ(container.Data(), p_initial_data);
    KRATOS_EXPECT_EQ(container.QueueSize(), 2u);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(DISPLACEMENT, 0), disp_0);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(DISPLACEMENT, 1), disp_1);
    KRATOS_EXPECT_EQ(container.GetValue(NODAL_AREA, 0), 1.5);
    KRATOS_EXPECT_EQ(container.GetValue(NODAL_AREA, 1), 2.5);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(ELEMENTAL_DISTANCES, 0), dist_0);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(ELEMENTAL_DISTANCES, 1), dist_1);

    // DataOnly reload after queue-size change restores the saved queue size and values.
    container.Resize(3);
    data_only_serializer.SetLoadState();
    data_only_serializer.load("Container", container);

    KRATOS_EXPECT_EQ(container.QueueSize(), 2u);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(DISPLACEMENT, 0), disp_0);
    KRATOS_EXPECT_EQ(container.GetValue(NODAL_AREA, 1), 2.5);
    KRATOS_EXPECT_VECTOR_EQ(container.GetValue(ELEMENTAL_DISTANCES, 1), dist_1);

    // Non-DataOnly reload into a non-empty container replaces contents cleanly.
    StreamSerializer full_serializer;
    full_serializer.save("Container", container);
    container.SetValue(NODAL_AREA, -5.0, 0);
    full_serializer.load("Container", container);
    KRATOS_EXPECT_EQ(container.GetValue(NODAL_AREA, 0), 1.5);
}

}
} // namespace Kratos.
