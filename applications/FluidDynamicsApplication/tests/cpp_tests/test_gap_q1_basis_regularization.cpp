#include <array>
#include <cmath>

#include "custom_utilities/gap_q1_basis_regularization.h"
#include "custom_elements/data_containers/time_integrated_qs_vms/time_integrated_qs_vms_data.h"
#include "custom_elements/data_containers/qs_vms/gap_qs_vms_data.h"
#include "custom_elements/data_containers/two_fluid_fractional_navier_stokes/two_fluid_navier_stokes_fractional_convection_data.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

namespace Kratos::Testing {

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationValuesAndGradients, FluidDynamicsApplicationFastSuite)
{
    using Utility = GapQ1BasisRegularization;
    const Utility::PointType lower{{0.0, 0.0}}, upper{{1.0, 1.0}};
    for (const Utility::PointType point : {Utility::PointType{{0.5, 0.5}},
                                         Utility::PointType{{1.5, 0.5}},
                                         Utility::PointType{{2.5, 0.3}},
                                         Utility::PointType{{2.5, 2.0}}}) {
        const auto value = Utility::Evaluate(lower, upper, point, true, 1.0, 1.0);
        double sum = 0.0;
        Utility::PointType gradient_sum{{0.0, 0.0}};
        for (std::size_t i = 0; i < 4; ++i) {
            sum += value.values[i];
            for (std::size_t j = 0; j < 2; ++j) gradient_sum[j] += value.gradients[i][j];
        }
        KRATOS_EXPECT_NEAR(sum, 1.0, 1e-12);
        KRATOS_EXPECT_NEAR(gradient_sum[0], 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(gradient_sum[1], 0.0, 1e-12);
        constexpr double epsilon = 1e-6;
        for (std::size_t j = 0; j < 2; ++j) {
            auto plus = point, minus = point;
            plus[j] += epsilon;
            minus[j] -= epsilon;
            const auto forward = Utility::Evaluate(lower, upper, plus, true, 1.0, 1.0);
            const auto backward = Utility::Evaluate(lower, upper, minus, true, 1.0, 1.0);
            for (std::size_t i = 0; i < 4; ++i) {
                KRATOS_EXPECT_NEAR(value.gradients[i][j],
                    (forward.values[i] - backward.values[i]) / (2.0 * epsilon), 1e-8);
            }
        }
        if (point[0] <= 2.0 && point[1] <= 1.0) {
            const auto original = Utility::Evaluate(lower, upper, point, false, 1.0, 1.0);
            for (std::size_t i = 0; i < 4; ++i) {
                KRATOS_EXPECT_NEAR(value.values[i], original.values[i], 1e-12);
                for (std::size_t j = 0; j < 2; ++j)
                    KRATOS_EXPECT_NEAR(value.gradients[i][j], original.gradients[i][j], 1e-12);
            }
        }
    }
    const auto far = Utility::Evaluate(lower, upper, {{101.0, 0.0}}, true, 1.0, 1.0);
    KRATOS_EXPECT_NEAR(far.mapped_point[0], 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(far.mapped_point[1], 0.0, 1e-12);
    const auto disabled = Utility::Evaluate(lower, upper, {{101.0, 0.0}}, false, 1.0, 1.0);
    KRATOS_EXPECT_NEAR(disabled.mapped_point[0], 101.0, 1e-12);
    KRATOS_EXPECT_NEAR(disabled.values[1], 101.0, 1e-12);
    const auto zero_onset = Utility::Evaluate(lower, upper, {{2.0, 0.5}}, true, 0.0, 1.0);
    KRATOS_EXPECT_NEAR(zero_onset.mapped_point[0], 2.0 - std::exp(-1.0), 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationOnsetAndWall, FluidDynamicsApplicationFastSuite)
{
    using Utility = GapQ1BasisRegularization;
    const Utility::PointType lower{{0.0, 0.0}}, upper{{1.0, 1.0}};
    const auto at_onset = Utility::Evaluate(lower, upper, {{0.0, 2.0}}, true, 1.0, 1.0);
    const auto beyond_onset = Utility::Evaluate(lower, upper, {{0.0, 2.0 + 1e-7}}, true, 1.0, 1.0);
    KRATOS_EXPECT_NEAR(beyond_onset.mapped_point[0], 0.0, 1e-14);
    for (std::size_t i = 0; i < 4; ++i) {
        KRATOS_EXPECT_NEAR(beyond_onset.values[i], at_onset.values[i], 2e-7);
        for (std::size_t j = 0; j < 2; ++j)
            KRATOS_EXPECT_NEAR(beyond_onset.gradients[i][j], at_onset.gradients[i][j], 2e-7);
    }
    // The wall-normal Q1 trace is zero when the two wall nodes are fixed.
    const auto wall = Utility::Evaluate(lower, upper, {{0.0, 8.0}}, true, 1.0, 1.0);
    KRATOS_EXPECT_NEAR(wall.values[1], 0.0, 1e-14);
    KRATOS_EXPECT_NEAR(wall.values[2], 0.0, 1e-14);

    // Beyond onset the map is continuous at an edge-to-corner transition,
    // but its transverse derivative has distinct one-sided limits.
    const auto edge = Utility::Evaluate(lower, upper, {{0.0, 3.0}}, true, 1.0, 1.0);
    const auto corner = Utility::Evaluate(lower, upper, {{-1e-8, 3.0}}, true, 1.0, 1.0);
    KRATOS_EXPECT_NEAR(edge.mapped_point[0], corner.mapped_point[0], 1e-7);
    KRATOS_EXPECT_NEAR(edge.jacobian[0][0], 1.0, 1e-12);
    KRATOS_EXPECT_LT(corner.jacobian[0][0], 1.0);
}

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationIndependentPressure, FluidDynamicsApplicationFastSuite)
{
    GapQSVMSData data;
    data.HasGapBasisRegularization = true;
    data.RegularizeGapVelocity = true;
    data.RegularizeGapPressure = false;
    data.GapBasisOnset = 1.0;
    data.GapBasisDecay = 1.0;
    data.GapParentLower = {{0.0, 0.0}};
    data.GapParentUpper = {{1.0, 1.0}};
    Matrix shapes(1, 4);
    shapes(0, 0) = -0.75; shapes(0, 1) = 1.25;
    shapes(0, 2) = 1.25; shapes(0, 3) = -0.75;
    BoundedMatrix<double, 4, 2> gradients;
    gradients(0,0) = -0.5; gradients(0,1) = 1.5;
    gradients(1,0) = 0.5; gradients(1,1) = -2.5;
    gradients(2,0) = 0.5; gradients(2,1) = 2.5;
    gradients(3,0) = -0.5; gradients(3,1) = -1.5;
    data.UpdateGeometryValues(0, 0.25, row(shapes, 0), gradients);
    KRATOS_EXPECT_NEAR(data.Weight, 0.25, 1e-14);
    KRATOS_EXPECT_NEAR(data.PressureN[1], 1.25, 1e-14);
    KRATOS_EXPECT_NEAR(data.PressureDN_DX(1, 1), -2.5, 1e-14);
    KRATOS_EXPECT_LT(data.N[1], data.PressureN[1]);
    data.RegularizeGapVelocity = false;
    data.RegularizeGapPressure = true;
    data.UpdateGeometryValues(0, 0.25, row(shapes, 0), gradients);
    KRATOS_EXPECT_NEAR(data.N[1], 1.25, 1e-14);
    KRATOS_EXPECT_LT(data.PressureN[1], data.N[1]);
}

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationConvectionData, FluidDynamicsApplicationFastSuite)
{
    TwoFluidNavierStokesFractionalConvectionData<2, 4> data;
    data.RegularizeGapVelocity = true;
    data.GapBasisOnset = 1.0;
    data.GapBasisDecay = 1.0;
    data.GapParentLower = {{0.0, 0.0}};
    data.GapParentUpper = {{1.0, 1.0}};
    Matrix shapes(1, 4);
    shapes(0, 0) = -0.75; shapes(0, 1) = 1.25;
    shapes(0, 2) = 1.25; shapes(0, 3) = -0.75;
    BoundedMatrix<double, 4, 2> gradients;
    gradients(0,0) = -0.5; gradients(0,1) = 1.5;
    gradients(1,0) = 0.5; gradients(1,1) = -2.5;
    gradients(2,0) = 0.5; gradients(2,1) = 2.5;
    gradients(3,0) = -0.5; gradients(3,1) = -1.5;
    data.UpdateGeometryValues(0, 0.25, row(shapes, 0), gradients);
    const auto expected = GapQ1BasisRegularization::Evaluate({{0.0, 0.0}}, {{1.0, 1.0}},
                                                              {{2.5, 0.5}}, true, 1.0, 1.0);
    for (std::size_t i = 0; i < 4; ++i) {
        KRATOS_EXPECT_NEAR(data.N[i], expected.values[i], 1e-12);
        for (std::size_t d = 0; d < 2; ++d)
            KRATOS_EXPECT_NEAR(data.DN_DX(i, d), expected.gradients[i][d], 1e-12);
    }
    KRATOS_EXPECT_NEAR(data.Weight, 0.25, 1e-14);
}

} // namespace Kratos::Testing
