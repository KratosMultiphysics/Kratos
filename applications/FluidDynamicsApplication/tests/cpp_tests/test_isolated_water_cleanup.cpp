// BSD License, Kratos default license: kratos/license.txt
#include "custom_utilities/isolated_water_cleanup_utility.h"
#include "custom_utilities/fixed_solid_level_set_area.h"
#include "containers/model.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

namespace Kratos::Testing {
namespace {
using Cleanup = IsolatedWaterCleanupUtility2D;

void MakeCleanupMesh(ModelPart& rLevel, ModelPart& rFluid)
{
    rLevel.AddNodalSolutionStepVariable(DISTANCE);
    auto p_level_properties = rLevel.CreateNewProperties(1);
    for (std::size_t j=0; j<7; ++j) for (std::size_t i=0; i<7; ++i) {
        auto p_node = rLevel.CreateNewNode(7*j+i+1, i/6.0, j/6.0, 0.0);
        p_node->FastGetSolutionStepValue(DISTANCE) = j == 0 ? -1.0 : 1.0;
    }
    std::size_t id=0;
    for (std::size_t j=0; j<6; ++j) for (std::size_t i=0; i<6; ++i) {
        const std::size_t a=7*j+i+1;
        rLevel.CreateNewElement("Element2D3N", ++id, {a,a+1,a+8}, p_level_properties);
        rLevel.CreateNewElement("Element2D3N", ++id, {a,a+8,a+7}, p_level_properties);
    }
    auto p_fluid_properties = rFluid.CreateNewProperties(1);
    rFluid.CreateNewNode(1,0.,0.,0.); rFluid.CreateNewNode(2,1.,0.,0.);
    rFluid.CreateNewNode(3,1.,1.,0.); rFluid.CreateNewNode(4,0.,1.,0.);
    rFluid.CreateNewElement("Element2D4N",1,{1,2,3,4},p_fluid_properties);
}

Cleanup::Polygon Droplet(double x, double y, double radius)
{
    return {{x,y+radius},{x+radius,y},{x,y-radius},{x-radius,y},{x,y+radius}};
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(IsolatedWaterCleanupBatchAndArea, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_level=model.CreateModelPart("Level");
    auto& r_fluid=model.CreateModelPart("Fluid");
    MakeCleanupMesh(r_level,r_fluid);
    r_level.GetNode(31).FastGetSolutionStepValue(DISTANCE)=-0.5; // (2/6, 4/6)
    r_level.GetNode(33).FastGetSolutionStepValue(DISTANCE)=-0.5; // (4/6, 4/6)
    const Cleanup::Polygon main{{0.,.1},{1.,.1}};
    const Cleanup::Contours contours{main,Droplet(2.0/6.0,4.0/6.0,.04),
                                          Droplet(4.0/6.0,4.0/6.0,.04)};
    const double before=FixedSolidLevelSetArea::WaterArea(r_level,{});
    std::size_t calls=0;
    const auto result=Cleanup::Execute(r_level,r_fluid,{},contours,1e-10,[&]() {
        ++calls; return Cleanup::Contours{main};
    });
    KRATOS_EXPECT_EQ(result.first.size(),2);
    KRATOS_EXPECT_EQ(calls,1);
    KRATOS_EXPECT_TRUE(r_level.GetNode(31).FastGetSolutionStepValue(DISTANCE)>0.0);
    KRATOS_EXPECT_TRUE(r_level.GetNode(33).FastGetSolutionStepValue(DISTANCE)>0.0);
    KRATOS_EXPECT_NEAR(result.second,FixedSolidLevelSetArea::WaterArea(r_level,{})-before,1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(IsolatedWaterCleanupPreservesAndRollsBack, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_level=model.CreateModelPart("Level");
    auto& r_fluid=model.CreateModelPart("Fluid");
    MakeCleanupMesh(r_level,r_fluid);
    auto& r_node=r_level.GetNode(31);
    r_node.FastGetSolutionStepValue(DISTANCE)=-0.5;
    const Cleanup::Polygon main{{0.,.1},{1.,.1}};
    auto bubble=Droplet(2.0/6.0,4.0/6.0,.04);
    std::reverse(bubble.begin(),bubble.end());
    const auto unchanged=Cleanup::Execute(r_level,r_fluid,{}, {main,bubble}, 1e-10,
        [&]() { KRATOS_ERROR << "Unexpected extraction"; return Cleanup::Contours{}; });
    KRATOS_EXPECT_TRUE(unchanged.first.empty());
    KRATOS_EXPECT_DOUBLE_EQ(r_node.FastGetSolutionStepValue(DISTANCE),-0.5);
    const auto drop=Droplet(2.0/6.0,4.0/6.0,.04);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        Cleanup::Execute(r_level,r_fluid,{}, {main,drop}, 1e-10,
            [&]() { return Cleanup::Contours{}; }),
        "would alter another interface");
    KRATOS_EXPECT_DOUBLE_EQ(r_node.FastGetSolutionStepValue(DISTANCE),-0.5);
}

KRATOS_TEST_CASE_IN_SUITE(IsolatedWaterCleanupRespectsCellSizeAndFixedNode, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_level=model.CreateModelPart("Level");
    auto& r_fluid=model.CreateModelPart("Fluid");
    MakeCleanupMesh(r_level,r_fluid);
    r_fluid.GetNode(2).X()=.1; r_fluid.GetNode(3).X()=.1;
    r_fluid.GetNode(3).Y()=.1; r_fluid.GetNode(4).Y()=.1;
    auto& r_node=r_level.GetNode(31);
    r_node.FastGetSolutionStepValue(DISTANCE)=-0.5;
    const Cleanup::Polygon main{{0.,.1},{1.,.1}};
    const auto large=Droplet(2.0/6.0,4.0/6.0,.11);
    auto unused=[]() { KRATOS_ERROR << "Unexpected extraction"; return Cleanup::Contours{}; };
    const auto unchanged=Cleanup::Execute(r_level,r_fluid,{}, {main,large}, 1e-10,unused);
    KRATOS_EXPECT_TRUE(unchanged.first.empty());
    const auto medium=Droplet(2.0/6.0,4.0/6.0,.075);
    const auto removed=Cleanup::Execute(r_level,r_fluid,{}, {main,medium}, 1e-10,
        [&]() { return Cleanup::Contours{main}; });
    KRATOS_EXPECT_EQ(removed.first.size(),1);
    KRATOS_EXPECT_TRUE(r_node.FastGetSolutionStepValue(DISTANCE)>0.0);
    KRATOS_EXPECT_NEAR(std::get<1>(removed.first[0]),.15,1e-12);
    KRATOS_EXPECT_NEAR(std::get<2>(removed.first[0]),.1,1e-12);
    r_node.FastGetSolutionStepValue(DISTANCE)=-0.5;
    r_node.AddDof(DISTANCE);
    r_node.Fix(DISTANCE);
    const auto small=Droplet(2.0/6.0,4.0/6.0,.02);
    const auto fixed=Cleanup::Execute(r_level,r_fluid,{}, {main,small}, 1e-10,unused);
    KRATOS_EXPECT_TRUE(fixed.first.empty());
    KRATOS_EXPECT_DOUBLE_EQ(r_node.FastGetSolutionStepValue(DISTANCE),-0.5);
}

KRATOS_TEST_CASE_IN_SUITE(IsolatedWaterCleanupConfigurableAreaFactor, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_level=model.CreateModelPart("Level");
    auto& r_fluid=model.CreateModelPart("Fluid");
    MakeCleanupMesh(r_level,r_fluid);
    r_fluid.GetNode(2).X()=.1; r_fluid.GetNode(3).X()=.1;
    r_fluid.GetNode(3).Y()=.1; r_fluid.GetNode(4).Y()=.1;
    auto& r_node=r_level.GetNode(31);
    r_node.FastGetSolutionStepValue(DISTANCE)=-0.5;
    const Cleanup::Polygon main{{0.,.1},{1.,.1}};
    // Diamond area .01125 lies between 1*h^2 and 2*h^2.
    const Cleanup::Contours contours{main,Droplet(2.0/6.0,4.0/6.0,.075)};
    std::size_t calls=0;
    const auto extract=[&]() { ++calls; return Cleanup::Contours{main}; };
    for (const double factor : {0.0,1.0}) {
        const auto retained=Cleanup::Execute(r_level,r_fluid,{},contours,1e-10,extract,true,factor);
        KRATOS_EXPECT_TRUE(retained.first.empty());
        KRATOS_EXPECT_DOUBLE_EQ(retained.second,0.0);
        KRATOS_EXPECT_DOUBLE_EQ(r_node.FastGetSolutionStepValue(DISTANCE),-0.5);
        KRATOS_EXPECT_EQ(calls,0);
    }
    const double before=FixedSolidLevelSetArea::WaterArea(r_level,{});
    const auto removed=Cleanup::Execute(r_level,r_fluid,{},contours,1e-10,extract,true,2.0);
    KRATOS_EXPECT_EQ(removed.first.size(),1);
    KRATOS_EXPECT_EQ(calls,1);
    KRATOS_EXPECT_NEAR(removed.second,FixedSolidLevelSetArea::WaterArea(r_level,{})-before,1e-12);
    r_node.FastGetSolutionStepValue(DISTANCE)=-0.5;
    const Cleanup::Contours larger{main,Droplet(2.0/6.0,4.0/6.0,.13)};
    const auto default_limit=Cleanup::Execute(r_level,r_fluid,{},larger,1e-10,extract);
    KRATOS_EXPECT_TRUE(default_limit.first.empty());
    const auto increased_limit=Cleanup::Execute(r_level,r_fluid,{},larger,1e-10,extract,true,4.0);
    KRATOS_EXPECT_EQ(increased_limit.first.size(),1);
    for (const double factor : {-1.0,std::numeric_limits<double>::infinity(),
                                std::numeric_limits<double>::quiet_NaN()}) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            Cleanup::Execute(r_level,r_fluid,{},contours,1e-10,extract,true,factor),
            "Cleanup area factor must be finite and nonnegative");
    }
}
} // namespace Kratos::Testing
