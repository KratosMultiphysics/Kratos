// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Ignasi de Pouplana,
//                   Vahid Galavi
//

// External includes
#include <memory>

#include "spaces/default_spaces.h"

// Project includes
#include "custom_python/add_custom_strategies_to_python.h"
#include "custom_utilities/convergence_criteria_factory.hpp"
#include "includes/kratos_parameters.h"

// strategies
#include "custom_strategies/strategies/geo_mechanics_newton_raphson_erosion_process_strategy.hpp"
#include "custom_strategies/strategies/geo_mechanics_newton_raphson_strategy.hpp"
#include "custom_strategies/strategies/geo_mechanics_newton_raphson_strategy_with_seepage.hpp"
#include "custom_strategies/strategies/geo_mechanics_quasi_newton_strategy.hpp"
#include "solving_strategies/strategies/solving_strategy.h"

// builders and solvers
#include "custom_strategies/builder_and_solvers/residualbased_block_builder_and_solver_with_mass_and_damping.hpp"

// schemes
#include "custom_strategies/schemes/backward_euler_T_scheme.hpp"
#include "custom_strategies/schemes/backward_euler_quasistatic_Pw_scheme.hpp"
#include "custom_strategies/schemes/backward_euler_quasistatic_U_Pw_scheme.hpp"
#include "custom_strategies/schemes/generalized_newmark_T_scheme.hpp"
#include "custom_strategies/schemes/geomechanics_static_scheme.hpp"
#include "custom_strategies/schemes/load_stepping_scheme.hpp"
#include "custom_strategies/schemes/newmark_dynamic_U_Pw_scheme.hpp"
#include "custom_strategies/schemes/newmark_quasistatic_Pw_scheme.hpp"
#include "custom_strategies/schemes/newmark_quasistatic_U_Pw_scheme.hpp"
#include "custom_strategies/schemes/newmark_quasistatic_damped_U_Pw_scheme.hpp"

// linear solvers
#include "linear_solvers/linear_solver.h"

namespace Kratos::Python
{

void AddCustomStrategiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    using SparseSpaceType = TDefaultSparseSpace<double>;
    using LocalSpaceType  = TDefaultDenseSpace<double>;

    using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;
    using BaseSolvingStrategyType = ImplicitSolvingStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using BaseSchemeType = Scheme<SparseSpaceType, LocalSpaceType>;
    using BuilderAndSolverType = BuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using ConvergenceCriteriaType = ConvergenceCriteria<SparseSpaceType, LocalSpaceType>;
    using ResidualCriteriaType = ResidualCriteria<SparseSpaceType, LocalSpaceType>;
    using GeoMechanicsResidualCriteriaType =
        GeoMechanicsResidualCriteria<SparseSpaceType, LocalSpaceType>;
    using ResidualRepresentation = GeoMechanicsResidualCriteriaType::ResidualRepresentation;
    using ConvergenceCriteriaFactoryType =
        ConvergenceCriteriaFactory<SparseSpaceType, LocalSpaceType>;

    using NewmarkQuasistaticUPwSchemeType = NewmarkQuasistaticUPwScheme<SparseSpaceType, LocalSpaceType>;
    using NewmarkQuasistaticDampedUPwSchemeType =
        NewmarkQuasistaticDampedUPwScheme<SparseSpaceType, LocalSpaceType>;
    using NewmarkDynamicUPwSchemeType = NewmarkDynamicUPwScheme<SparseSpaceType, LocalSpaceType>;
    using NewmarkQuasistaticPwSchemeType = NewmarkQuasistaticPwScheme<SparseSpaceType, LocalSpaceType>;
    using NewmarkQuasistaticTSchemeType = GeneralizedNewmarkTScheme<SparseSpaceType, LocalSpaceType>;

    using BackwardEulerQuasistaticUPwSchemeType =
        BackwardEulerQuasistaticUPwScheme<SparseSpaceType, LocalSpaceType>;
    using BackwardEulerQuasistaticPwSchemeType =
        BackwardEulerQuasistaticPwScheme<SparseSpaceType, LocalSpaceType>;
    using BackwardEulerQuasistaticTSchemeType = BackwardEulerTScheme<SparseSpaceType, LocalSpaceType>;

    using GeoStaticSchemeType       = GeoMechanicsStaticScheme<SparseSpaceType, LocalSpaceType>;
    using GeoLoadSteppingSchemeType = LoadSteppingScheme<SparseSpaceType, LocalSpaceType>;

    using GeoMechanicsNewtonRaphsonStrategyType =
        GeoMechanicsNewtonRaphsonStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using GeoMechanicsQuasiNewtonStrategyType =
        GeoMechanicsQuasiNewtonStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using GeoMechanicsNewtonRaphsonErosionProcessStrategyType =
        GeoMechanicsNewtonRaphsonErosionProcessStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using GeoMechanicsNewtonRaphsonStrategyWithSeepageType =
        GeoMechanicsNewtonRaphsonStrategyWithSeepage<SparseSpaceType, LocalSpaceType, LinearSolverType>;

    py::enum_<ResidualRepresentation>(m, "GeoMechanicsResidualRepresentation", py::module_local(),
                                      "Residual representation used by the GeoMechanics residual criterion.")
        .value("Raw", ResidualRepresentation::Raw, "Excludes master and slave residual DOFs.")
        .value("ConstraintReduced", ResidualRepresentation::ConstraintReduced,
               "Retains independent master residual DOFs and excludes slave DOFs.");

    py::class_<GeoMechanicsResidualCriteriaType, std::shared_ptr<GeoMechanicsResidualCriteriaType>,
               ResidualCriteriaType>(
        m, "GeoMechanicsResidualCriteria", py::module_local(),
        "Residual convergence criterion with configurable MPC residual representation.")
        .def(py::init<Parameters, ResidualRepresentation>(), py::arg("parameters"),
             py::arg("representation"),
             "Constructs the criterion from tolerance parameters and a residual representation.")
        .def("GetResidualRepresentation",
             &GeoMechanicsResidualCriteriaType::GetResidualRepresentation,
             "Returns the residual representation used by this criterion.");

    m.def(
        "CreateGeoMechanicsResidualCriterion",
        [](const Parameters& rSolverSettings) {
            Parameters solver_settings(rSolverSettings.WriteJsonString());
            if (solver_settings.Has("convergence_criterion")) {
                solver_settings["convergence_criterion"].SetString("residual_criterion");
            } else {
                solver_settings.AddString("convergence_criterion", "residual_criterion");
            }

            if (solver_settings.Has("residual_representation") &&
                solver_settings["residual_representation"].GetString().empty()) {
                solver_settings.RemoveValue("residual_representation");
            }

            auto p_criterion = ConvergenceCriteriaFactoryType::Create(solver_settings);
            auto p_residual_criterion =
                std::dynamic_pointer_cast<GeoMechanicsResidualCriteriaType>(p_criterion);
            KRATOS_ERROR_IF_NOT(p_residual_criterion)
                << "The convergence criteria factory did not create a GeoMechanics residual criterion."
                << std::endl;
            return p_residual_criterion;
        },
        py::arg("solver_settings"),
        "Creates a GeoMechanics residual criterion using the convergence criteria factory.");

    py::class_<NewmarkQuasistaticUPwSchemeType, typename NewmarkQuasistaticUPwSchemeType::Pointer, BaseSchemeType>(
        m, "NewmarkQuasistaticUPwScheme", py::module_local())
        .def(py::init<double, double, double>());

    py::class_<NewmarkQuasistaticDampedUPwSchemeType, typename NewmarkQuasistaticDampedUPwSchemeType::Pointer, BaseSchemeType>(
        m, "NewmarkQuasistaticDampedUPwScheme", py::module_local())
        .def(py::init<double, double, double>());

    py::class_<NewmarkDynamicUPwSchemeType, typename NewmarkDynamicUPwSchemeType::Pointer, BaseSchemeType>(
        m, "NewmarkDynamicUPwScheme", py::module_local())
        .def(py::init<double, double, double>());

    py::class_<NewmarkQuasistaticPwSchemeType, typename NewmarkQuasistaticPwSchemeType::Pointer, BaseSchemeType>(
        m, "NewmarkQuasistaticPwScheme")
        .def(py::init<double>());

    py::class_<NewmarkQuasistaticTSchemeType, typename NewmarkQuasistaticTSchemeType::Pointer, BaseSchemeType>(
        m, "GeneralizedNewmarkTScheme")
        .def(py::init<double>());

    py::class_<BackwardEulerQuasistaticUPwSchemeType, typename BackwardEulerQuasistaticUPwSchemeType::Pointer, BaseSchemeType>(
        m, "BackwardEulerQuasistaticUPwScheme")
        .def(py::init<>());

    py::class_<BackwardEulerQuasistaticPwSchemeType, typename BackwardEulerQuasistaticPwSchemeType::Pointer, BaseSchemeType>(
        m, "BackwardEulerQuasistaticPwScheme")
        .def(py::init<>());

    py::class_<BackwardEulerQuasistaticTSchemeType, typename BackwardEulerQuasistaticTSchemeType::Pointer, BaseSchemeType>(
        m, "BackwardEulerTScheme")
        .def(py::init<>());

    py::class_<GeoStaticSchemeType, typename GeoStaticSchemeType::Pointer, BaseSchemeType>(
        m, "GeoStaticScheme")
        .def(py::init<>());

    py::class_<GeoLoadSteppingSchemeType, typename GeoLoadSteppingSchemeType::Pointer, BaseSchemeType>(
        m, "GeoLoadSteppingScheme")
        .def(py::init<>());

    py::class_<GeoMechanicsNewtonRaphsonStrategyType, typename GeoMechanicsNewtonRaphsonStrategyType::Pointer, BaseSolvingStrategyType>(
        m, "GeoMechanicsNewtonRaphsonStrategy")
        .def(py::init<ModelPart&, BaseSchemeType::Pointer, ConvergenceCriteriaType::Pointer,
                      BuilderAndSolverType::Pointer, Parameters&, int, bool, bool, bool>());

    py::class_<GeoMechanicsQuasiNewtonStrategyType, typename GeoMechanicsQuasiNewtonStrategyType::Pointer, BaseSolvingStrategyType>(
        m, "GeoMechanicsQuasiNewtonStrategy")
        .def(py::init<ModelPart&, BaseSchemeType::Pointer, ConvergenceCriteriaType::Pointer,
                      BuilderAndSolverType::Pointer, Parameters&, int, bool, bool, bool>());

    py::class_<GeoMechanicsNewtonRaphsonErosionProcessStrategyType,
               typename GeoMechanicsNewtonRaphsonErosionProcessStrategyType::Pointer, BaseSolvingStrategyType>(
        m, "GeoMechanicsNewtonRaphsonErosionProcessStrategy")
        .def(py::init<ModelPart&, BaseSchemeType::Pointer, ConvergenceCriteriaType::Pointer,
                      BuilderAndSolverType::Pointer, Parameters&, int, bool, bool, bool>());

    py::class_<GeoMechanicsNewtonRaphsonStrategyWithSeepageType, typename GeoMechanicsNewtonRaphsonStrategyWithSeepageType::Pointer, BaseSolvingStrategyType>(
        m, "GeoMechanicsNewtonRaphsonStrategyWithSeepage")
        .def(py::init<ModelPart&, BaseSchemeType::Pointer, ConvergenceCriteriaType::Pointer,
                      BuilderAndSolverType::Pointer, const Parameters&, int, bool, bool, bool>());

    using ResidualBasedBlockBuilderAndSolverWithMassAndDampingType =
        ResidualBasedBlockBuilderAndSolverWithMassAndDamping<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    py::class_<ResidualBasedBlockBuilderAndSolverWithMassAndDampingType,
               ResidualBasedBlockBuilderAndSolverWithMassAndDampingType::Pointer, BuilderAndSolverType>(
        m, "ResidualBasedBlockBuilderAndSolverWithMassAndDamping")
        .def(py::init<LinearSolverType::Pointer>())
        .def(py::init<LinearSolverType::Pointer, Parameters>());
}

} // Namespace Kratos::Python
