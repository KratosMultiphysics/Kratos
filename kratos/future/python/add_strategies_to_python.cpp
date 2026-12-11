
//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "includes/define_python.h"

// Future Extensions
#include "future/containers/define_linear_algebra_serial.h"
#include "future/python/add_strategies_to_python.h"
#include "future/solving_strategies/builders/builder.h"
#include "future/solving_strategies/convergence_criteria/convergence_criteria.h"
#include "future/solving_strategies/convergence_criteria/residual_criteria.h"
#include "future/solving_strategies/convergence_criteria/solution_criteria.h"
#include "future/solving_strategies/schemes/bdf_scheme.h"
#include "future/solving_strategies/schemes/implicit_scheme.h"
#include "future/solving_strategies/schemes/static_scheme.h"
#include "future/solving_strategies/strategies/strategy.h"
#include "future/solving_strategies/strategies/implicit_strategy.h"
#include "future/solving_strategies/strategies/implicit_strategy_data.h"
#include "future/solving_strategies/strategies/linear_strategy.h"
#include "future/solving_strategies/strategies/newton_raphson_strategy.h"

namespace Kratos::Future::Python
{

namespace py = pybind11;

void AddStrategiesToPython(py::module& m)
{
    using ImplicitStrategyDataType = Future::ImplicitStrategyData<Future::SerialLinearAlgebraTraits>;
    py::class_<ImplicitStrategyDataType, typename ImplicitStrategyDataType::Pointer>(m, "ImplicitStrategyData")
        .def(py::init<>())
        .def("Clear", &ImplicitStrategyDataType::Clear)
        .def("RequiresEffectiveDofSet", &ImplicitStrategyDataType::RequiresEffectiveDofSet)
        .def("GetLinearSystem", py::overload_cast<>(&ImplicitStrategyDataType::pGetLinearSystem))
        .def("SetLinearSystem", &ImplicitStrategyDataType::pSetLinearSystem)
        .def("GetEffectiveLinearSystem", py::overload_cast<>(&ImplicitStrategyDataType::pGetEffectiveLinearSystem))
        .def("SetEffectiveLinearSystem", &ImplicitStrategyDataType::pSetEffectiveLinearSystem)
        .def("GetEffectiveT", py::overload_cast<>(&ImplicitStrategyDataType::pGetEffectiveT))
        .def("SetEffectiveT", &ImplicitStrategyDataType::pSetEffectiveT)
        .def("GetConstraintsT", py::overload_cast<>(&ImplicitStrategyDataType::pGetConstraintsT))
        .def("SetConstraintsT", &ImplicitStrategyDataType::pSetConstraintsT)
        .def("GetConstraintsQ", py::overload_cast<>(&ImplicitStrategyDataType::pGetConstraintsQ))
        .def("SetConstraintsQ", &ImplicitStrategyDataType::pSetConstraintsQ)
        .def("GetDofSet", py::overload_cast<>(&ImplicitStrategyDataType::pGetDofSet))
        .def("SetDofSet", &ImplicitStrategyDataType::pSetDofSet)
        .def("GetEffectiveDofSet", py::overload_cast<>(&ImplicitStrategyDataType::pGetEffectiveDofSet))
        .def("SetEffectiveDofSet", &ImplicitStrategyDataType::pSetEffectiveDofSet)
    ;

    using BuilderType = Future::Builder<Future::SerialLinearAlgebraTraits>;
    using VectorType = typename BuilderType::VectorType;
    using MatrixType = typename BuilderType::MatrixType;
    using DofsArrayType = typename BuilderType::DofsArrayType;
    py::class_<BuilderType, typename BuilderType::Pointer>(m, "Builder")
        .def(py::init<ModelPart &, Parameters>())
        .def("AllocateLinearSystem", py::overload_cast<ImplicitStrategyDataType&>(&BuilderType::AllocateLinearSystem))
        .def("AllocateLinearSystem", py::overload_cast<const Future::SerialLinearAlgebraTraits::SparseGraphType&, ImplicitStrategyDataType&>(&BuilderType::AllocateLinearSystem))
        .def("AllocateEffectiveLinearSystem", &BuilderType::AllocateEffectiveLinearSystem)
        .def("AllocateLinearSystemConstraints", &BuilderType::AllocateLinearSystemConstraints)
        .def("SetDofEquationIds", &BuilderType::SetDofEquationIds)
        .def("SetDofEffectiveEquationIds", &BuilderType::SetDofEffectiveEquationIds)
        .def("SetUpSparseMatrixGraph", &BuilderType::SetUpSparseMatrixGraph)
        .def("SetUpMasterSlaveConstraintsGraph", &BuilderType::SetUpMasterSlaveConstraintsGraph)
        .def("ApplyLinearSystemConstraints", &BuilderType::ApplyLinearSystemConstraints, py::arg("implicit_strategy_data"), py::arg("right_hand_side_only") = false)
        .def("ApplyConstraintsToSolution", py::overload_cast<const VectorType&, const MatrixType&, const VectorType&, VectorType&>(&BuilderType::ApplyConstraintsToSolution, py::const_))
        .def("ApplyConstraintsToSolution", py::overload_cast<const DofsArrayType&, const MatrixType&, const VectorType&, VectorType&>(&BuilderType::ApplyConstraintsToSolution, py::const_))
        .def("Clear", &BuilderType::Clear)
        .def("GetModelPart", [&](const BuilderType &rThis) -> const ModelPart& { return rThis.GetModelPart(); }, py::return_value_policy::reference_internal)
        .def("GetEchoLevel", &BuilderType::GetEchoLevel)
        .def("GetProblemSize", &BuilderType::GetProblemSize)
        ;

    using BlockBuilderType = Future::BlockBuilder<Future::SerialLinearAlgebraTraits>;
    py::class_<BlockBuilderType, typename BlockBuilderType::Pointer>(m, "BlockBuilder")
        .def(py::init<ModelPart &, Parameters>())
        ;

    using EliminationBuilderType = Future::EliminationBuilder<Future::SerialLinearAlgebraTraits>;
    py::class_<EliminationBuilderType, typename EliminationBuilderType::Pointer>(m, "EliminationBuilder")
        .def(py::init<ModelPart &, Parameters>())
        ;

    using ImplicitSchemeType = Future::ImplicitScheme<Future::SerialLinearAlgebraTraits>;
    py::class_<ImplicitSchemeType, typename ImplicitSchemeType::Pointer>(m, "ImplicitScheme")
        .def(py::init<ModelPart &, Parameters>())
        .def("Initialize", &ImplicitSchemeType::Initialize)
        .def("InitializeSolutionStep", &ImplicitSchemeType::InitializeSolutionStep)
        .def("Predict", &ImplicitSchemeType::Predict)
        .def("FinalizeSolutionStep", &ImplicitSchemeType::FinalizeSolutionStep)
        .def("InitializeNonLinIteration", &ImplicitSchemeType::InitializeNonLinIteration)
        .def("FinalizeNonLinIteration", &ImplicitSchemeType::FinalizeNonLinIteration)
        .def("Build", py::overload_cast<CsrMatrix<>&, SystemVector<>&>(&ImplicitSchemeType::Build)) //TODO: To be activated once we decide the parallelism
        .def("Build", py::overload_cast<CsrMatrix<>&>(&ImplicitSchemeType::Build)) //TODO: To be activated once we decide the parallelism
        .def("Build", py::overload_cast<SystemVector<>&>(&ImplicitSchemeType::Build)) //TODO: To be activated once we decide the parallelism
        .def("BuildMassMatrix", &ImplicitSchemeType::BuildMassMatrix)
        .def("BuildMasterSlaveConstraints", &ImplicitSchemeType::BuildMasterSlaveConstraints)
        .def("BuildLinearSystemConstraints", &ImplicitSchemeType::BuildLinearSystemConstraints)
        .def("ApplyLinearSystemConstraints", &ImplicitSchemeType::ApplyLinearSystemConstraints, py::arg("implicit_strategy_data"), py::arg("right_hand_side_only") = false)
        .def("CalculateReactions", &ImplicitSchemeType::CalculateReactions)
        .def("Update", &ImplicitSchemeType::Update)
        .def("UpdateConstraintsOnlyDofs", &ImplicitSchemeType::UpdateConstraintsOnlyDofs)
        .def("CalculateUpdateVector", &ImplicitSchemeType::CalculateUpdateVector)
        .def("Clear", &ImplicitSchemeType::Clear)
        .def("Check", &ImplicitSchemeType::Check)
        .def("GetModelPart", [&](const ImplicitSchemeType &rThis) -> const ModelPart& { return rThis.GetModelPart(); }, py::return_value_policy::reference_internal)
        .def("GetMoveMesh", &ImplicitSchemeType::GetMoveMesh)
        .def("GetReformDofsAtEachStep", &ImplicitSchemeType::GetReformDofsAtEachStep)
        .def("GetEchoLevel", &ImplicitSchemeType::GetEchoLevel)
        .def("Info", &ImplicitSchemeType::Info)
        ;

    using StaticSchemeType = Future::StaticScheme<Future::SerialLinearAlgebraTraits>;
    py::class_<StaticSchemeType, typename StaticSchemeType::Pointer, ImplicitSchemeType>(m, "StaticScheme")
        .def(py::init<ModelPart&, Parameters>())
    ;

    using BDFSchemeType = Future::BDFScheme<Future::SerialLinearAlgebraTraits>;
    py::class_<BDFSchemeType, typename BDFSchemeType::Pointer, ImplicitSchemeType>(m, "BDFScheme")
        .def(py::init<ModelPart&, Parameters>())
        .def("GetOrder", &BDFSchemeType::GetOrder)
        .def("GetBDFCoefficients", &BDFSchemeType::GetBDFCoefficients)
    ;

    using ConvergenceCriteriaType = Future::ConvergenceCriteria<Future::SerialLinearAlgebraTraits>;
    py::class_<ConvergenceCriteriaType, typename ConvergenceCriteriaType::Pointer>(m, "ConvergenceCriteria")
        .def("Initialize", &ConvergenceCriteriaType::Initialize)
        .def("InitializeSolutionStep", &ConvergenceCriteriaType::InitializeSolutionStep)
        .def("IsConverged", &ConvergenceCriteriaType::IsConverged)
        .def("FinalizeSolutionStep", &ConvergenceCriteriaType::FinalizeSolutionStep)
        .def("Check", &ConvergenceCriteriaType::Check)
        .def("GetModelPart", [&](const ConvergenceCriteriaType &rThis) -> const ModelPart& { return rThis.GetModelPart(); }, py::return_value_policy::reference_internal)
        .def("GetEchoLevel", &ConvergenceCriteriaType::GetEchoLevel)
        .def("SetEchoLevel", &ConvergenceCriteriaType::SetEchoLevel)
        .def("RequiresBuild", &ConvergenceCriteriaType::RequiresBuild)
    ;

    using SolutionCriteriaType = Future::SolutionCriteria<Future::SerialLinearAlgebraTraits>;
    py::class_<SolutionCriteriaType, typename SolutionCriteriaType::Pointer, ConvergenceCriteriaType>(m, "SolutionCriteria")
        .def(py::init<ModelPart&, Parameters>())
    ;

    using ResidualCriteriaType = Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>;
    py::class_<ResidualCriteriaType, typename ResidualCriteriaType::Pointer, ConvergenceCriteriaType>(m, "ResidualCriteria")
        .def(py::init<ModelPart&, Parameters>())
    ;        

    py::class_<Strategy, typename Strategy::Pointer>(m, "Strategy")
        .def("GetModelPart", [&](const Strategy& rThis) -> const ModelPart& {return rThis.GetModelPart();}, py::return_value_policy::reference_internal)
        .def("Info", &Strategy::Info)
        .def("Name", &Strategy::Name)
        .def("CalculateOutputData", py::overload_cast<const Variable<Vector>&>(&Strategy::CalculateOutputData, py::const_))
        .def("CalculateOutputData", py::overload_cast<const Variable<Matrix>&>(&Strategy::CalculateOutputData, py::const_))
    ;

    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    using ImplicitStrategyType = Future::ImplicitStrategy<Future::SerialLinearAlgebraTraits>;
    py::class_<ImplicitStrategyType, typename ImplicitStrategyType::Pointer, Strategy>(m, "ImplicitStrategy")
        // .def(py::init<ModelPart&, Parameters>()) //TODO: Expose this one once we fix the registry stuff
        .def(py::init<ModelPart &, typename ImplicitSchemeType::Pointer, typename LinearSolverType::Pointer, typename ConvergenceCriteriaType::Pointer, bool, bool>())
        .def("Initialize", &ImplicitStrategyType::Initialize)
        .def("InitializeSolutionStep", &ImplicitStrategyType::InitializeSolutionStep)
        .def("Predict", &ImplicitStrategyType::Predict)
        .def("SolveSolutionStep", &ImplicitStrategyType::SolveSolutionStep)
        .def("FinalizeSolutionStep", &ImplicitStrategyType::FinalizeSolutionStep)
        .def("Clear", &ImplicitStrategyType::Clear)
        .def("Check", &ImplicitStrategyType::Check)
        .def("GetEchoLevel", &ImplicitStrategyType::GetEchoLevel)
        .def("GetComputeReactions", &ImplicitStrategyType::GetComputeReactions)
        .def("GetReformDofsAtEachStep", &ImplicitStrategyType::GetReformDofsAtEachStep)
        .def("GetResidualNorm", &ImplicitStrategyType::GetResidualNorm)
        .def("SetEchoLevel", &ImplicitStrategyType::SetEchoLevel)
        .def("SetComputeReactions", &ImplicitStrategyType::SetComputeReactions)
        .def("SetReformDofsAtEachStep", &ImplicitStrategyType::SetReformDofsAtEachStep)
    ;

    using LinearStrategyType = Future::LinearStrategy<Future::SerialLinearAlgebraTraits>;
    py::class_<LinearStrategyType, typename LinearStrategyType::Pointer, ImplicitStrategyType>(m, "LinearStrategy")
        // .def(py::init<ModelPart&, Parameters>()) //TODO: Expose this one once we fix the registry stuff
        .def(py::init<ModelPart &, typename ImplicitSchemeType::Pointer, typename LinearSolverType::Pointer, bool, bool>())
    ;

    using NewtonRaphsonStrategyType = Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>;
    py::class_<NewtonRaphsonStrategyType, typename NewtonRaphsonStrategyType::Pointer, ImplicitStrategyType>(m, "NewtonRaphsonStrategy")
        // .def(py::init<ModelPart&, Parameters>()) //TODO: Expose this one once we fix the registry stuff
        .def(py::init<ModelPart &, typename ImplicitSchemeType::Pointer, typename LinearSolverType::Pointer, typename ConvergenceCriteriaType::Pointer, unsigned int, bool, bool>())
        .def("SetMaxIteration", &NewtonRaphsonStrategyType::SetMaxIteration)
        .def("GetMaxIteration", &NewtonRaphsonStrategyType::GetMaxIteration)
        .def("SetUpdateStiffnessAtEachIteration", &NewtonRaphsonStrategyType::SetUpdateStiffnessAtEachIteration)
        .def("GetUpdateStiffnessAtEachIteration", &NewtonRaphsonStrategyType::GetUpdateStiffnessAtEachIteration)
        .def("SetUseOldStiffnessInFirstIteration", &NewtonRaphsonStrategyType::SetUseOldStiffnessInFirstIteration)
        .def("GetUseOldStiffnessInFirstIteration", &NewtonRaphsonStrategyType::GetUseOldStiffnessInFirstIteration)
    ;
}

}  // namespace Kratos::Future::Python.

