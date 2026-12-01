// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:		 BSD License
//					 license: structural_mechanics_application/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes

// External includes
#include "boost/numeric/ublas/vector.hpp"

// Project includes
#include "custom_python/add_custom_strategies_to_python.h"

#include "spaces/default_spaces.h"

// Strategies
#include "custom_strategies/custom_strategies/eigensolver_nitsche_stabilization_strategy.hpp"
#include "custom_strategies/custom_strategies/timoshenko_beam_newton_raphson_strategy.hpp"
#include "custom_strategies/custom_strategies/timoshenko_beam_arc_length_strategy.hpp"
// Schemes
#include "custom_strategies/custom_schemes/eigensolver_nitsche_stabilization_scheme.hpp"

// Linear solvers
#include "linear_solvers/linear_solver.h"

namespace Kratos {
namespace Python {

void  AddCustomStrategiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    typedef TDefaultSparseSpace<double> SparseSpaceType;
    typedef TDefaultDenseSpace<double> LocalSpaceType;
    typedef Scheme< SparseSpaceType, LocalSpaceType > BaseSchemeType;

    // Base types
    typedef LinearSolver<SparseSpaceType, LocalSpaceType > LinearSolverType;
    typedef ImplicitSolvingStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType > BaseImplicitSolvingStrategyType;
    typedef BuilderAndSolver< SparseSpaceType, LocalSpaceType, LinearSolverType > BuilderAndSolverType;
    typedef BuilderAndSolverType::Pointer BuilderAndSolverPointer;

    using BeamScheme = TimoshenkoBeamIncrementalRotationScheme<SparseSpaceType, LocalSpaceType>;
    using BeamStrategy = TimoshenkoBeamNewtonRaphsonStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using NewtonStrategy = ResidualBasedNewtonRaphsonStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    py::class_<BeamScheme, BeamScheme::Pointer, BaseSchemeType>(m, "TimoshenkoBeamIncrementalRotationScheme",
        "Trial-only static Scheme; obtain the bound instance from the beam Strategy.");
    py::class_<BeamStrategy, BeamStrategy::Pointer, NewtonStrategy>(m, "TimoshenkoBeamNewtonRaphsonStrategy",
        "Controlled iteration-level beam Newton solver; use TimoshenkoBeamStepController.")
        .def(py::init<ModelPart&, LinearSolverType::Pointer, Parameters>(),
            py::arg("model_part"), py::arg("linear_solver"), py::arg("settings"), py::keep_alive<1, 2>(),
            "Create full Newton or explicitly enabled fixed-chart Armijo, with one residual reference and no stiffness reuse.")
        .def("BeginStep", &BeamStrategy::BeginStep, "Begin the controller transaction before applying step data.")
        .def("CommitSolutionStep", &BeamStrategy::CommitSolutionStep, "Commit only a finalized, verified zero-chart state.")
        .def("RollbackStep", &BeamStrategy::RollbackStep, "Restore step-entry nodal state and discard working history.")
        .def("GetInitialResidualNorm", &BeamStrategy::GetInitialResidualNorm, "Return the unique post-lift/post-predict reference norm.")
        .def("GetCriterionInitializationCount", &BeamStrategy::GetCriterionInitializationCount, "Return criterion initializations in this step.")
        .def("GetBoundaryLiftCount", &BeamStrategy::GetBoundaryLiftCount, "Return boundary lift applications in this step.")
        .def("GetNonzeroBoundaryLiftCount", &BeamStrategy::GetNonzeroBoundaryLiftCount, "Return nonidentity prescribed lift applications.")
        .def("IsStepActive", &BeamStrategy::IsStepActive, "Report whether working history is active.")
        .def("HasAcceptedStep", &BeamStrategy::HasAcceptedStep, "Report whether this solver has committed a successful step.")
        .def("HasAcceptedReactions", &BeamStrategy::HasAcceptedReactions, "Report whether reactions were computed for the last committed step.")
        .def("GetConvergedResidual", &BeamStrategy::GetConvergedResidual, "Return a copy of the checked free residual, with constrained entries zero.")
        .def("GetIterationHistory", &BeamStrategy::GetIterationHistory,
            "Copy columns: iteration,alpha,reference,norm,absolute,ratio,force,moment,generation,committed_change,lifts,converged,stage.")
        .def("GetLineSearchHistory", &BeamStrategy::GetLineSearchHistory,
            "Copy columns: iteration,probe,alpha,base_norm,trial_norm,bound_squared,accepted,generation,committed_change,working_change,base_error,admissible,linear_defect.");

    using ArcStrategy = TimoshenkoBeamArcLengthStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    py::class_<ArcStrategy, ArcStrategy::Pointer, BeamStrategy>(m, "TimoshenkoBeamArcLengthStrategy",
        "Controlled displacement/load pseudo-arclength; use TimoshenkoBeamArcLengthController.")
        .def(py::init<ModelPart&, LinearSolverType::Pointer, Parameters, Parameters>(),
            py::arg("model_part"), py::arg("linear_solver"), py::arg("newton_settings"),
            py::arg("arc_settings"), py::keep_alive<1, 2>(), "Create the separate continuation strategy.")
        .def("SetRadius", &ArcStrategy::SetRadius, "Set the next arc radius at an accepted boundary.")
        .def("SetTargetLoadFactor", &ArcStrategy::SetTargetLoadFactor, "Request an explicit nearby load-controlled endpoint.")
        .def("GetLoadFactor", &ArcStrategy::GetLoadFactor, "Return the committed load factor.")
        .def("GetTrialLoadFactor", &ArcStrategy::GetTrialLoadFactor, "Return the current working load factor.")
        .def("GetRadius", &ArcStrategy::GetRadius, "Return the configured radius.")
        .def("GetFailureReason", &ArcStrategy::GetFailureReason, "Return the last rejected attempt reason.")
        .def("GetArcHistory", &ArcStrategy::GetArcHistory, "Copy iteration,lambda,constraint,predictor-distance,stage columns.")
        .def("GetContinuationState", &ArcStrategy::GetContinuationState, "Export accepted continuation data paired with a serialized Model.")
        .def("SetContinuationState", &ArcStrategy::SetContinuationState, "Restore validated continuation data after restoring its Model.");

    // Custom strategy types
    typedef EigensolverNitscheStabilizationStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType > EigensolverNitscheStabilizationStrategyType;

    // Custom scheme types
    typedef EigensolverNitscheStabilizationScheme< SparseSpaceType, LocalSpaceType > EigensolverNitscheStabilizationSchemeType;

    // Eigensolver Strategy
    py::class_< EigensolverNitscheStabilizationStrategyType, typename EigensolverNitscheStabilizationStrategyType::Pointer,BaseImplicitSolvingStrategyType >(m,"EigensolverNitscheStabilizationStrategy")
        .def(py::init<ModelPart&,
             BaseSchemeType::Pointer,
             BuilderAndSolverPointer>(),
                py::arg("model_part"),
                py::arg("scheme"),
                py::arg("builder_and_solver"))
        ;

    // Eigensolver Scheme Type
    py::class_< EigensolverNitscheStabilizationSchemeType,typename EigensolverNitscheStabilizationSchemeType::Pointer, BaseSchemeType>(m,"EigensolverNitscheStabilizationScheme")
        .def(py::init<>() )
        ;
}

}  // namespace Python.
} // Namespace Kratos


