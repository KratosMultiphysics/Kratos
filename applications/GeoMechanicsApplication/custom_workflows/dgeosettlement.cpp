// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Anne van de Graaf
//

#include "utilities/variable_utils.h"

#include "dgeosettlement.hpp"
#include "geo_mechanics_application.h"
#include "input_output/logger.h"
#include "linear_solvers_application.h"
#include "structural_mechanics_application.h"
#include "time_loop_executor_interface.h"

#include "custom_processes/apply_c_phi_reduction_process.h"
#include "custom_processes/apply_component_table_process.h"
#include "custom_processes/apply_constant_interpolate_line_pressure_process.h"
#include "custom_processes/apply_constant_phreatic_multi_line_pressure_process.h"
#include "custom_processes/apply_excavation_process.h"
#include "custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h"
#include "custom_processes/apply_initial_uniform_stress_field.h"
#include "custom_processes/apply_k0_procedure_process.h"
#include "custom_processes/apply_normal_load_table_process.h"
#include "custom_processes/apply_scalar_constraint_table_process.h"
#include "custom_processes/apply_vector_constraint_table_process.h"
#include "custom_processes/apply_write_result_scalar_process.h"
#include "custom_processes/calculate_incremental_motion_process.h"
#include "custom_processes/calculate_total_motion_process.h"
#include "custom_processes/fix_water_pressures_above_phreatic_line.h"
#include "custom_processes/geo_apply_constant_scalar_value_process.h"
#include "custom_processes/set_absorbing_boundary_parameters_process.h"
#include "custom_processes/set_multiple_moving_loads.h"
#include "custom_processes/set_parameter_field_process.hpp"

#include "adaptive_time_incrementor.h"
#include "custom_processes/deactivate_conditions_on_inactive_elements_process.h"
#include "custom_processes/find_neighbour_elements_of_conditions_process.h"
#include "custom_processes/geo_extrapolate_integration_point_values_to_nodes_process.hpp"
#include "custom_utilities/generic_utilities.hpp"
#include "custom_utilities/input_utility.h"
#include "custom_utilities/process_info_parser.h"
#include "custom_utilities/process_utilities.h"
#include "custom_utilities/solving_strategy_factory.hpp"
#include "solving_strategy_wrapper.hpp"
#include "spaces/default_spaces.h"
#include "spaces/ublas_space.h"

namespace
{

using namespace Kratos;

// Named Geo* (not SparseSpaceType/DenseSpaceType): the out-of-line
// KratosGeoSettlement member definitions below live inside namespace Kratos,
// where unqualified lookup finds Kratos::SparseSpaceType (declared by
// factories/linear_solver_factory.h) BEFORE this anonymous namespace — so
// aliases with those names would be silently bypassed there.
using GeoSparseSpaceType  = TDefaultSparseSpace<double>;
using GeoDenseSpaceType   = TDefaultDenseSpace<double>;
using GeoLinearSolverType = LinearSolver<GeoSparseSpaceType, GeoDenseSpaceType>;
using GeoSolvingStrategyFactoryType =
    SolvingStrategyFactory<GeoSparseSpaceType, GeoDenseSpaceType, GeoLinearSolverType>;

double GetStartTimeFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["problem_data"]["start_time"].GetDouble();
}

double GetEndTimeFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["problem_data"]["end_time"].GetDouble();
}

double GetTimeIncrementFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["solver_settings"]["time_stepping"]["time_step"].GetDouble();
}

std::size_t GetMaxNumberOfCyclesFrom(const Parameters& rProjectParameters)
{
    return static_cast<std::size_t>(rProjectParameters["solver_settings"]["number_cycles"].GetInt());
}

double GetReductionFactorFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["solver_settings"]["reduction_factor"].GetDouble();
}

double GetIncreaseFactorFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["solver_settings"]["increase_factor"].GetDouble();
}

double GetMaxDeltaTimeFactorFrom(const Parameters& rProjectParameters)
{
    // The provided default value here must match the one found in GeoMechanicsAnalysis.__init__
    return rProjectParameters["solver_settings"]["time_stepping"].Has("max_delta_time_factor")
               ? rProjectParameters["solver_settings"]["time_stepping"]["max_delta_time_factor"].GetDouble()
               : 1000.0;
}

std::optional<double> GetUserMinDeltaTimeFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["solver_settings"]["time_stepping"].Has("minimum_allowable_value")
               ? std::make_optional(rProjectParameters["solver_settings"]["time_stepping"]
                                                      ["minimum_allowable_value"]
                                                          .GetDouble())
               : std::nullopt;
}

std::size_t GetMinNumberOfIterationsFrom(const Parameters& rProjectParameters)
{
    return static_cast<std::size_t>(rProjectParameters["solver_settings"]["min_iterations"].GetInt());
}

std::size_t GetMaxNumberOfIterationsFrom(const Parameters& rProjectParameters)
{
    return static_cast<std::size_t>(rProjectParameters["solver_settings"]["max_iterations"].GetInt());
}

bool GetResetTotalsFrom(const Parameters& rProjectParameters)
{
    return rProjectParameters["solver_settings"]["reset_totals"].GetBool();
}

bool GetMoveMeshFlagFrom(const Parameters& rProjectParameters)
{
    if (!rProjectParameters["solver_settings"].Has("move_mesh_flag")) return false;
    return rProjectParameters["solver_settings"]["move_mesh_flag"].GetBool();
}

} // namespace

namespace Kratos
{

KratosGeoSettlement::KratosGeoSettlement(std::unique_ptr<InputUtility>      pInputUtility,
                                         std::unique_ptr<ProcessInfoParser> pProcessInfoParser,
                                         std::unique_ptr<TimeLoopExecutorInterface> pTimeLoopExecutorInterface)
    : mpInputUtility{std::move(pInputUtility)},
      mpProcessInfoParser{std::move(pProcessInfoParser)},
      mpTimeLoopExecutor{std::move(pTimeLoopExecutorInterface)}
{
    Kernel::GetApplicationsList().clear();
    mModel.Reset();
    KRATOS_INFO("KratosGeoSettlement") << "Setting up Kratos" << std::endl;
    KRATOS_ERROR_IF_NOT(mpInputUtility) << "Invalid Input Utility";

    if (!mKernel.IsImported("GeoMechanicsApplication")) {
        KRATOS_INFO("KratosGeoSettlement") << "Importing GeoMechanicsApplication" << std::endl;
        mpGeoApp = Kratos::make_shared<KratosGeoMechanicsApplication>();
        mKernel.ImportApplication(mpGeoApp);
    }
    if (!mKernel.IsImported("LinearSolversApplication")) {
        KRATOS_INFO("KratosGeoSettlement") << "Importing LinearSolversApplication" << std::endl;
        mpLinearSolversApp = Kratos::make_shared<KratosLinearSolversApplication>();
        mKernel.ImportApplication(mpLinearSolversApp);
    }
    if (!mKernel.IsImported("StructuralMechanicsApplication")) {
        KRATOS_INFO("KratosGeoSettlement") << "Importing StructuralMechanicsApplication" << std::endl;
        mpStructuralMechanicsApp = Kratos::make_shared<KratosStructuralMechanicsApplication>();
        mKernel.ImportApplication(mpStructuralMechanicsApp);
    }

    ParallelUtilities::SetNumThreads(1);

    InitializeProcessFactory();
}

void KratosGeoSettlement::InitializeProcessFactory()
{
    mProcessFactory->AddCreator("ApplyScalarConstraintTableProcess",
                                MakeCreatorWithModelFor<ApplyScalarConstraintTableProcess>());
    mProcessFactory->AddCreator("ApplyNormalLoadTableProcess", MakeCreatorFor<ApplyNormalLoadTableProcess>());
    mProcessFactory->AddCreator("ApplyVectorConstraintTableProcess",
                                MakeCreatorWithModelFor<ApplyVectorConstraintTableProcess>());
    mProcessFactory->AddCreator("SetParameterFieldProcess", MakeCreatorFor<SetParameterFieldProcess>());
    mProcessFactory->AddCreator("ApplyExcavationProcess", MakeCreatorWithModelFor<ApplyExcavationProcess>());
    mProcessFactory->AddCreator("ApplyK0ProcedureProcess", MakeCreatorWithModelFor<ApplyK0ProcedureProcess>());
    mProcessFactory->AddCreator("GeoExtrapolateIntegrationPointValuesToNodesProcess",
                                MakeCreatorWithModelFor<GeoExtrapolateIntegrationPointValuesToNodesProcess>());
    mProcessFactory->AddCreator("FixWaterPressuresAbovePhreaticLineProcess",
                                MakeCreatorFor<FixWaterPressuresAbovePhreaticLineProcess>());
    mProcessFactory->AddCreator("ApplyComponentTableProcess", MakeCreatorFor<ApplyComponentTableProcess>());
    mProcessFactory->AddCreator("ApplyConstantPhreaticMultiLinePressureProcess",
                                MakeCreatorFor<ApplyConstantPhreaticMultiLinePressureProcess>());
    mProcessFactory->AddCreator("ApplyFinalStressesOfPreviousStageToInitialState",
                                MakeCreatorWithModelFor<ApplyFinalStressesOfPreviousStageToInitialState>());
    mProcessFactory->AddCreator("ApplyInitialUniformStressField",
                                MakeCreatorFor<ApplyInitialUniformStressField>());
    mProcessFactory->AddCreator("ApplyWriteScalarProcess", MakeCreatorFor<ApplyWriteScalarProcess>());
    mProcessFactory->AddCreator("CalculateIncrementalMotionProcess",
                                MakeCreatorFor<CalculateIncrementalMotionProcess>());
    mProcessFactory->AddCreator("CalculateTotalMotionProcess", MakeCreatorFor<CalculateTotalMotionProcess>());
    mProcessFactory->AddCreator("GeoApplyConstantScalarValueProcess",
                                MakeCreatorFor<GeoApplyConstantScalarValueProcess>());
    mProcessFactory->AddCreator("SetMultipleMovingLoadsProcess",
                                MakeCreatorFor<SetMultipleMovingLoadsProcess>());
    mProcessFactory->AddCreator("ApplyCPhiReductionProcess",
                                MakeCreatorWithModelFor<ApplyCPhiReductionProcess>());
    mProcessFactory->AddCreator("ApplyConstantInterpolateLinePressureProcess",
                                MakeCreatorFor<ApplyConstantInterpolateLinePressureProcess>());
    mProcessFactory->AddCreator("SetAbsorbingBoundaryParametersProcess",
                                MakeCreatorFor<SetAbsorbingBoundaryParametersProcess>());
    mProcessFactory->SetCallBackWhenProcessIsUnknown([](const std::string& rProcessName) {
        KRATOS_ERROR << "Unexpected process (" << rProcessName << "), calculation is aborted";
    });
}

int KratosGeoSettlement::RunStage(const std::filesystem::path&            rWorkingDirectory,
                                  const std::filesystem::path&            rProjectParametersFile,
                                  const std::function<void(const char*)>& rLogCallback,
                                  const std::function<void(double)>&      rProgressDelegate,
                                  const std::function<void(const char*)>&,
                                  const std::function<bool()>& rShouldCancel)
{
    std::stringstream     kratos_log_buffer;
    LoggerOutput::Pointer logger_output = CreateLoggingOutput(kratos_log_buffer);

    try {
        KRATOS_INFO("KratosGeoSettlement") << "About to run a stage..." << std::endl;

        const auto project_parameters_file_path = rWorkingDirectory / rProjectParametersFile;
        const auto project_parameters =
            mpInputUtility->ProjectParametersFromFile(project_parameters_file_path.generic_string());
        KRATOS_INFO("KratosGeoSettlement")
            << "Parsed project parameters file " << project_parameters_file_path << std::endl;

        auto solver_settings = project_parameters["solver_settings"];
        mModelPartName       = solver_settings["model_part_name"].GetString();
        if (const auto model_part_name = solver_settings["model_part_name"].GetString();
            !mModel.HasModelPart(model_part_name)) {
            auto&      model_part = AddNewModelPart(model_part_name);
            const auto mesh_file_name =
                solver_settings["model_import_settings"]["input_filename"].GetString();
            mpInputUtility->ReadModelFromFile(rWorkingDirectory / mesh_file_name, model_part);
            AddDegreesOfFreedomTo(model_part);
            KRATOS_INFO("KratosGeoSettlement") << "Added degrees of freedom" << std::endl;
        }

        ProcessUtilities::AddProcessesSubModelPartListToSolverSettings(project_parameters, solver_settings);
        PrepareModelPart(solver_settings);

        if (solver_settings.Has("material_import_settings")) {
            const auto material_file_name =
                solver_settings["material_import_settings"]["materials_filename"].GetString();
            const auto material_file_path = rWorkingDirectory / material_file_name;
            mpInputUtility->AddMaterialsFromFile(material_file_path.generic_string(), mModel);
            KRATOS_INFO("KratosGeoSettlement") << "Read the materials from " << material_file_path << std::endl;
        }

        std::vector<std::shared_ptr<Process>> processes = GetProcesses(project_parameters);
        std::vector<std::weak_ptr<Process>> process_observables(processes.begin(), processes.end());

        for (const auto& process : processes) {
            process->ExecuteInitialize();
        }

        if (mpTimeLoopExecutor) {
            mpTimeLoopExecutor->SetCancelDelegate(rShouldCancel);
            mpTimeLoopExecutor->SetProgressDelegate(rProgressDelegate);
            mpTimeLoopExecutor->SetProcessObservables(process_observables);
            mpTimeLoopExecutor->SetTimeIncrementor(MakeTimeIncrementor(project_parameters));
            mpTimeLoopExecutor->SetSolverStrategyWrapper(MakeStrategyWrapper(project_parameters, rWorkingDirectory));

            // For now, pass a dummy state. THIS PROBABLY NEEDS TO BE REFINED AT SOME POINT!
            TimeStepEndState start_of_loop_state;
            start_of_loop_state.convergence_state = TimeStepEndState::ConvergenceState::converged;
            start_of_loop_state.time              = GetStartTimeFrom(project_parameters);
            mpTimeLoopExecutor->Run(start_of_loop_state);
        }

        for (const auto& process : processes) {
            process->ExecuteFinalize();
        }

        FlushLoggingOutput(rLogCallback, logger_output, kratos_log_buffer);

        return 0;
    } catch (const std::exception& exc) {
        KRATOS_INFO("KratosGeoSettlement") << exc.what();

        FlushLoggingOutput(rLogCallback, logger_output, kratos_log_buffer);

        return 1;
    }
}

ModelPart& KratosGeoSettlement::AddNewModelPart(const std::string& rModelPartName)
{
    auto& result = mModel.CreateModelPart(rModelPartName);
    KRATOS_INFO("KratosGeoSettlement")
        << "Created a new model part named '" << rModelPartName << "'" << std::endl;

    result.SetBufferSize(2);

    AddNodalSolutionStepVariablesTo(result);
    KRATOS_INFO("KratosGeoSettlement") << "Added nodal solution step variables" << std::endl;

    return result;
}

void KratosGeoSettlement::AddNodalSolutionStepVariablesTo(ModelPart& rModelPart)
{
    rModelPart.AddNodalSolutionStepVariable(VELOCITY);
    rModelPart.AddNodalSolutionStepVariable(ACCELERATION);

    // Displacement
    rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
    rModelPart.AddNodalSolutionStepVariable(INCREMENTAL_DISPLACEMENT);
    rModelPart.AddNodalSolutionStepVariable(TOTAL_DISPLACEMENT);
    rModelPart.AddNodalSolutionStepVariable(REACTION);
    rModelPart.AddNodalSolutionStepVariable(POINT_LOAD);
    rModelPart.AddNodalSolutionStepVariable(LINE_LOAD);
    rModelPart.AddNodalSolutionStepVariable(LINE_LOAD_Y);
    rModelPart.AddNodalSolutionStepVariable(SURFACE_LOAD);
    rModelPart.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);
    rModelPart.AddNodalSolutionStepVariable(NORMAL_CONTACT_STRESS);
    rModelPart.AddNodalSolutionStepVariable(TANGENTIAL_CONTACT_STRESS);

    // Water
    rModelPart.AddNodalSolutionStepVariable(WATER_PRESSURE);
    rModelPart.AddNodalSolutionStepVariable(REACTION_WATER_PRESSURE);
    rModelPart.AddNodalSolutionStepVariable(DT_WATER_PRESSURE);
    rModelPart.AddNodalSolutionStepVariable(NORMAL_FLUID_FLUX);
    rModelPart.AddNodalSolutionStepVariable(HYDRAULIC_DISCHARGE);

    // Variables that can be extrapolated from integration points to nodes
    rModelPart.AddNodalSolutionStepVariable(TOTAL_STRESS_TENSOR);
    rModelPart.AddNodalSolutionStepVariable(CAUCHY_STRESS_TENSOR);
}

void KratosGeoSettlement::AddDegreesOfFreedomTo(Kratos::ModelPart& rModelPart)
{
    VariableUtils().AddDofWithReaction(DISPLACEMENT_X, REACTION_X, rModelPart);
    VariableUtils().AddDofWithReaction(DISPLACEMENT_Y, REACTION_Y, rModelPart);
    VariableUtils().AddDofWithReaction(DISPLACEMENT_Z, REACTION_Z, rModelPart);

    VariableUtils().AddDofWithReaction(WATER_PRESSURE, REACTION_WATER_PRESSURE, rModelPart);
    VariableUtils().AddDof(VOLUME_ACCELERATION_X, rModelPart);
    VariableUtils().AddDof(VOLUME_ACCELERATION_Y, rModelPart);
    VariableUtils().AddDof(VOLUME_ACCELERATION_Z, rModelPart);
}

LoggerOutput::Pointer KratosGeoSettlement::CreateLoggingOutput(std::stringstream& rKratosLogBuffer)
{
    auto logger_output = std::make_shared<LoggerOutput>(rKratosLogBuffer);
    Logger::AddOutput(logger_output);
    return logger_output;
}

void KratosGeoSettlement::FlushLoggingOutput(const std::function<void(const char*)>& rLogCallback,
                                             LoggerOutput::Pointer                   pLoggerOutput,
                                             const std::stringstream& rKratosLogBuffer)
{
    rLogCallback(rKratosLogBuffer.str().c_str());
    Logger::RemoveOutput(std::move(pLoggerOutput));
}

const InputUtility* KratosGeoSettlement::GetInterfaceInputUtility() const
{
    return mpInputUtility.get();
}

std::vector<std::shared_ptr<Process>> KratosGeoSettlement::GetProcesses(const Parameters& project_parameters) const
{
    std::vector<std::shared_ptr<Process>> result;
    if (project_parameters.Has("processes")) {
        const auto processes = mpProcessInfoParser->GetProcessList(project_parameters["processes"]);
        for (const auto& process : processes) {
            result.emplace_back(mProcessFactory->Create(process.name, process.parameters));
        }
    }

    return result;
}

std::unique_ptr<TimeIncrementor> KratosGeoSettlement::MakeTimeIncrementor(const Parameters& rProjectParameters)
{
    // For now, we can create adaptive time incrementors only
    return std::make_unique<AdaptiveTimeIncrementor>(
        GetStartTimeFrom(rProjectParameters), GetEndTimeFrom(rProjectParameters),
        GetTimeIncrementFrom(rProjectParameters), GetMaxNumberOfCyclesFrom(rProjectParameters),
        GetReductionFactorFrom(rProjectParameters), GetIncreaseFactorFrom(rProjectParameters),
        GetUserMinDeltaTimeFrom(rProjectParameters), GetMaxDeltaTimeFactorFrom(rProjectParameters),
        GetMinNumberOfIterationsFrom(rProjectParameters), GetMaxNumberOfIterationsFrom(rProjectParameters));
}

std::shared_ptr<StrategyWrapper> KratosGeoSettlement::MakeStrategyWrapper(const Parameters& rProjectParameters,
                                                                          const std::filesystem::path& rWorkingDirectory)
{
    auto solving_strategy = GeoSolvingStrategyFactoryType::Create(
        rProjectParameters["solver_settings"], GetComputationalModelPart());
    KRATOS_ERROR_IF_NOT(solving_strategy) << "No solving strategy was created!" << std::endl;

    GetMainModelPart().CloneTimeStep();

    // Displacement and rotation variables are defined as stage displacement and rotation,
    // so they need to be reset at the start of a stage
    ResetValuesOfNodalVariable(DISPLACEMENT);
    ResetValuesOfNodalVariable(ROTATION);

    if (GetResetTotalsFrom(rProjectParameters)) {
        ResetValuesOfNodalVariable(TOTAL_DISPLACEMENT);

        VariableUtils{}.UpdateCurrentToInitialConfiguration(GetComputationalModelPart().Nodes());
    }

    FindNeighbourElementsOfConditionsProcess{GetComputationalModelPart()}.Execute();
    DeactivateConditionsOnInactiveElements{GetComputationalModelPart()}.Execute();

    GetComputationalModelPart().GetProcessInfo()[START_TIME] = GetStartTimeFrom(rProjectParameters);
    GetComputationalModelPart().GetProcessInfo()[END_TIME]   = GetEndTimeFrom(rProjectParameters);

    // For now, we can create solving strategy wrappers only
    using SolvingStrategyWrapperType = SolvingStrategyWrapper<GeoSparseSpaceType, GeoDenseSpaceType>;
    return std::make_shared<SolvingStrategyWrapperType>(
        std::move(solving_strategy), GetResetTotalsFrom(rProjectParameters),
        GetMoveMeshFlagFrom(rProjectParameters), rWorkingDirectory, rProjectParameters);
}

void KratosGeoSettlement::PrepareModelPart(const Parameters& rSolverSettings)
{
    auto& main_model_part = GetMainModelPart();
    main_model_part.GetProcessInfo().SetValue(TIME_UNIT_CONVERTER, 1.0);

    if (!main_model_part.HasSubModelPart(mComputationalSubModelPartName)) {
        main_model_part.CreateSubModelPart(mComputationalSubModelPartName);
    }

    // Note that the computing part and the main model part _share_ their process info and properties
    GetComputationalModelPart().SetProcessInfo(main_model_part.pGetProcessInfo());
    for (auto i = ModelPart::SizeType{0}; i < main_model_part.NumberOfMeshes(); ++i) {
        auto& mesh = main_model_part.GetMesh(i);
        for (const auto& property : mesh.Properties()) {
            GetComputationalModelPart().AddProperties(mesh.pGetProperties(property.GetId()));
        }
    }

    GetComputationalModelPart().Set(ACTIVE);

    const auto problem_domain_sub_model_part_list =
        rSolverSettings["problem_domain_sub_model_part_list"];
    std::vector<std::string> domain_part_names;
    for (const auto& sub_model_part : problem_domain_sub_model_part_list) {
        domain_part_names.emplace_back(sub_model_part.GetString());
    }

    std::set<Node::IndexType> node_id_set;
    for (const auto& name : domain_part_names) {
        auto& domain_part = main_model_part.GetSubModelPart(name);
        GenericUtilities::GetIdsFromEntityContents(domain_part.Nodes(),
                                                   std::inserter(node_id_set, node_id_set.end()));
    }
    GetComputationalModelPart().AddNodes(
        std::vector<Node::IndexType>{node_id_set.begin(), node_id_set.end()});

    std::set<IndexedObject::IndexType> element_id_set;
    for (const auto& name : domain_part_names) {
        auto& domain_part = main_model_part.GetSubModelPart(name);
        GenericUtilities::GetIdsFromEntityContents(
            domain_part.Elements(), std::inserter(element_id_set, element_id_set.end()));
    }
    GetComputationalModelPart().AddElements(
        std::vector<IndexedObject::IndexType>{element_id_set.begin(), element_id_set.end()});

    const auto processes_sub_model_part_list = rSolverSettings["processes_sub_model_part_list"];
    std::vector<std::string> domain_condition_names;
    for (const auto& sub_model_part : processes_sub_model_part_list) {
        domain_condition_names.emplace_back(sub_model_part.GetString());
    }
    std::set<IndexedObject::IndexType> condition_id_set;
    for (const auto& name : domain_condition_names) {
        auto& domain_part = main_model_part.GetSubModelPart(name);
        GenericUtilities::GetIdsFromEntityContents(
            domain_part.Conditions(), std::inserter(condition_id_set, condition_id_set.end()));
    }
    GetComputationalModelPart().Conditions().clear();
    GetComputationalModelPart().AddConditions(
        std::vector<IndexedObject::IndexType>{condition_id_set.begin(), condition_id_set.end()});

    // NOTE TO SELF: here we don't yet "Adding Computing Sub Sub Model Parts" (see check_and_prepare_model_process_geo.py)
    // We are not sure yet whether that piece of code is relevant or not.
}

ModelPart& KratosGeoSettlement::GetMainModelPart() { return mModel.GetModelPart(mModelPartName); }

ModelPart& KratosGeoSettlement::GetComputationalModelPart()
{
    return GetMainModelPart().GetSubModelPart(mComputationalSubModelPartName);
}

// This default destructor is added in the cpp to be able to forward member variables in a unique_ptr
KratosGeoSettlement::~KratosGeoSettlement() = default;

} // namespace Kratos
