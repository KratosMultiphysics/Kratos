//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Pooyan Dadvand
//                   Riccardo Rossi
//

// System includes

// External includes

// Project includes
#include "python/add_io_to_python.h"
#include "includes/define_python.h"
#include "includes/io.h"
#include "includes/model_part_io.h"

// Outputs
#include "includes/gid_io.h"
#include "includes/reorder_consecutive_model_part_io.h"
#include "input_output/stl_io.h"
#include "input_output/obj_io.h"
#include "input_output/vtk_output.h"
#include "input_output/unv_output.h"
#include "input_output/cad_json_input.h"
#include "input_output/vtu_output.h"
#include "input_output/ensight_output.h"
#include "input_output/tabular_database_io.h"
#include "input_output/csv_database_io.h"

#ifdef JSON_INCLUDED
#include "includes/json_io.h"
#endif

namespace Kratos::Python
{

void (GidIO<>::*pointer_to_io_read_single_properties)(Properties& rThisProperties ) = &IO::ReadProperties;

void (GidIO<>::*pointer_to_io_read_properties)(IO::PropertiesContainerType& rThisProperties ) = &IO::ReadProperties;

void ReadInitialValues1(IO& IO, IO::NodesContainerType& rThisNodes, IO::ElementsContainerType& rThisElements, IO::ConditionsContainerType& rThisConditions){ IO.ReadInitialValues(rThisNodes, rThisElements, rThisConditions);}
void ReadInitialValues2(IO& IO, ModelPart& rThisModelPart){ IO.ReadInitialValues(rThisModelPart);}

void  AddIOToPython(pybind11::module& m)
{
    namespace py = pybind11;

    py::class_<IO, IO::Pointer> io_python_interface = py::class_<IO, IO::Pointer>(m,"IO")
    .def("ReadNode",&IO::ReadNode)
    .def("ReadNodes",&IO::ReadNodes)
    .def("WriteNodes",&IO::WriteNodes)
    .def("ReadProperties",[](IO& self, Properties& rThisProperties){self.ReadProperties(rThisProperties);})
    .def("ReadProperties",[](IO& self,IO::PropertiesContainerType& rThisProperties){self.ReadProperties(rThisProperties);})
//     .def("ReadProperties",pointer_to_io_read_properties)
    .def("ReadGeometries",&IO::ReadGeometries)
    .def("WriteGeometries",&IO::WriteGeometries)
    .def("ReadElements",&IO::ReadElements)
    .def("WriteElements",&IO::WriteElements)
    .def("ReadConditions",&IO::ReadConditions)
    .def("WriteConditions",&IO::WriteConditions)
    .def("ReadConstraints",&IO::ReadConstraints)
    .def("WriteConstraints",&IO::WriteConstraints)
    .def("ReadInitialValues",&ReadInitialValues1)
    .def("ReadInitialValues",&ReadInitialValues2)
    .def("ReadMesh",&IO::ReadMesh)
    .def("ReadModelPart",&IO::ReadModelPart)
    .def("WriteModelPart", py::overload_cast<const ModelPart&>(&IO::WriteModelPart)) // overload_cast can be removed once the legacy version is removed
    ;

    io_python_interface.attr("READ") = IO::READ;
    io_python_interface.attr("WRITE") =IO::WRITE;
    io_python_interface.attr("APPEND") = IO::APPEND;
    io_python_interface.attr("IGNORE_VARIABLES_ERROR" ) = IO::IGNORE_VARIABLES_ERROR;
    io_python_interface.attr("SKIP_TIMER" ) = IO::SKIP_TIMER;
    io_python_interface.attr("MESH_ONLY" ) = IO::MESH_ONLY;
    io_python_interface.attr("SCIENTIFIC_PRECISION" ) = IO::SCIENTIFIC_PRECISION;

    py::class_<ModelPartIO, ModelPartIO::Pointer, IO>(
       m, "ModelPartIO")
        .def(py::init<const std::filesystem::path&>())
        .def(py::init<const std::filesystem::path&, const Flags>())
    ;


    py::class_<ReorderConsecutiveModelPartIO, ReorderConsecutiveModelPartIO::Pointer, ModelPartIO>(m,"ReorderConsecutiveModelPartIO")
        .def(py::init<const std::filesystem::path&>())
        .def(py::init<const std::filesystem::path&, const Flags>())
    ;

#ifdef JSON_INCLUDED
    py::class_<KratosJsonIO, KratosJsonIO::Pointer, IO>(m,
         "JsonIO",init<std::string const&>())
        .def(py::init<std::string const&, const Flags>())
    ;
#endif

    py::class_<GidIO<>, GidIO<>::Pointer, IO>(m, "GidIO")
    .def(py::init<std::string const&, const GiD_PostMode, const MultiFileFlag, const WriteDeformedMeshFlag, const WriteConditionsFlag>())
    .def(py::init<std::string const&, const GiD_PostMode, const MultiFileFlag, const WriteDeformedMeshFlag, const WriteConditionsFlag, const bool>())
    //.def(py::init<std::string const&>())
    .def("WriteMesh",[](GidIO<>& dummy, GidIO<>::MeshType& rThisMesh){dummy.WriteMesh( rThisMesh );})
    .def("WriteNodeMesh",[](GidIO<>& dummy, GidIO<>::MeshType& rThisMesh){dummy.WriteNodeMesh( rThisMesh );})
    .def("WriteSphereMesh",[](GidIO<>& dummy, const GidIO<>::MeshType& rThisMesh){dummy.WriteSphereMesh( rThisMesh );})
    .def("WriteCircleMesh",[](GidIO<>& dummy, const GidIO<>::MeshType& rThisMesh){dummy.WriteCircleMesh( rThisMesh );})
    .def("WriteClusterMesh",[](GidIO<>& dummy, const GidIO<>::MeshType& rThisMesh){dummy.WriteClusterMesh( rThisMesh );})
    .def("InitializeMesh",&GidIO<>::InitializeMesh)
    .def("FinalizeMesh",&GidIO<>::FinalizeMesh)
    .def("InitializeResults",&GidIO<>::InitializeResults)
    .def("FinalizeResults",&GidIO<>::FinalizeResults)
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<bool> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<double> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<int> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<array_1d<double, 3>> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<Vector> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteNodalResults",[](GidIO<>& dummy, Variable<Matrix> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteNodalResults(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    .def("WriteLocalAxesOnNodes",[](GidIO<>& dummy, Variable<array_1d<double, 3>> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag, const std::size_t SolutionStepNumber){dummy.WriteLocalAxesOnNodes(rVariable, rNodes, SolutionTag, SolutionStepNumber);})
    // NonHistorical
    .def("WriteNodalFlags",[](GidIO<>& dummy, const Kratos::Flags& rFlag, const std::string& rFlagName, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalFlags(rFlag, rFlagName, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<bool> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<double> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<int> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<array_1d<double, 3>> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<Vector> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteNodalResultsNonHistorical",[](GidIO<>& dummy, Variable<Matrix> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteNodalResultsNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("WriteLocalAxesOnNodesNonHistorical",[](GidIO<>& dummy, Variable<array_1d<double, 3>> const& rVariable, const GidIO<>::NodesContainerType& rNodes, const double SolutionTag){dummy.WriteLocalAxesOnNodesNonHistorical(rVariable, rNodes, SolutionTag);})
    .def("PrintFlagsOnGaussPoints", [](GidIO<>& dummy, const Kratos::Flags& rFlag, const std::string& rFlagName, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintFlagsOnGaussPoints( rFlag, rFlagName, rModelPart, SolutionTag);})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<bool>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<int>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<double>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<array_1d<double,3>>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<Vector>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("PrintOnGaussPoints", [](GidIO<>& dummy, const Variable<Matrix>& rVariable, const ModelPart& rModelPart, const double SolutionTag){dummy.PrintOnGaussPoints( rVariable, rModelPart, SolutionTag );})
    .def("Flush",&GidIO<>::Flush)
    .def("ChangeOutputName",&GidIO<>::ChangeOutputName)
    .def("CloseResultFile",&GidIO<>::CloseResultFile)
    ;

    py::enum_<GiD_PostMode>(m,"GiDPostMode")
    .value("GiD_PostAscii", GiD_PostAscii)
    .value("GiD_PostAsciiZipped", GiD_PostAsciiZipped)
    .value("GiD_PostBinary", GiD_PostBinary)
    .value("GiD_PostHDF5", GiD_PostHDF5)
    ;

    py::enum_<WriteDeformedMeshFlag>(m,"WriteDeformedMeshFlag")
    .value("WriteDeformed", WriteDeformed)
    .value("WriteUndeformed", WriteUndeformed)
    ;

    py::enum_<WriteConditionsFlag>(m,"WriteConditionsFlag")
    .value("WriteConditions",WriteConditions)
    .value("WriteElementsOnly",WriteElementsOnly)
    .value("WriteConditionsOnly",WriteConditionsOnly)
    ;

    py::enum_<MultiFileFlag>(m,"MultiFileFlag")
    .value("SingleFile",SingleFile)
    .value("MultipleFiles",MultipleFiles)
    ;


    py::class_<VtkOutput, VtkOutput::Pointer, IO>(m, "VtkOutput")
        .def(py::init< ModelPart&>())
        .def(py::init< ModelPart&, Parameters >())
        .def("PrintOutput", &VtkOutput::PrintOutput, py::arg("output_filename")="")
        .def_static("GetDefaultParameters", &VtkOutput::GetDefaultParameters)
        ;

    py::class_<UnvOutput, UnvOutput::Pointer>(m, "UnvOutput")
        .def(py::init<Model&, Parameters>())
        .def(py::init<ModelPart&, const std::string &>())
        .def("InitializeMesh", &UnvOutput::InitializeOutputFile)
        .def("WriteMesh", &UnvOutput::WriteMesh)
        .def("PrintOutput", &UnvOutput::PrintOutput)
        .def("PrintOutput", (void (UnvOutput::*)(const Variable<bool>&, const double)) &UnvOutput::WriteNodalResults)
        .def("PrintOutput", (void (UnvOutput::*)(const Variable<int>&, const double)) &UnvOutput::WriteNodalResults)
        .def("PrintOutput", (void (UnvOutput::*)(const Variable<double>&, const double)) &UnvOutput::WriteNodalResults)
        .def("PrintOutput", (void (UnvOutput::*)(const Variable<array_1d<double,3>>&, const double)) &UnvOutput::WriteNodalResults)
        .def("PrintNonHistoricalOutput", (void (UnvOutput::*)(const Variable<bool>&, const double)) &UnvOutput::WriteNodalNonHistoricalResults)
        .def("PrintNonHistoricalOutput", (void (UnvOutput::*)(const Variable<int>&, const double)) &UnvOutput::WriteNodalNonHistoricalResults)
        .def("PrintNonHistoricalOutput", (void (UnvOutput::*)(const Variable<double>&, const double)) &UnvOutput::WriteNodalNonHistoricalResults)
        .def("PrintNonHistoricalOutput", (void (UnvOutput::*)(const Variable<array_1d<double,3>>&, const double)) &UnvOutput::WriteNodalNonHistoricalResults)
        ;


    py::class_<StlIO, StlIO::Pointer, IO>(m, "StlIO")
        .def(py::init<std::filesystem::path const& >())
        .def(py::init<std::filesystem::path const&, Parameters>())
        ;

    py::class_<ObjIO, ObjIO::Pointer, IO>(m, "ObjIO")
        .def(py::init<std::filesystem::path const& >())
        .def(py::init<std::filesystem::path const&, Parameters>())
        ;

    // Import of CAD models to the model part
    py::class_<CadJsonInput<>, CadJsonInput<>::Pointer>(m, "CadJsonInput")
        .def(py::init<const std::string &>())
        .def(py::init<const std::string&, std::size_t>())
        .def(py::init<Parameters>())
        .def(py::init<Parameters, std::size_t>())
        .def("ReadModelPart", &CadJsonInput<>::ReadModelPart)
        ;

    auto vtu_output = py::class_<VtuOutput, VtuOutput::Pointer>(m, "VtuOutput");

    py::enum_<VtuOutput::WriterFormat>(vtu_output, "WriterFormat")
        .value("ASCII", VtuOutput::WriterFormat::ASCII)
        .value("BINARY", VtuOutput::WriterFormat::BINARY)
        .value("RAW", VtuOutput::WriterFormat::RAW)
        .value("COMPRESSED_RAW", VtuOutput::WriterFormat::COMPRESSED_RAW)
        .export_values()
        ;

    vtu_output
        .def(py::init<ModelPart&, const bool, const VtuOutput::WriterFormat, const std::size_t, const bool, const bool, const IndexType>(),
            py::arg("model_part"),
            py::arg("is_initial_configuration") = true,
            py::arg("output_format") = VtuOutput::WriterFormat::COMPRESSED_RAW,
            py::arg("precision") = 9,
            py::arg("output_sub_model_parts") = false,
            py::arg("write_ids") = false,
            py::arg("echo_level") = 0)
        .def("AddFlag", &VtuOutput::AddFlag, py::arg("flag_name"), py::arg("flag"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<int>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<double>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<array_1d<double, 3>>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<array_1d<double, 4>>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<array_1d<double, 6>>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<array_1d<double, 9>>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<Vector>, py::arg("variable"), py::arg("data_location"))
        .def("AddVariable", &VtuOutput::AddVariable<Matrix>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<int>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<double>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<array_1d<double, 3>>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<array_1d<double, 4>>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<array_1d<double, 6>>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<array_1d<double, 9>>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<Vector>, py::arg("variable"), py::arg("data_location"))
        .def("AddIntegrationPointVariable", &VtuOutput::AddIntegrationPointVariable<Matrix>, py::arg("variable"), py::arg("data_location"))
        .def("AddTensorAdaptor", &VtuOutput::AddTensorAdaptor<TensorAdaptor<bool>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("AddTensorAdaptor", &VtuOutput::AddTensorAdaptor<TensorAdaptor<int>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("AddTensorAdaptor", &VtuOutput::AddTensorAdaptor<TensorAdaptor<double>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("ReplaceTensorAdaptor", &VtuOutput::ReplaceTensorAdaptor<TensorAdaptor<bool>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("ReplaceTensorAdaptor", &VtuOutput::ReplaceTensorAdaptor<TensorAdaptor<int>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("ReplaceTensorAdaptor", &VtuOutput::ReplaceTensorAdaptor<TensorAdaptor<double>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("EmplaceTensorAdaptor", &VtuOutput::EmplaceTensorAdaptor<TensorAdaptor<bool>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("EmplaceTensorAdaptor", &VtuOutput::EmplaceTensorAdaptor<TensorAdaptor<int>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("EmplaceTensorAdaptor", &VtuOutput::EmplaceTensorAdaptor<TensorAdaptor<double>::Pointer>, py::arg("tensor_adaptor_name"), py::arg("tensor_adaptor"))
        .def("GetModelPart", &VtuOutput::GetModelPart, py::return_value_policy::reference)
        .def("GetOutputContainerList", &VtuOutput::GetOutputContainerList)
        .def("GetUnstructuredGrids", &VtuOutput::GetUnstructuredGrids)
        .def("GetConnectivityData", &VtuOutput::GetConnectivityData<ModelPart::ConditionsContainerType::Pointer>, py::arg("nodes"), py::arg("conditions"))
        .def("GetConnectivityData", &VtuOutput::GetConnectivityData<ModelPart::ElementsContainerType::Pointer>, py::arg("nodes"), py::arg("elements"))
        .def("PrintOutput", py::overload_cast<const std::string&>(&VtuOutput::PrintOutput), py::arg("output_file_name_prefix"))
        .def("PrintOutput", py::overload_cast<const std::string&, const int, const double>(&VtuOutput::PrintOutput), py::arg("output_file_name_prefix"), py::arg("step"), py::arg("time"))
        .def("__str__", PrintObject<VtuOutput>)
        ;

    py::class_<EnSightOutput, EnSightOutput::Pointer, IO>(m, "EnSightOutput")
    .def(py::init<ModelPart&>())
    .def(py::init<ModelPart&, Parameters>())
    .def("PrintOutput", &EnSightOutput::PrintOutput, py::arg("output_filename")="")
    .def_static("GetDefaultParameters", &EnSightOutput::GetDefaultParameters)
    ;

    py::class_<TabularDatabaseIO, TabularDatabaseIO::Pointer>(m, "TabularDatabaseIO")
        .def("GetRowIds", &TabularDatabaseIO::GetRowIds)
        .def("GetTableId", &TabularDatabaseIO::GetTableId)
        .def("Initialize", &TabularDatabaseIO::Initialize, py::arg("table_id") = 0)
        .def("Finalize", &TabularDatabaseIO::Finalize, py::arg("table_id") = 0)
        .def("ReadBool", [](TabularDatabaseIO& rSelf, const IndexType RowId, const std::string& rKey) { bool value; rSelf.Read(value, RowId, rKey); return value; }, py::arg("row_id"), py::arg("key"))
        .def("ReadInt", [](TabularDatabaseIO& rSelf, const IndexType RowId, const std::string& rKey) { int value; rSelf.Read(value, RowId, rKey); return value; }, py::arg("row_id"), py::arg("key"))
        .def("ReadFloat", [](TabularDatabaseIO& rSelf, const IndexType RowId, const std::string& rKey) { double value; rSelf.Read(value, RowId, rKey); return value; }, py::arg("row_id"), py::arg("key"))
        .def("ReadString", [](TabularDatabaseIO& rSelf, const IndexType RowId, const std::string& rKey) { std::string value; rSelf.Read(value, RowId, rKey); return value; }, py::arg("row_id"), py::arg("key"))
        .def("Write", py::overload_cast<const bool, const int, const std::string&>(&TabularDatabaseIO::Write), py::arg("value"), py::arg("row_id"), py::arg("key"))
        .def("Write", py::overload_cast<const int, const int, const std::string&>(&TabularDatabaseIO::Write), py::arg("value"), py::arg("row_id"), py::arg("key"))
        .def("Write", py::overload_cast<const double, const int, const std::string&>(&TabularDatabaseIO::Write), py::arg("value"), py::arg("row_id"), py::arg("key"))
        .def("Write", py::overload_cast<const std::string&, const int, const std::string&>(&TabularDatabaseIO::Write), py::arg("value"), py::arg("row_id"), py::arg("key"))
        .def("__str__", PrintObject<TabularDatabaseIO>)
        ;

    py::class_<CSVDatabaseIO, CSVDatabaseIO::Pointer, TabularDatabaseIO>(m, "CSVDatabaseIO")
        .def(py::init<const std::string&, const DataCommunicator&, const std::string&, const std::string&, const std::string&, const IndexType>(),
            py::arg("input_csv_file_name"),
            py::arg("data_communicator"),
            py::arg("table_id_tag") = "<TABLE_ID>",
            py::arg("row_id_name") = "STEP",
            py::arg("boolean_true_value") = "1",
            py::arg("echo_level") = 0)
        .def(py::init<const std::string&, const DataCommunicator&, const std::string&, const std::string&, const std::string&, const std::string&, const bool, const bool, const IndexType, const IndexType, const IndexType, const std::string&, const std::string&, const IndexType>(),
            py::arg("output_csv_file_name"),
            py::arg("data_communicator"),
            py::arg("title"),
            py::arg("header_information"),
            py::arg("table_id_tag") = "<TABLE_ID>",
            py::arg("row_id_name") = "STEP",
            py::arg("write_kratos_version") = true,
            py::arg("write_time_stamp") = true,
            py::arg("int_length") = 7,
            py::arg("float_precision") = 9,
            py::arg("string_length") = 10,
            py::arg("boolean_false_value") = "0",
            py::arg("boolean_true_value") = "1",
            py::arg("echo_level") = 0)
        ;
}
}  // namespace Kratos::Python.