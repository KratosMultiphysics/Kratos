//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes

// External includes

// Project includes
#include "includes/define_python.h"
#include "geometries/point.h"
#include "includes/node.h"
#include "python/containers_interface.h"
#include "python/add_geometries_to_python.h"
#include "geometries/geometry.h"
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/line_3d_2.h"
#include "geometries/line_3d_3.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/pyramid_3d_5.h"
#include "geometries/pyramid_3d_13.h"
#include "geometries/prism_3d_6.h"
#include "geometries/prism_3d_15.h"
#include "geometries/hexahedra_3d_8.h"
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"
// Nurbs Geometries
#include "geometries/nurbs_volume_geometry.h"
#include "geometries/nurbs_surface_geometry.h"
#include "geometries/nurbs_curve_geometry.h"
#include "geometries/nurbs_curve_on_surface_geometry.h"
#include "geometries/surface_in_nurbs_volume_geometry.h"
#include "geometries/brep_surface.h"
#include "geometries/brep_curve.h" 
// Locally refined geometries
#include "geometries/thb_surface_geometry.h"
#include "geometries/thb_curve_geometry.h"
#include "geometries/local_refined_brep_surface.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_surface_refinement_utilities.h"

namespace Kratos::Python
{

/// Type tag to pass a geometry type to the generic binding lambdas below.
template<class TType>
struct THBCurveTypeTag { using type = TType; };
    using IndexType = std::size_t;
    using SizeType = std::size_t;
    using NodeType = Node;
    using NodeContainerType = PointerVector<NodeType>;
    using GeometryType = Geometry<NodeType>;
    using PointsArrayType = typename GeometryType::PointsArrayType;
    using IntegrationPointsArrayType = typename GeometryType::IntegrationPointsArrayType;
    using GeometriesArrayType = typename GeometryType::GeometriesArrayType;
    using CoordinatesArrayType = typename Point::CoordinatesArrayType;
    using PointVectorType = Kratos::PointerVector<Kratos::Point>;

    const PointerVector< Node >& ConstGetPoints( GeometryType& geom ) { return geom.Points(); }
    PointerVector< Node >& GetPoints( GeometryType& geom ) { return geom.Points(); }

    // Id utilities
    void SetId1(
        GeometryType& dummy, IndexType geometry_id)
    {
        return(dummy.SetId(geometry_id));
    }

    void SetId2(
        GeometryType& dummy, const std::string& geometry_name)
    {
        return(dummy.SetId(geometry_name));
    }

    bool IsIdGeneratedFromString1(GeometryType& dummy)
    {
        return(dummy.IsIdGeneratedFromString());
    }

    bool IsIdSelfAssigned1(GeometryType& dummy)
    {
        return(dummy.IsIdSelfAssigned());
    }

    ///@}
    ///@name Set and Calculate
    ///@{

    template< class TDataType >
    void Assign(
        GeometryType& dummy, const Variable<TDataType>& rVariable, TDataType Value)
    {
        dummy.Assign(rVariable, Value);
    }

    template< class TDataType >
    TDataType Calculate(
        GeometryType& dummy, const Variable<TDataType>& rVariable)
    {
        TDataType Output;
        dummy.Calculate(rVariable, Output);
        return Output;
    }

    ///@}

void  AddGeometriesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    typedef Node NodeType;
    typedef NodeType::Pointer pNodeType;
    typedef Geometry<NodeType > GeometryType;

    py::class_<GeometryType, GeometryType::Pointer >(m, "Geometry")
    .def(py::init<>())
    .def(py::init< IndexType >())
    .def(py::init< std::string >())
    .def(py::init< GeometryType::PointsArrayType& >())
    .def(py::init< IndexType, GeometryType::PointsArrayType& >())
    .def(py::init< std::string, GeometryType::PointsArrayType& >())
    // Id functions
    .def_property("Id", &GeometryType::Id, SetId1)
    .def_property_readonly("Name", &GeometryType::Name)
    .def("SetId", SetId1)
    .def("SetId", SetId2)
    .def("IsIdGeneratedFromString", IsIdGeneratedFromString1)
    .def("IsIdSelfAssigned", IsIdSelfAssigned1)
    .def_static("GenerateId", &GeometryType::GenerateId)
    // Dimension access
    .def("WorkingSpaceDimension", &GeometryType::WorkingSpaceDimension)
    .def("LocalSpaceDimension", &GeometryType::LocalSpaceDimension)
    .def("DomainSize", &GeometryType::DomainSize)
    .def("EdgesNumber", &GeometryType::EdgesNumber)
    .def("PointsNumber", &GeometryType::PointsNumber)
    .def("PointsNumberInDirection", &GeometryType::PointsNumberInDirection)
    .def("PolynomialDegree", &GeometryType::PolynomialDegree)
    .def("SpansLocalSpace", [](GeometryType& self, IndexType LocalDirectionIndex)
    {
        std::vector<double> spans;
        self.SpansLocalSpace(spans, LocalDirectionIndex);
        return spans;
    }, py::arg("local_direction_index") = 0)
    // Geometry data
    .def("GetDefaultIntegrationMethod", &GeometryType::GetDefaultIntegrationMethod)
    .def("GetGeometryFamily", &GeometryType::GetGeometryFamily)
    .def("GetGeometryType", &GeometryType::GetGeometryType)
    // Geometry Parts
    .def("GetGeometryPart", [](GeometryType& self, IndexType Index)
        { return(self.GetGeometryPart(Index)); })
    .def_property_readonly_static("BACKGROUND_GEOMETRY_INDEX", [](py::object)
        { return GeometryType::BACKGROUND_GEOMETRY_INDEX; })
    // Integration
    .def("IntegrationPointsNumber", [](GeometryType& self)
        { return(self.IntegrationPointsNumber()); })
    // Quadrature points
    .def("CreateQuadraturePointGeometries", [](GeometryType& self,
        GeometriesArrayType& rResultGeometries, IndexType NumberOfShapeFunctionDerivatives)
        {
            IntegrationInfo integration_info = self.GetDefaultIntegrationInfo();
            return(self.CreateQuadraturePointGeometries(rResultGeometries, NumberOfShapeFunctionDerivatives, integration_info));
        })
    .def("CreateQuadraturePointGeometries", [](GeometryType& self,
        GeometriesArrayType& rResultGeometries, IndexType NumberOfShapeFunctionDerivatives, std::vector<std::array<double,4>>& rIntegrationPoints)
        {
            IntegrationPointsArrayType integration_points(rIntegrationPoints.size());
            for( IndexType i = 0; i < rIntegrationPoints.size(); ++i){
                IntegrationPoint<3> point_tmp(rIntegrationPoints[i][0],rIntegrationPoints[i][1],rIntegrationPoints[i][2],rIntegrationPoints[i][3]);
                integration_points[i] = point_tmp;
            }
            IntegrationInfo integration_info = self.GetDefaultIntegrationInfo();
            return(self.CreateQuadraturePointGeometries(rResultGeometries, NumberOfShapeFunctionDerivatives, integration_points, integration_info)); })
    // Normal
    .def("Normal", [](GeometryType& self)
        { const auto& r_type = self.GetGeometryType();
          KRATOS_WARNING_IF("Geometry", !(r_type == GeometryData::KratosGeometryType::Kratos_Line2D2 || r_type == GeometryData::KratosGeometryType::Kratos_Triangle3D3))
              << "WARNING:: Your geometry is not linear, please provide local coordinates or a GP index. Normal will be computed at zero local coordinates." << std::endl;
          CoordinatesArrayType LocalCoords;
          LocalCoords.clear();
          return(self.Normal(LocalCoords)); })
    .def("Normal", [](GeometryType& self, CoordinatesArrayType& LocalCoords)
        { return(self.Normal(LocalCoords)); })
    .def("Normal", [](GeometryType& self, IndexType IntegrationPointIndex)
        { return(self.Normal(IntegrationPointIndex)); })
    .def("UnitNormal", [](GeometryType& self)
        { const auto& r_type = self.GetGeometryType();
          KRATOS_WARNING_IF("Geometry", !(r_type == GeometryData::KratosGeometryType::Kratos_Line2D2 || r_type == GeometryData::KratosGeometryType::Kratos_Triangle3D3))
              << "Your geometry is not linear, please provide local coordinates or a GP index. Normal will be computed at zero local coordinates." << std::endl;
          CoordinatesArrayType LocalCoords;
          LocalCoords.clear();
          return(self.UnitNormal(LocalCoords)); })
    .def("UnitNormal", [](GeometryType& self, CoordinatesArrayType& LocalCoords)
        { return(self.UnitNormal(LocalCoords)); })
    .def("UnitNormal", [](GeometryType& self, IndexType IntegrationPointIndex)
        { return(self.UnitNormal(IntegrationPointIndex)); })
     // Jacobian
    .def("Jacobian", [](GeometryType& self, IndexType IntegrationPointIndex)
        { Matrix results; return(self.Jacobian(results, IntegrationPointIndex)); })
    .def("DeterminantOfJacobian", [](GeometryType& self)
        { Vector results; return(self.DeterminantOfJacobian(results)); })
    .def("DeterminantOfJacobian", [](GeometryType& self, IndexType IntegrationPointIndex)
        { return(self.DeterminantOfJacobian(IntegrationPointIndex)); })
    // ShapeFunctionsValues
    .def("ShapeFunctionsValues", [](GeometryType& self)
        { return(self.ShapeFunctionsValues()); })
    .def("ShapeFunctionDerivatives", [](GeometryType& self, IndexType DerivativeOrderIndex,
        IndexType IntegrationPointIndex)
        { return(self.ShapeFunctionDerivatives(DerivativeOrderIndex, IntegrationPointIndex, self.GetDefaultIntegrationMethod())); })
    // Mapping
    .def("GlobalCoordinates", [](GeometryType& self, CoordinatesArrayType& LocalCoordinates)
        {
        CoordinatesArrayType result = ZeroVector( 3 );
        return(self.GlobalCoordinates(result, LocalCoordinates)); })
    .def("ProjectionPointGlobalToLocalSpace",[](const GeometryType& self,const CoordinatesArrayType& rPointGlobalCoordinates, const double Tolerance)
        {
            CoordinatesArrayType projected_point_local_coordinates;
            projected_point_local_coordinates.clear();

            const int projection_status =
                self.ProjectionPointGlobalToLocalSpace(
                    rPointGlobalCoordinates,
                    projected_point_local_coordinates,
                    Tolerance
                );

            return py::make_tuple(
                projection_status,
                projected_point_local_coordinates
            );
        },
        py::arg("point_global_coordinates"),
        py::arg("tolerance") = std::numeric_limits<double>::epsilon())
    // Geometrical
    .def("Center",&GeometryType::Center)
    .def("Length",&GeometryType::Length)
    .def("Area",&GeometryType::Area)
    .def("Volume",&GeometryType::Volume)
    // Intersection
    .def("HasIntersection",[](GeometryType& self, const GeometryType& rThisGeometry)
            { return(self.HasIntersection(rThisGeometry)); })
    .def("HasIntersection",[](GeometryType& self, const Point& rLowPoint, const Point& rHighPoint)
            { return(self.HasIntersection(rLowPoint, rHighPoint)); })
    .def("GetIntersectionPoints",[](GeometryType& self, const GeometryType& rThisGeometry)
            {   pybind11::list point_list;
                const auto int_points = self.GetIntersectionPoints(rThisGeometry);
                for( auto& r_point : int_points) {
                    point_list.append(r_point);
                }
                return point_list; 
            })
    // Assign
    .def("Assign", Assign<bool>)
    .def("Assign", Assign<int>)
    .def("Assign", Assign<double>)
    .def("Assign", Assign<array_1d<double, 2>>)
    .def("Assign", Assign<array_1d<double, 3>>)
    .def("Assign", Assign<array_1d<double, 6>>)
    .def("Assign", Assign<Vector>)
    .def("Assign", Assign<Matrix>)
    // Calculate
    .def("Calculate", Calculate<bool>)
    .def("Calculate", Calculate<int>)
    .def("Calculate", Calculate<double>)
    .def("Calculate", Calculate<array_1d<double, 2>>)
    .def("Calculate", Calculate<array_1d<double, 3>>)
    .def("Calculate", Calculate<array_1d<double, 6>>)
    .def("Calculate", Calculate<Vector>)
    .def("Calculate", Calculate<Matrix>)
    // Info
    .def("Info",&GeometryType::Info)
    // Print
    .def("__str__", PrintObject<GeometryType>)
    // Access to nodes
    .def("__getitem__", [](GeometryType& self, unsigned int i){return self(i);} )
    .def("__iter__",    [](GeometryType& self){return py::make_iterator(self.begin(), self.end());},  py::keep_alive<0,1>())
    .def("__len__",     [](GeometryType& self){return self.PointsNumber();} )
    ;

    // 2D
    py::class_<Line2D2<NodeType>, Line2D2<NodeType>::Pointer,  GeometryType  >(m,"Line2D2").def(py::init<pNodeType, pNodeType>())
    ;
    py::class_<Line2D3<NodeType>, Line2D3<NodeType>::Pointer,  GeometryType  >(m,"Line2D3").def(py::init<pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Triangle2D3<NodeType>, Triangle2D3<NodeType>::Pointer,  GeometryType  >(m,"Triangle2D3").def(py::init<pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Triangle2D6<NodeType>, Triangle2D6<NodeType>::Pointer,  GeometryType  >(m,"Triangle2D6").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral2D4<NodeType>, Quadrilateral2D4<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral2D4").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral2D8<NodeType>, Quadrilateral2D8<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral2D8").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral2D9<NodeType>, Quadrilateral2D9<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral2D9").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;

    // 3D
    py::class_<Line3D2<NodeType>, Line3D2<NodeType>::Pointer,  GeometryType  >(m,"Line3D2").def(py::init<pNodeType, pNodeType>())
    ;
    py::class_<Line3D3<NodeType>, Line3D3<NodeType>::Pointer,  GeometryType  >(m,"Line3D3").def(py::init<pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Triangle3D3<NodeType>, Triangle3D3<NodeType>::Pointer,  GeometryType  >(m,"Triangle3D3").def(py::init<pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Triangle3D6<NodeType>, Triangle3D6<NodeType>::Pointer,  GeometryType  >(m,"Triangle3D6").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral3D4<NodeType>, Quadrilateral3D4<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral3D4").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral3D8<NodeType>, Quadrilateral3D8<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral3D8").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Quadrilateral3D9<NodeType>, Quadrilateral3D9<NodeType>::Pointer,  GeometryType  >(m,"Quadrilateral3D9").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Tetrahedra3D4<NodeType>, Tetrahedra3D4<NodeType>::Pointer,  GeometryType  >(m,"Tetrahedra3D4").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Tetrahedra3D10<NodeType>, Tetrahedra3D10<NodeType>::Pointer,  GeometryType  >(m,"Tetrahedra3D10").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Pyramid3D5<NodeType>, Pyramid3D5<NodeType>::Pointer,  GeometryType  >(m,"Pyramid3D5").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Pyramid3D13<NodeType>, Pyramid3D13<NodeType>::Pointer,  GeometryType  >(m,"Pyramid3D13").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Prism3D6<NodeType>, Prism3D6<NodeType>::Pointer,  GeometryType  >(m,"Prism3D6").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Prism3D15<NodeType>, Prism3D15<NodeType>::Pointer,  GeometryType  >(m,"Prism3D15").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Hexahedra3D8<NodeType>, Hexahedra3D8<NodeType>::Pointer,  GeometryType  >(m,"Hexahedra3D8").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Hexahedra3D20<NodeType>, Hexahedra3D20<NodeType>::Pointer,  GeometryType  >(m,"Hexahedra3D20").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;
    py::class_<Hexahedra3D27<NodeType>, Hexahedra3D27<NodeType>::Pointer,  GeometryType  >(m,"Hexahedra3D27").def(py::init<pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType, pNodeType>())
    ;

    // Adding PointsArrayType to interface
    PointerVectorPythonInterface<PointsArrayType>().CreateInterface(m,"NodesVector");

    // Adding GeometriesArrayType to interface
    PointerVectorPythonInterface<GeometriesArrayType>().CreateInterface(m, "GeometriesVector");

    /// Nurbs Geometries
    // NurbsVolumeGeometry
    py::class_<NurbsVolumeGeometry<NodeContainerType>, NurbsVolumeGeometry<NodeContainerType>::Pointer, GeometryType >(m, "NurbsVolumeGeometry")
        .def(py::init<const PointsArrayType&, const SizeType, const SizeType, const SizeType, const Vector&, const Vector&, const Vector&>())
        .def("PolynomialDegreeU", &NurbsVolumeGeometry<NodeContainerType>::PolynomialDegreeU)
        .def("PolynomialDegreeV", &NurbsVolumeGeometry<NodeContainerType>::PolynomialDegreeV)
        .def("PolynomialDegreeW", &NurbsVolumeGeometry<NodeContainerType>::PolynomialDegreeW)
        .def("KnotsU", &NurbsVolumeGeometry<NodeContainerType>::KnotsU)
        .def("KnotsV", &NurbsVolumeGeometry<NodeContainerType>::KnotsV)
        .def("KnotsW", &NurbsVolumeGeometry<NodeContainerType>::KnotsW)
        .def("NumberOfKnotsU", &NurbsVolumeGeometry<NodeContainerType>::NumberOfKnotsU)
        .def("NumberOfKnotsV", &NurbsVolumeGeometry<NodeContainerType>::NumberOfKnotsV)
        .def("NumberOfKnotsW", &NurbsVolumeGeometry<NodeContainerType>::NumberOfKnotsW)
        .def("IsRational", &NurbsVolumeGeometry<NodeContainerType>::IsRational)
        .def("NumberOfControlPointsU", &NurbsVolumeGeometry<NodeContainerType>::NumberOfControlPointsU)
        .def("NumberOfControlPointsV", &NurbsVolumeGeometry<NodeContainerType>::NumberOfControlPointsV)
        .def("NumberOfControlPointsW", &NurbsVolumeGeometry<NodeContainerType>::NumberOfControlPointsW)
        ;

    // NurbsSurfaceGeometry3D
    py::class_<NurbsSurfaceGeometry<3, NodeContainerType>, NurbsSurfaceGeometry<3, NodeContainerType>::Pointer, GeometryType >(m, "NurbsSurfaceGeometry3D")
        .def(py::init<const PointsArrayType&, const SizeType, const SizeType, const Vector&, const Vector&>())
        .def(py::init<const PointsArrayType&, const SizeType, const SizeType, const Vector&, const Vector&, const Vector&>())
        .def("PolynomialDegreeU", &NurbsSurfaceGeometry<3, NodeContainerType>::PolynomialDegreeU)
        .def("PolynomialDegreeV", &NurbsSurfaceGeometry<3, NodeContainerType>::PolynomialDegreeV)
        .def("KnotsU", &NurbsSurfaceGeometry<3, NodeContainerType>::KnotsU)
        .def("KnotsV", &NurbsSurfaceGeometry<3, NodeContainerType>::KnotsV)
        .def("NumberOfKnotsU", &NurbsSurfaceGeometry<3, NodeContainerType>::NumberOfKnotsU)
        .def("NumberOfKnotsV", &NurbsSurfaceGeometry<3, NodeContainerType>::NumberOfKnotsV)
        .def("IsRational", &NurbsSurfaceGeometry<3, NodeContainerType>::IsRational)
        .def("Weights", &NurbsSurfaceGeometry<3, NodeContainerType>::Weights)
        .def("NumberOfControlPointsU", &NurbsSurfaceGeometry<3, NodeContainerType>::NumberOfControlPointsU)
        .def("NumberOfControlPointsV", &NurbsSurfaceGeometry<3, NodeContainerType>::NumberOfControlPointsV)
        ;

    // NurbsCurveGeometry3D
    py::class_<NurbsCurveGeometry<3, NodeContainerType>, NurbsCurveGeometry<3, NodeContainerType>::Pointer, GeometryType >(m, "NurbsCurveGeometry3D")
        .def(py::init<const PointsArrayType&, const SizeType, const Vector&>())
        .def(py::init<const PointsArrayType&, const SizeType, const Vector&, const Vector&>())
        .def("PolynomialDegree", &NurbsCurveGeometry<3, NodeContainerType>::PolynomialDegree)
        .def("Knots", &NurbsCurveGeometry<3, NodeContainerType>::Knots)
        .def("NumberOfKnots", &NurbsCurveGeometry<3, NodeContainerType>::NumberOfKnots)
        .def("NumberOfControlPoints", &NurbsCurveGeometry<3, NodeContainerType>::NumberOfNonzeroControlPoints)
        .def("IsRational", &NurbsCurveGeometry<3, NodeContainerType>::IsRational)
        .def("Weights", &NurbsCurveGeometry<3, NodeContainerType>::Weights)
        ;

    // NurbsCurveGeometry2D (constructed with nodes)
    py::class_<NurbsCurveGeometry<2, NodeContainerType>, NurbsCurveGeometry<2, NodeContainerType>::Pointer, GeometryType >(m, "NurbsCurveGeometry2D")
        .def(py::init<const PointsArrayType&, const SizeType, const Vector>())
        .def(py::init<const PointsArrayType&, const SizeType, const Vector, const Vector>())
        .def("PolynomialDegree", &NurbsCurveGeometry<2, NodeContainerType>::PolynomialDegree)
        .def("Knots", &NurbsCurveGeometry<2, NodeContainerType>::Knots)
        .def("NumberOfKnots", &NurbsCurveGeometry<2, NodeContainerType>::NumberOfKnots)
        .def("NumberOfControlPoints", &NurbsCurveGeometry<2, NodeContainerType>::NumberOfNonzeroControlPoints)
        .def("IsRational", &NurbsCurveGeometry<2, NodeContainerType>::IsRational)
        .def("Weights", &NurbsCurveGeometry<2, NodeContainerType>::Weights)
        ;
    
    // NurbsCurveGeometry2D (constructed with points)
    using NurbsCurveGeometry2DPointType = Kratos::NurbsCurveGeometry<2, PointVectorType>;
    py::class_<NurbsCurveGeometry2DPointType,
            NurbsCurveGeometry2DPointType::Pointer>(m, "NurbsCurveGeometry2DPoint")
        .def(py::init([](const py::list& py_points, const SizeType degree, const Vector& knot_vector)
        {
            typename NurbsCurveGeometry2DPointType::PointsArrayType points;

            for (std::size_t i = 0; i < py_points.size(); ++i) {
                auto p_point = py::cast<std::shared_ptr<Kratos::Point>>(py_points[i]);
                points.push_back(p_point);
            }

            return Kratos::make_shared<NurbsCurveGeometry2DPointType>(points, degree, knot_vector);
        }))
        .def(py::init([](const py::list& py_points, const SizeType degree, const Vector& knot_vector, const Vector& weights)
        {
            typename NurbsCurveGeometry2DPointType::PointsArrayType points;

            for (std::size_t i = 0; i < py_points.size(); ++i) {
                auto p_point = py::cast<std::shared_ptr<Kratos::Point>>(py_points[i]);
                points.push_back(p_point);
            }

            return Kratos::make_shared<NurbsCurveGeometry2DPointType>(points, degree, knot_vector, weights);
        }))
        .def("PolynomialDegree", &NurbsCurveGeometry2DPointType::PolynomialDegree)
        .def("Knots", &NurbsCurveGeometry2DPointType::Knots)
        .def("NumberOfKnots", &NurbsCurveGeometry2DPointType::NumberOfKnots)
        .def("NumberOfControlPoints", &NurbsCurveGeometry2DPointType::NumberOfNonzeroControlPoints)
        .def("IsRational", &NurbsCurveGeometry2DPointType::IsRational)
        .def("Weights", &NurbsCurveGeometry2DPointType::Weights);

    // NurbsCurveOnSurface3D
    using NurbsCurveOnSurfaceGeometry3DType = Kratos::NurbsCurveOnSurfaceGeometry<3, NodeContainerType, NodeContainerType>;
    py::class_<NurbsCurveOnSurfaceGeometry3DType, NurbsCurveOnSurfaceGeometry3DType::Pointer, GeometryType>(m, "NurbsCurveOnSurfaceGeometry3D")
        .def(py::init<
            NurbsCurveOnSurfaceGeometry3DType::NurbsSurfaceType::Pointer,
            NurbsCurveOnSurfaceGeometry3DType::NurbsCurveType::Pointer>())
        ;

    // BrepCurveOnSurface
    using BrepSurfaceType = Kratos::BrepSurface<NodeContainerType, false, PointVectorType>;
    using BrepCurveOnSurfaceType = typename BrepSurfaceType::BrepCurveOnSurfaceType;
    py::class_<BrepCurveOnSurfaceType, typename BrepCurveOnSurfaceType::Pointer, GeometryType>(m, "BrepCurveOnSurface")
        .def(py::init<
            typename BrepCurveOnSurfaceType::NurbsSurfaceType::Pointer,
            typename BrepCurveOnSurfaceType::NurbsCurveType::Pointer,
            bool>(),
            py::arg("surface"),
            py::arg("curve"),
            py::arg("same_curve_direction") = true
        );

    // BrepSurface
    py::class_<BrepSurfaceType, typename BrepSurfaceType::Pointer, GeometryType>(m, "BrepSurface")
        .def(py::init([](
            typename BrepSurfaceType::NurbsSurfaceType::Pointer pSurface,
            const py::list& py_outer_loops,
            const py::list& py_inner_loops)
        {
            using CurvePointerType = typename BrepSurfaceType::BrepCurveOnSurfaceType::Pointer;
            using LoopType = typename BrepSurfaceType::BrepCurveOnSurfaceLoopType;
            using LoopArrayType = typename BrepSurfaceType::BrepCurveOnSurfaceLoopArrayType;

            LoopArrayType outer_loops(py_outer_loops.size());
            LoopArrayType inner_loops(py_inner_loops.size());

            for (std::size_t k = 0; k < py_outer_loops.size(); ++k) {
                py::list py_loop = py::cast<py::list>(py_outer_loops[k]);
                LoopType loop(py_loop.size());

                for (std::size_t i = 0; i < py_loop.size(); ++i) {
                    loop[i] = py::cast<CurvePointerType>(py_loop[i]);
                }

                outer_loops[k] = loop;
            }

            for (std::size_t k = 0; k < py_inner_loops.size(); ++k) {
                py::list py_loop = py::cast<py::list>(py_inner_loops[k]);
                LoopType loop(py_loop.size());

                for (std::size_t i = 0; i < py_loop.size(); ++i) {
                    loop[i] = py::cast<CurvePointerType>(py_loop[i]);
                }

                inner_loops[k] = loop;
            }

            return Kratos::make_shared<BrepSurfaceType>(pSurface, outer_loops, inner_loops);
        }))
        .def("EvaluateShapeFunctionsAtLocalCoordinates",
            [](const BrepSurfaceType& self, const CoordinatesArrayType& rLocal, const IndexType derivative_order)
            {
                std::vector<IndexType> cp_ids;
                Vector shape_functions_values;
                self.ShapeFunctionsValuesAndCPIndices(rLocal, cp_ids, shape_functions_values, derivative_order, nullptr);
                return py::make_tuple(cp_ids, shape_functions_values);
            },
            py::arg("local_coordinates"),
            py::arg("derivative_order") = 0
        )
        .def("WeightsByNodeId", [](const BrepSurfaceType& self)
            {
                // weight of each control point of the underlying NURBS surface (1 for non-rational surfaces)
                const auto p_surface = std::dynamic_pointer_cast<typename BrepSurfaceType::NurbsSurfaceType>(
                    self.pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX));
                KRATOS_ERROR_IF(p_surface == nullptr) << "BrepSurface: the background geometry is not a NURBS surface." << std::endl;
                const Vector& r_weights = p_surface->Weights();
                std::unordered_map<IndexType, double> result;
                for (IndexType i = 0; i < p_surface->size(); ++i) {
                    result[(*p_surface)[i].Id()] = r_weights.size() > 0 ? r_weights[i] : 1.0;
                }
                return result;
            }
        )
        .def("KnotsU", [](const BrepSurfaceType& self)
            {
                return self.KnotsU();
            }
        )
        .def("KnotsV", [](const BrepSurfaceType& self)
        {
            return self.KnotsV();
        }
        )
        .def("ComputeSpanTriangulationLocalSpace",
            [](const BrepSurfaceType& self,
            const double u0,
            const double u1,
            const double v0,
            const double v1)
            {
                std::vector<Matrix> triangles;

                const bool is_trimmed =
                    self.ComputeSpanTriangulationLocalSpace(u0, u1, v0, v1, triangles);

                return py::make_tuple(is_trimmed, triangles);
            },
            py::arg("u0"),
            py::arg("u1"),
            py::arg("v0"),
            py::arg("v1")
        );

    // BrepCurve
    using ContainerNodeType = PointerVector<Node>;
    using ContainerEmbeddedNodeType = PointerVector<Point>;
    using BrepCurveType = BrepCurve<ContainerNodeType, ContainerEmbeddedNodeType>;
    py::class_<BrepCurveType, typename BrepCurveType::Pointer, GeometryType>(m, "BrepCurve")
        .def(
            py::init<
                typename BrepCurveType::NurbsCurveType::Pointer
            >(),
            py::arg("nurbs_curve")
        )
        .def(
            "Knots",
            [](const BrepCurveType& self)
            {
                return self.Knots();
            }
        )
        .def(
            "EvaluateShapeFunctionsAtLocalCoordinates",
            [](const BrepCurveType& self,
            const BrepCurveType::CoordinatesArrayType& rLocalCoordinates,
            const BrepCurveType::IndexType DerivativeOrder)
            {
                std::vector<BrepCurveType::IndexType> control_point_ids;
                Vector shape_function_values;

                self.ShapeFunctionsValuesAndCPIndices(
                    rLocalCoordinates,
                    control_point_ids,
                    shape_function_values,
                    DerivativeOrder,
                    nullptr);

                return py::make_tuple(
                    control_point_ids,
                    shape_function_values);
            },
            py::arg("local_coordinates"),
            py::arg("derivative_order") = 0
        );

    py::class_<SurfaceInNurbsVolumeGeometry<3, NodeContainerType>, SurfaceInNurbsVolumeGeometry<3, NodeContainerType>::Pointer, GeometryType>(m, "SurfaceInNurbsVolumeGeometry")
        .def(py::init<NurbsVolumeGeometry<NodeContainerType>::Pointer, GeometryType::Pointer>())
        ;

    // LocalRefinedBrepSurface (wraps BrepSurface + THBSurfaceGeometry)
    using LocalRefinedBrepSurface3DType = LocalRefinedBrepSurface<NodeContainerType, THBSurfaceGeometry<3, NodeContainerType>, false, PointVectorType>;

    py::class_<LocalRefinedBrepSurface3DType, LocalRefinedBrepSurface3DType::Pointer, GeometryType>(m, "LocalRefinedBrepSurface3D")
        .def("GetLocalRefinedSurface", [](LocalRefinedBrepSurface3DType& self)
                -> typename THBSurfaceGeometry<3, NodeContainerType>::Pointer {
            return self.pGetLocalRefinedSurface();
        })
        .def("EvaluateShapeFunctionsAtLocalCoordinates",
            [](const LocalRefinedBrepSurface3DType& self,
               const CoordinatesArrayType& rLocal,
               const IndexType derivative_order) {
                std::vector<IndexType> cp_ids;
                Vector shape_functions_values;
                self.ShapeFunctionsValuesAndCPIndices(
                    rLocal, cp_ids, shape_functions_values, derivative_order, nullptr);
                return py::make_tuple(cp_ids, shape_functions_values);
            },
            py::arg("local_coordinates"),
            py::arg("derivative_order") = 0
        )
        .def("KnotsU", [](const LocalRefinedBrepSurface3DType& self) {
            return self.KnotsU();
        })
        .def("KnotsV", [](const LocalRefinedBrepSurface3DType& self) {
            return self.KnotsV();
        })
        .def("GetActiveCells", [](const LocalRefinedBrepSurface3DType& self) {
            auto cells = self.GetActiveCells();
            py::list result;
            for (const auto& c : cells)
                result.append(py::make_tuple(c[0], c[1], c[2], c[3]));
            return result;
        })
        .def("GetActiveCellsWithDegrees", [](const LocalRefinedBrepSurface3DType& self) {
            // active cells (u0, u1, v0, v1) with the degrees (p, q) of their level
            std::vector<std::array<double, 4>> cells;
            std::vector<std::array<std::size_t, 2>> degrees;
            self.pGetLocalRefinedSurface()->GetActiveCells(cells, degrees);
            py::list result;
            for (std::size_t i = 0; i < cells.size(); ++i)
                result.append(py::make_tuple(py::make_tuple(cells[i][0], cells[i][1], cells[i][2], cells[i][3]),
                                             py::make_tuple(degrees[i][0], degrees[i][1])));
            return result;
        })
        .def("ComputeSpanTriangulationLocalSpace",
            [](const LocalRefinedBrepSurface3DType& self,
               const double u0, const double u1,
               const double v0, const double v1) {
                std::vector<Matrix> triangles;
                const bool is_trimmed =
                    self.ComputeSpanTriangulationLocalSpace(u0, u1, v0, v1, triangles);
                return py::make_tuple(is_trimmed, triangles);
            },
            py::arg("u0"), py::arg("u1"), py::arg("v0"), py::arg("v1")
        )
        ;

    // THB-Spline geometry
    using THBSurfaceGeometry3DType = THBSurfaceGeometry<3, NodeContainerType>;

    py::class_<THBSurfaceGeometry3DType::THBLevel>(m, "THBLevel")
        .def_readonly("DegreeU", &THBSurfaceGeometry3DType::THBLevel::DegreeU)
        .def_readonly("DegreeV", &THBSurfaceGeometry3DType::THBLevel::DegreeV)
        .def_readonly("KnotsU",  &THBSurfaceGeometry3DType::THBLevel::KnotsU)
        .def_readonly("KnotsV",  &THBSurfaceGeometry3DType::THBLevel::KnotsV)
        .def_readonly("Weights", &THBSurfaceGeometry3DType::THBLevel::Weights)
        ;

    py::class_<THBSurfaceGeometry3DType::THBRefinementDomain>(m, "THBRefinementDomain")
        .def_readonly("Level", &THBSurfaceGeometry3DType::THBRefinementDomain::Level)
        .def_readonly("MinU",  &THBSurfaceGeometry3DType::THBRefinementDomain::MinU)
        .def_readonly("MaxU",  &THBSurfaceGeometry3DType::THBRefinementDomain::MaxU)
        .def_readonly("MinV",  &THBSurfaceGeometry3DType::THBRefinementDomain::MinV)
        .def_readonly("MaxV",  &THBSurfaceGeometry3DType::THBRefinementDomain::MaxV)
        ;

    py::class_<THBSurfaceGeometry3DType, THBSurfaceGeometry3DType::Pointer, GeometryType>(m, "THBSurfaceGeometry3D")
        .def(py::init<const PointsArrayType&, const SizeType, const SizeType, const Vector&, const Vector&>())
        .def(py::init<const PointsArrayType&, const SizeType, const SizeType, const Vector&, const Vector&, const Vector&>())
        .def("AddLevelByHRefinement",
             py::overload_cast<const Vector&, const Vector&, const Vector&>(&THBSurfaceGeometry3DType::AddLevelByHRefinement),
             py::arg("knots_u"), py::arg("knots_v"), py::arg("weights") = Vector())
        .def("AddLevelByHRefinement",
             py::overload_cast<const Vector&, const Vector&, ModelPart&, const Vector&>(&THBSurfaceGeometry3DType::AddLevelByHRefinement),
             py::arg("knots_u"), py::arg("knots_v"), py::arg("model_part"), py::arg("weights") = Vector())
        .def("AddLevelByHRefinement",
             py::overload_cast<const SizeType>(&THBSurfaceGeometry3DType::AddLevelByHRefinement),
             py::arg("n_levels"))
        .def("AddLevelByHRefinement",
             py::overload_cast<const SizeType, ModelPart&>(&THBSurfaceGeometry3DType::AddLevelByHRefinement),
             py::arg("n_levels"), py::arg("model_part"))
        .def("AddLevelByPRefinement",
             py::overload_cast<>(&THBSurfaceGeometry3DType::AddLevelByPRefinement))
        .def("AddLevelByPRefinement",
             py::overload_cast<ModelPart&>(&THBSurfaceGeometry3DType::AddLevelByPRefinement),
             py::arg("model_part"))
        .def("AddLevelByPRefinement",
             py::overload_cast<ModelPart&, IndexType>(&THBSurfaceGeometry3DType::AddLevelByPRefinement),
             py::arg("model_part"), py::arg("starting_id"))
        .def("AddRefinementDomain", &THBSurfaceGeometry3DType::AddRefinementDomain,
             py::arg("level"),
             py::arg("omega_min_u"), py::arg("omega_max_u"),
             py::arg("omega_min_v"), py::arg("omega_max_v"))
        .def("NumberOfLevels",      &THBSurfaceGeometry3DType::NumberOfLevels)
        .def("PolynomialDegree",    &THBSurfaceGeometry3DType::PolynomialDegree)
        .def("Levels", [](const THBSurfaceGeometry3DType& self) {
            return self.Levels();   // returns std::vector<THBLevel> by value → Python list
        })
        .def("RefinementDomains", [](const THBSurfaceGeometry3DType& self) {
            return self.RefinementDomains();
        })
        .def("GetActiveFunctions", [](const THBSurfaceGeometry3DType& self, SizeType level) {
            const auto& flags = self.GetActiveFunctions(level);
            return std::vector<bool>(flags.begin(), flags.end());
        }, py::arg("level"))
        .def("NumberOfActiveFunctions", &THBSurfaceGeometry3DType::NumberOfActiveFunctions,
             py::arg("level"))
        .def("EliminateInactiveFunctions", &THBSurfaceGeometry3DType::EliminateInactiveFunctions,
             py::arg("model_part"))
        .def("WeightsByNodeId", &THBSurfaceGeometry3DType::WeightsByNodeId)
        .def("EvaluateShapeFunctions", &THBSurfaceGeometry3DType::EvaluateShapeFunctions,
             py::arg("uv_values"))
        .def("SetLevel0", &THBSurfaceGeometry3DType::SetLevel0,
             py::arg("points"),
             py::arg("degree_u"),
             py::arg("degree_v"),
             py::arg("knots_u"),
             py::arg("knots_v"),
             py::arg("weights") = Vector())
        ;

    // NurbsSurfaceRefinementUtilities: degree elevation helpers
    using NurbsSurface3DType = NurbsSurfaceGeometry<3, NodeContainerType>;
    py::class_<NurbsSurfaceRefinementUtilities>(m, "NurbsSurfaceRefinementUtilities")
        .def_static("DegreeElevationU",
            [](NurbsSurface3DType& rGeometry, SizeType t) {
                PointerVector<NodeType> pts;
                Vector knots, weights;
                NurbsSurfaceRefinementUtilities::DegreeElevationU(rGeometry, t, pts, knots, weights);
                return py::make_tuple(pts, knots, weights);
            },
            py::arg("geometry"), py::arg("times"),
            "Elevate degree in U by `times`. Returns (points, knots_u, weights).")
        .def_static("DegreeElevationV",
            [](NurbsSurface3DType& rGeometry, SizeType t) {
                PointerVector<NodeType> pts;
                Vector knots, weights;
                NurbsSurfaceRefinementUtilities::DegreeElevationV(rGeometry, t, pts, knots, weights);
                return py::make_tuple(pts, knots, weights);
            },
            py::arg("geometry"), py::arg("times"),
            "Elevate degree in V by `times`. Returns (points, knots_v, weights).")
        ;

    // THB-Spline curve geometries (2D and 3D)
    // the level and refinement domain classes of the 2D curve get the suffix 2D, the 3D ones keep the plain name
    const auto add_thb_curve_geometry = [&m](auto TypeTag, const std::string& rSuffix, const std::string& rSubtypeSuffix) {
        using TCurveType = typename decltype(TypeTag)::type;

        py::class_<typename TCurveType::THBLevel>(m, (std::string("THBCurveLevel") + rSubtypeSuffix).c_str())
            .def_readonly("Degree",  &TCurveType::THBLevel::Degree)
            .def_readonly("Knots",   &TCurveType::THBLevel::Knots)
            .def_readonly("Weights", &TCurveType::THBLevel::Weights)
            ;

        py::class_<typename TCurveType::THBRefinementDomain>(m, (std::string("THBCurveRefinementDomain") + rSubtypeSuffix).c_str())
            .def_readonly("Level", &TCurveType::THBRefinementDomain::Level)
            .def_readonly("MinT",  &TCurveType::THBRefinementDomain::MinT)
            .def_readonly("MaxT",  &TCurveType::THBRefinementDomain::MaxT)
            ;

        py::class_<TCurveType, typename TCurveType::Pointer, GeometryType>(m, (std::string("THBCurveGeometry") + rSuffix).c_str())
            .def(py::init<const PointsArrayType&, const SizeType, const Vector&>())
            .def(py::init<const PointsArrayType&, const SizeType, const Vector&, const Vector&>())
            .def("AddLevelByHRefinement",
                 py::overload_cast<const Vector&, const Vector&>(&TCurveType::AddLevelByHRefinement),
                 py::arg("knots"), py::arg("weights") = Vector())
            .def("AddLevelByHRefinement",
                 py::overload_cast<const Vector&, ModelPart&, const Vector&>(&TCurveType::AddLevelByHRefinement),
                 py::arg("knots"), py::arg("model_part"), py::arg("weights") = Vector())
            .def("AddLevelByHRefinement",
                 py::overload_cast<const SizeType>(&TCurveType::AddLevelByHRefinement),
                 py::arg("n_levels"))
            .def("AddLevelByHRefinement",
                 py::overload_cast<const SizeType, ModelPart&>(&TCurveType::AddLevelByHRefinement),
                 py::arg("n_levels"), py::arg("model_part"))
            .def("AddLevelByDegreeElevation",
                 py::overload_cast<>(&TCurveType::AddLevelByDegreeElevation))
            .def("AddLevelByDegreeElevation",
                 py::overload_cast<ModelPart&>(&TCurveType::AddLevelByDegreeElevation),
                 py::arg("model_part"))
            .def("AddLevelByDegreeElevation",
                 py::overload_cast<ModelPart&, IndexType>(&TCurveType::AddLevelByDegreeElevation),
                 py::arg("model_part"), py::arg("starting_id"))
            .def("AddLevelByKRefinement",
                 py::overload_cast<>(&TCurveType::AddLevelByKRefinement))
            .def("AddLevelByKRefinement",
                 py::overload_cast<ModelPart&>(&TCurveType::AddLevelByKRefinement),
                 py::arg("model_part"))
            .def("AddLevelByKRefinement",
                 py::overload_cast<ModelPart&, IndexType>(&TCurveType::AddLevelByKRefinement),
                 py::arg("model_part"), py::arg("starting_id"))
            .def("AddRefinementDomain", &TCurveType::AddRefinementDomain,
                 py::arg("level"), py::arg("min_t"), py::arg("max_t"))
            .def("NumberOfLevels",      &TCurveType::NumberOfLevels)
            .def("PolynomialDegree",    &TCurveType::PolynomialDegree)
            .def("Levels", [](const TCurveType& self) {
                return self.Levels();
            })
            .def("RefinementDomains", [](const TCurveType& self) {
                return self.RefinementDomains();
            })
            .def("GetActiveFunctions", [](const TCurveType& self, SizeType level) {
                const auto& flags = self.GetActiveFunctions(level);
                return std::vector<bool>(flags.begin(), flags.end());
            }, py::arg("level"))
            .def("NumberOfActiveFunctions", &TCurveType::NumberOfActiveFunctions,
                 py::arg("level"))
            .def("IsTruncated", [](const TCurveType& self, SizeType level, SizeType flat_index) {
                return !self.GetTruncationData(level, flat_index).empty();
            }, py::arg("level"), py::arg("flat_index"))
            .def("EliminateInactiveFunctions", &TCurveType::EliminateInactiveFunctions,
                 py::arg("model_part"))
            .def("GetDefaultIntegrationInfo", &TCurveType::GetDefaultIntegrationInfo)
            .def("EvaluateShapeFunctions", &TCurveType::EvaluateShapeFunctions,
                 py::arg("t_values"))
            ;
    };
    add_thb_curve_geometry(THBCurveTypeTag<THBCurveGeometry<3, NodeContainerType>>{}, "3D", "");
    add_thb_curve_geometry(THBCurveTypeTag<THBCurveGeometry<2, NodeContainerType>>{}, "2D", "2D");

}

}  // namespace Kratos::Python.
