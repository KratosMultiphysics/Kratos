// Export fixed Kratos reference elements once. Vulkan needs no Kratos ABI at run time.
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "geometries/register_kratos_components_for_geometry.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_15.h"
#include "includes/kernel.h"
#include "json/json.hpp"
#include <fstream>

namespace
{
using Shape = Kratos::Geometry<Kratos::Node>;
using Json  = nlohmann::json;

// Match the lower-order corner geometries of SmallStrainUPwDiffOrderElement.
// Sample both bases at the same quadrature points.
void export_pressure_rule(Json& rOutput, const std::string& name, const Shape& rShape)
{
    static const std::map<std::string, std::string> pressure_shapes{
        {"Triangle2D6", "Triangle2D3"},           {"Quadrilateral2D8", "Quadrilateral2D4"},
        {"Quadrilateral2D9", "Quadrilateral2D4"}, {"Tetrahedra3D10", "Tetrahedra3D4"},
        {"Hexahedra3D20", "Hexahedra3D8"},        {"Hexahedra3D27", "Hexahedra3D8"}};
    const auto it = pressure_shapes.find(name);
    if (it == pressure_shapes.end()) return;
    const auto& rPressure = Kratos::KratosComponents<Shape>::Get(it->second);
    auto&       out       = rOutput["pressure"];
    out["geometry"]       = it->second;
    for (const auto& rPoint : rShape.IntegrationPoints()) {
        Shape::CoordinatesArrayType coords = rPoint.Coordinates();
        Kratos::Vector              values;
        Kratos::Matrix              gradients;
        rPressure.ShapeFunctionsValues(values, coords);
        rPressure.ShapeFunctionsLocalGradients(gradients, coords);
        out["nodes"] = values.size();
        std::vector<double> row;
        for (std::size_t i = 0; i < values.size(); ++i) {
            row.push_back(values[i]);
            for (std::size_t j = 0; j < rShape.LocalSpaceDimension(); ++j)
                row.push_back(gradients(i, j));
        }
        out["points"].push_back(row);
    }
}

void export_shape(Json& rTypes, const std::string& name, const Shape& rShape)
{
    const auto local = rShape.LocalSpaceDimension();
    auto&      out   = rTypes[name];
    out["dimension"] = rShape.WorkingSpaceDimension();
    out["local"]     = local;
    if (name == "Point2D" || name == "Point3D" || name == "Sphere3D1") {
        out["nodes"]  = 1;
        out["local"]  = 0;
        out["points"] = {{1., 1.}};
        return;
    }
    const auto& points    = rShape.IntegrationPoints();
    const auto& values    = rShape.ShapeFunctionsValues();
    const auto& gradients = rShape.ShapeFunctionsLocalGradients();
    const auto  count     = values.size2();
    export_pressure_rule(out, name, rShape);
    KRATOS_ERROR_IF(points.empty() || count == 0 || points.size() != gradients.size())
        << "No default quadrature for " << name;
    out["nodes"] = count;
    for (std::size_t q = 0; q < points.size(); ++q) {
        std::vector<double> rule{points[q].Weight()};
        for (std::size_t i = 0; i < count; ++i) {
            rule.push_back(values(q, i));
            for (std::size_t j = 0; j < local; ++j)
                rule.push_back(gradients[q](i, j));
        }
        out["points"].push_back(rule);
    }
    Kratos::Matrix coordinates;
    if (name == "Line3D2") {
        coordinates.resize(2, 1, false);
        coordinates(0, 0) = -1.;
        coordinates(1, 0) = 1.;
    } else rShape.PointsLocalCoordinates(coordinates);
    for (std::size_t i = 0; i < count; ++i) {
        std::vector<double> row(local);
        for (std::size_t j = 0; j < local; ++j)
            row[j] = coordinates(i, j);
        out["reference"].push_back(row);
    }
}

template <class T>
void export_extra(Json& rTypes, const std::string& name, int n)
{
    Shape::PointsArrayType nodes;
    for (int i = 0; i < n; ++i)
        nodes.push_back(Kratos::make_intrusive<Kratos::Node>(i + 1, 0., 0., 0.));
    export_shape(rTypes, name, T(nodes));
}
} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) return 2;
    const Kratos::Kernel kernel(false);
    Json                 types;
    for (const auto& [name, geometry] : Kratos::KratosComponents<Shape>::GetComponents()) {
        if (name.find("QuadraturePoint") == 0 || name == "CouplingGeometry") continue;
        export_shape(types, name, *geometry);
    }
    export_extra<Kratos::Line2D4<Kratos::Node>>(types, "Line2D4", 4);
    export_extra<Kratos::Line2D5<Kratos::Node>>(types, "Line2D5", 5);
    export_extra<Kratos::Triangle2D10<Kratos::Node>>(types, "Triangle2D10", 10);
    export_extra<Kratos::Triangle2D15<Kratos::Node>>(types, "Triangle2D15", 15);
    std::ofstream output(argv[1]);
    output << types.dump() << '\n';
    output.close();
    return output && !types.empty() ? 0 : 1;
}
