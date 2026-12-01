/*
//  KRATOS  _____________
//         /  _/ ____/   |
//         / // / __/ /| |
//       _/ // /_/ / ___ |
//      /___/\____/_/  |_| Application
//
//  Main authors:   Thomas Oberbichler
*/

// System includes

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "includes/define.h"
#include "custom_python/add_custom_utilities_to_python.h"

#include "iga_application_variables.h"

#include "spaces/ublas_space.h"
#include "includes/model_part.h"
#include "geometries/nurbs_curve_geometry.h"
#include "custom_utilities/timoshenko_beam_rotation_state_utility.h"
#include "custom_utilities/timoshenko_beam_grouped_geometry_utility.h"
#include "custom_utilities/director_utilities.h"
#include "custom_utilities/iga_flags.h"
#include "custom_utilities/compute_interface_traction_shell_3p.h"


namespace Kratos {
namespace Python {

void AddCustomUtilitiesToPython(
    pybind11::module& m)
{
    // Fresh geometry/projection construction and read-only history inspection.
    pybind11::class_<TimoshenkoBeamGroupedGeometryUtility>(m, "TimoshenkoBeamGroupedGeometryUtility")
        .def_static("Create", &TimoshenkoBeamGroupedGeometryUtility::Create,
            "Build P=I geometry from original points of one region before initialization.")
        .def_static("CreateFromElementIds",
            [](const ModelPart& rModelPart, const pybind11::list& rElementIds) {
                Geometry<Node>::GeometriesArrayType geometries;
                for (const auto item : rElementIds) {
                    const auto id = pybind11::cast<ModelPart::IndexType>(item);
                    geometries.push_back(rModelPart.pGetElement(id)->pGetGeometry());
                }
                return TimoshenkoBeamGroupedGeometryUtility::Create(geometries);
            },
            "Build grouped geometry from source element IDs using C++-owned geometry pointers.")
        .def_static("ConfigureProjection", [](Element& rElement, const Matrix& rBasis) {
            auto* p_beam = dynamic_cast<IsogeometricTimoshenkoBeamElement*>(&rElement);
            KRATOS_ERROR_IF(p_beam == nullptr) << "Expected the registered Timoshenko beam.";
            p_beam->SetProjectionBasis(rBasis);
        })
        .def_static("CheckProjectionModelPart", [](const ModelPart& rPart) {
            KRATOS_ERROR_IF(rPart.IsSubModelPart() || rPart.NumberOfSubModelParts() != 0)
                << "Construct projection regions in a fresh root ModelPart before creating submodelparts.";
        })
        .def_static("CheckProjectionSource", [](const Element& rElement, const Geometry<Node>& rCurve) {
            KRATOS_ERROR_IF((dynamic_cast<const NurbsCurveGeometry<3, PointerVector<Node>>*>(&rCurve) == nullptr))
                << "Projection regions require one spatial NURBS curve patch.";
            const auto* p_beam = dynamic_cast<const IsogeometricTimoshenkoBeamElement*>(&rElement);
            KRATOS_ERROR_IF(p_beam == nullptr) << "Projection source must be the registered beam.";
            p_beam->CheckProjectionSetupAllowed();
            KRATOS_ERROR_IF(rElement.Has(TIMOSHENKO_PROJECTION_BASIS) ||
                rElement.GetGeometry().IntegrationPointsNumber() != 1)
                << "Use original uninitialized pointwise source elements.";
            for (const auto& node : rElement.GetGeometry()) {
                bool found = false;
                for (const auto& curve_node : rCurve)
                    if (&node == &curve_node) { found = true; break; }
                KRATOS_ERROR_IF_NOT(found) << "Source node does not belong to the supplied curve patch.";
            }
        })
        .def_static("SameProperties", [](const Element& a, const Element& b) {
            return a.pGetProperties().get() == b.pGetProperties().get();
        })
        .def_static("SourceProperties", [](const Element& rElement) { return rElement.pGetProperties(); })
        .def_static("Inspect", [](const Geometry<Node>& rGeometry) {
            pybind11::dict result;
            pybind11::list ids, gradients;
            for (const auto& r_node : rGeometry) ids.append(r_node.Id());
            Matrix points(rGeometry.IntegrationPointsNumber(), 4);
            for (std::size_t q = 0; q < rGeometry.IntegrationPointsNumber(); ++q) {
                for (std::size_t a = 0; a < 3; ++a) points(q, a) = rGeometry.IntegrationPoints()[q][a];
                points(q, 3) = rGeometry.IntegrationPoints()[q].Weight();
                gradients.append(Matrix(rGeometry.ShapeFunctionDerivatives(1, q)));
            }
            result["node_ids"] = ids;
            result["integration_points"] = points;
            result["values"] = Matrix(rGeometry.ShapeFunctionsValues());
            result["derivatives"] = gradients;
            return result;
        })
        .def_static("CloneForValidation", [](const Element& rElement, Element::IndexType NewId) {
            return rElement.Clone(NewId, rElement.GetGeometry().Points());
        }, "Clone the element with the given ID and its current geometry nodes.");

    pybind11::class_<TimoshenkoBeamRotationStateUtility>(m, "TimoshenkoBeamRotationStateUtility")
        .def_static("GetCommittedState", &TimoshenkoBeamRotationStateUtility::GetCommittedState,
            "Return a 6x3 accepted-state copy: Lambda in rows 0:3, Lambda_,s in rows 3:6.")
        .def_static("GetWorkingState", &TimoshenkoBeamRotationStateUtility::GetWorkingState,
            "Return a 6x3 working-state copy during an active controlled step.");

    pybind11::class_< DirectorUtilities >(m, "DirectorUtilities")
        .def(pybind11::init<ModelPart&, Parameters>())
        .def("ComputeDirectors",
            &DirectorUtilities::ComputeDirectors)
        ;

    pybind11::class_< IgaFlags > iga_flags = pybind11::class_< IgaFlags >(m, "IgaFlags")
        .def(pybind11::init<>())
        ;

    iga_flags.attr("FIX_DISPLACEMENT_X") = IgaFlags::FIX_DISPLACEMENT_X;
    iga_flags.attr("FIX_DISPLACEMENT_Y") = IgaFlags::FIX_DISPLACEMENT_Y;
    iga_flags.attr("FIX_DISPLACEMENT_Z") = IgaFlags::FIX_DISPLACEMENT_Z;
    iga_flags.attr("FIX_ROTATION_X") = IgaFlags::FIX_ROTATION_X;
    iga_flags.attr("FIX_ROTATION_Y") = IgaFlags::FIX_ROTATION_Y;
    iga_flags.attr("FIX_ROTATION_Z") = IgaFlags::FIX_ROTATION_Z;

    pybind11::class_< ComputeInterfaceTractionShell3pUtility >(m, "ComputeInterfaceTractionShell3pUtility")
        .def_static(
            "ComputeAndSetInterfaceTraction",
            &ComputeInterfaceTractionShell3pUtility::ComputeAndSetInterfaceTraction)
        ;
}

} // namespace Python
} // Namespace Kratos
