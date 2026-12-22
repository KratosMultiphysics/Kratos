// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Riccardo Rossi
//


// System includes

// External includes

// Project includes
#include "custom_python/add_custom_constitutive_laws_to_python.h"

// Elastic laws
#include "custom_constitutive/truss_constitutive_law.h"
#include "custom_constitutive/beam_constitutive_law.h"
#include "custom_constitutive/elastic_isotropic_3d.h"
#include "custom_constitutive/flexible_elastic_isotropic_3d.h"
#include "custom_constitutive/axisym_elastic_isotropic.h"
#include "custom_constitutive/linear_plane_stress.h"
#include "custom_constitutive/linear_plane_strain.h"
#include "custom_constitutive/user_provided_linear_elastic_law.h"
#include "custom_constitutive/timoshenko_beam_elastic_constitutive_law.h"
#include "custom_constitutive/timoshenko_plane_strain_beam_elastic_constitutive_law.h"
#include "custom_constitutive/reissner_mindlin_shell_elastic_constitutive_law.h"
#include "custom_constitutive/thermal_truss_constitutive_law.h"
#include "custom_constitutive/linear_nodal_spring_constitutive_law.h"


namespace Kratos::Python {

void  AddCustomConstitutiveLawsToPython(pybind11::module& m)
{
    namespace py = pybind11;

    py::class_< TrussConstitutiveLaw, typename TrussConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "TrussConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< BeamConstitutiveLaw, typename BeamConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "BeamConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< LinearPlaneStress, typename LinearPlaneStress::Pointer, ConstitutiveLaw >
    (m, "LinearElasticPlaneStress2DLaw").def(py::init<>() )
    ;

    py::class_< LinearPlaneStrain, typename LinearPlaneStrain::Pointer, ConstitutiveLaw >
    (m, "LinearElasticPlaneStrain2DLaw").def(py::init<>() )
    ;

    py::class_< ElasticIsotropic3D, typename ElasticIsotropic3D::Pointer, ConstitutiveLaw >
    (m, "LinearElastic3DLaw").def(py::init<>() )
    ;

    py::class_< FlexibleElasticIsotropic3D, typename FlexibleElasticIsotropic3D::Pointer, ConstitutiveLaw >
    (m, "FlexibleLinearElastic3DLaw").def(py::init<>() )
    ;

    py::class_< AxisymElasticIsotropic, typename AxisymElasticIsotropic::Pointer, ConstitutiveLaw >
    (m, "LinearElasticAxisym2DLaw").def(py::init<>() )
    ;

    py::class_< UserProvidedLinearElasticLaw<2>, typename UserProvidedLinearElasticLaw<2>::Pointer, ConstitutiveLaw >
    (m, "UserProvidedLinearElastic2DLaw").def(py::init<>() )
    ;

    py::class_< UserProvidedLinearElasticLaw<3>, typename UserProvidedLinearElasticLaw<3>::Pointer, ConstitutiveLaw >
    (m, "UserProvidedLinearElastic3DLaw").def(py::init<>() )
    ;

    py::class_< TimoshenkoBeamElasticConstitutiveLaw, typename TimoshenkoBeamElasticConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "TimoshenkoBeamElasticConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< TimoshenkoBeamPlaneStrainElasticConstitutiveLaw, typename TimoshenkoBeamPlaneStrainElasticConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "TimoshenkoBeamPlaneStrainElasticConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< ReissnerMindlinShellElasticConstitutiveLaw, typename ReissnerMindlinShellElasticConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "ReissnerMindlinShellElasticConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< ThermalTrussConstitutiveLaw, typename ThermalTrussConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "ThermalTrussConstitutiveLaw").def(py::init<>() )
    ;

    py::class_< LinearNodalSpringConstitutiveLaw, typename LinearNodalSpringConstitutiveLaw::Pointer, ConstitutiveLaw >
    (m, "LinearNodalSpringConstitutiveLaw").def(py::init<>() )
    ;
}

}  // namespace Kratos::Python.
