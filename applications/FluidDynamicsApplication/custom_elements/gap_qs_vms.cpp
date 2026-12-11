// BSD License, Kratos default license: kratos/license.txt

#include "custom_elements/fluid_element.h"
#include "custom_elements/data_containers/qs_vms/gap_qs_vms_data.h"

namespace Kratos {

template<>
void FluidElement<GapQSVMSData>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (mpConstitutiveLaw == nullptr) {
        const auto& r_properties = this->GetProperties();
        KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW))
            << "In initialization of Element " << this->Info()
            << ": No CONSTITUTIVE_LAW defined for property " << r_properties.Id() << "." << std::endl;
        mpConstitutiveLaw = r_properties[CONSTITUTIVE_LAW]->Clone();
        const auto& r_geometry = this->GetGeometry();
        const auto& r_shapes = r_geometry.ShapeFunctionsValues(GeometryData::IntegrationMethod::GI_GAUSS_1);
        if (this->Has(GAP_BASIS_REGULARIZATION_SETTINGS)) {
            const auto& r_settings = this->GetValue(GAP_BASIS_REGULARIZATION_SETTINGS);
            KRATOS_ERROR_IF(r_settings.size() != 4) << "Invalid gap basis settings." << std::endl;
            if (r_settings[2] == 1.0) {
                const double s = r_shapes(0, 1) + r_shapes(0, 2);
                const double t = r_shapes(0, 2) + r_shapes(0, 3);
                const auto mapped = GapQ1BasisRegularization::Evaluate(
                    {{r_geometry[0].X(), r_geometry[0].Y()}}, {{r_geometry[2].X(), r_geometry[2].Y()}},
                    {{r_geometry[0].X() + s * (r_geometry[2].X()-r_geometry[0].X()),
                      r_geometry[0].Y() + t * (r_geometry[2].Y()-r_geometry[0].Y())}},
                    true, r_settings[0], r_settings[1]);
                Vector shape_values(4);
                for (std::size_t i = 0; i < 4; ++i) shape_values[i] = mapped.values[i];
                mpConstitutiveLaw->InitializeMaterial(r_properties, r_geometry, shape_values);
                return;
            }
        }
        mpConstitutiveLaw->InitializeMaterial(r_properties, r_geometry, row(r_shapes, 0));
    }

    KRATOS_CATCH("")
}

} // namespace Kratos
