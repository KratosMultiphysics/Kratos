// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include "custom_constitutive/constitutive_law_dimension.h"
#include "custom_constitutive/hardening_soil/hardening_soil_integrator.h"
#include "includes/constitutive_law.h"

#include <memory>
#include <optional>

namespace Kratos
{

/// Incremental small-strain law for the effective stress of the soil skeleton.
class KRATOS_API(GEO_MECHANICS_APPLICATION) HardeningSoilLaw : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(HardeningSoilLaw);

    explicit HardeningSoilLaw(std::unique_ptr<ConstitutiveLawDimension> pConstitutiveDimension);

    [[nodiscard]] ConstitutiveLaw::Pointer Clone() const override;
    SizeType                               WorkingSpaceDimension() override;
    [[nodiscard]] SizeType                 GetStrainSize() const override;
    StressMeasure                          GetStressMeasure() override;
    StrainMeasure                          GetStrainMeasure() override;
    bool                                   IsIncremental() override;
    bool                                   RequiresInitializeMaterialResponse() override;
    void                                   GetLawFeatures(Features& rFeatures) override;

    [[nodiscard]] int Check(const Properties&   rMaterialProperties,
                            const GeometryType& rElementGeometry,
                            const ProcessInfo&  rCurrentProcessInfo) const override;
    void              InitializeMaterial(const Properties&   rMaterialProperties,
                                         const GeometryType& rElementGeometry,
                                         const Vector&       rShapeFunctionsValues) override;
    void              InitializeMaterialResponseCauchy(Parameters& rParameters) override;
    void              CalculateMaterialResponseCauchy(Parameters& rParameters) override;
    void              FinalizeMaterialResponseCauchy(Parameters& rParameters) override;

    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;
    using ConstitutiveLaw::SetValue;
    bool    Has(const Variable<Vector>& rVariable) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;
    void    SetValue(const Variable<Vector>& rVectorVariable,
                     const Vector&           rNewValue,
                     const ProcessInfo&      rCurrentProcessInfo) override;

private:
    std::unique_ptr<ConstitutiveLawDimension> mpConstitutiveDimension;
    std::optional<HardeningSoilIntegrator>    mIntegrator;
    HardeningSoilMaterialState                mState;
    Vector                                    mStrainVectorFinalized;
    bool                                      mHasHistory = false;

    void InitializeIntegrator(const Properties& rMaterialProperties);
    [[nodiscard]] const HardeningSoilIntegrator& GetIntegrator(const Properties& rProperties);
    [[nodiscard]] HardeningSoilMaterialState TrialState(Parameters& rParameters, Matrix* pTangent);

    friend Serializer;
    HardeningSoilLaw() = default;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
