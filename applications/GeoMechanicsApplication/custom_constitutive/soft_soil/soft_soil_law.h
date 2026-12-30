// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt

#pragma once

#include "includes/constitutive_law.h"
#include "soft_soil_integrator.h"

namespace Kratos
{

class KRATOS_API(GEO_MECHANICS_APPLICATION) SoftSoilLaw final : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(SoftSoilLaw);
    enum class Dimension { PlaneStrain, Axisymmetric, ThreeD };
    using Model = Geo::SoftSoil::Model;

    SoftSoilLaw() = default;
    SoftSoilLaw(Model Type, Dimension Space);
    [[nodiscard]] ConstitutiveLaw::Pointer Clone() const override;
    [[nodiscard]] std::string              Info() const override;
    SizeType                               WorkingSpaceDimension() override;
    [[nodiscard]] SizeType                 GetStrainSize() const override;

    bool IsIncremental() override { return true; }

    bool RequiresInitializeMaterialResponse() override { return true; }

    bool RequiresFinalizeMaterialResponse() override { return true; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    void GetLawFeatures(Features& rFeatures) override;
    int Check(const Properties& rProperties, const GeometryType& rGeometry, const ProcessInfo& rInfo) const override;
    void ResetMaterial(const Properties&, const GeometryType&, const Vector&) override;
    void InitializeMaterialResponseCauchy(Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;

    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;
    using ConstitutiveLaw::SetValue;
    bool    Has(const Variable<Vector>& rVariable) override;
    bool    Has(const Variable<double>& rVariable) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    void SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rInfo) override;

private:
    Model     mModel     = Model::RateIndependent;
    Dimension mDimension = Dimension::PlaneStrain;
    Vector    mStress;
    Vector    mStrain;
    Vector    mState; // Generalized pressure, accumulated cap/creep volume, elapsed time (SSC only)

    void Update(Parameters& rValues, bool Commit);
    friend Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
