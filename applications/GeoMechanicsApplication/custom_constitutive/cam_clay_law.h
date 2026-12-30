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

#include "custom_constitutive/cam_clay.h"
#include "includes/constitutive_law.h"

namespace Kratos::Geo
{

/// Native small-strain U-Pw adapter. Trials are pure functions of committed history.
class KRATOS_API(GEO_MECHANICS_APPLICATION) CamClayLaw final : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(CamClayLaw);

    enum class Kinematics { PlaneStrain = 1, Axisymmetric, ThreeDimensional };

    CamClayLaw() = default;
    CamClayLaw(CamClay::Surface YieldSurface, Kinematics Formulation);

    [[nodiscard]] ConstitutiveLaw::Pointer Clone() const override;
    [[nodiscard]] SizeType                 GetStrainSize() const override;
    SizeType                               WorkingSpaceDimension() override;
    void                                   GetLawFeatures(Features& rFeatures) override;

    bool IsIncremental() override { return true; }

    bool RequiresInitializeMaterialResponse() override { return true; }

    bool RequiresFinalizeMaterialResponse() override { return true; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    int Check(const Properties& rProperties, const GeometryType& rGeometry, const ProcessInfo& rProcessInfo) const override;
    void InitializeMaterialResponseCauchy(Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;
    void ResetMaterial(const Properties&, const GeometryType&, const Vector&) override;

    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;
    using ConstitutiveLaw::SetValue;
    bool    Has(const Variable<double>& rVariable) override;
    bool    Has(const Variable<Vector>& rVariable) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;
    void SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rProcessInfo) override;
    [[nodiscard]] std::string Info() const override;

private:
    CamClay::Surface mSurface    = CamClay::Surface::Original;
    Kinematics       mKinematics = Kinematics::PlaneStrain;
    CamClay::State   mCommitted;
    Vector           mFinalizedStrain;

    [[nodiscard]] CamClay::Response Trial(Parameters& rValues) const;
    [[nodiscard]] Vector            Expand(const Vector& rVector) const;

    friend class Kratos::Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos::Geo
