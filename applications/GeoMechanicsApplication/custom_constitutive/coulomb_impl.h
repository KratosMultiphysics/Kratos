// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//
//  Main authors:    Mohamed Nabi
//                   Wijtze Pieter Kikstra
//                   Anne van de Graaf
//

#pragma once

#include <optional>
#include <utility>

#include "coulomb_yield_surface.h"
#include "custom_constitutive/principal_stresses.hpp"
#include "geo_mechanics_application_constants.h"
#include "tension_cutoff.h"

namespace Kratos
{

class Properties;
class Serializer;

namespace Geo
{
class SigmaTau;
} // namespace Geo

class CoulombImpl
{
public:
    CoulombImpl() = default;
    explicit CoulombImpl(const Properties& rMaterialProperties);

    std::unique_ptr<CoulombImpl> Clone() const;

    [[nodiscard]] bool IsAdmissibleStressState(const Geo::SigmaTau& rTrialTraction);
    [[nodiscard]] bool IsAdmissibleStressState(const Geo::PrincipalStresses& rTrialPrincipalStresses);

    [[nodiscard]] Geo::SigmaTau DoReturnMapping(const Geo::SigmaTau& rTrialTraction,
                                                const Matrix& rElasticConstitutiveTensor);
    [[nodiscard]] Geo::PrincipalStresses DoReturnMapping(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                         const Matrix& rElasticConstitutiveTensor,
                                                         Geo::PrincipalStresses::AveragingType AveragingType);

    void                           SaveKappaOfCoulombYieldSurface();
    void                           RestoreKappaOfCoulombYieldSurface();
    void                           SwapKappaOfCoulombYieldSurface();
    [[nodiscard]] PlasticityStatus GetPlasticityStatus() const;

private:
    CoulombYieldSurface          mCoulombYieldSurface;
    std::optional<TensionCutoff> mTensionCutOff;
    double                       mSavedKappaOfCoulombYieldSurface{0.0};
    double                       mAbsoluteYieldFunctionValueTolerance{1.0e-8};
    std::size_t                  mMaxNumberOfPlasticIterations{100};
    PlasticityStatus             mPlasticityStatus{PlasticityStatus::ELASTIC};

    [[nodiscard]] std::pair<Geo::SigmaTau, double> ProjectInterfaceTraction(
        const Geo::SigmaTau& rTrialTraction, const Matrix& rElasticMatrix);
    [[nodiscard]] double InterfaceShearStrength(double NormalTraction) const;
    [[nodiscard]] Geo::SigmaTau CalculateCornerPoint() const;
    [[nodiscard]] bool IsStressAtTensionApexReturnZone(const Geo::SigmaTau& rTrialTraction) const;
    [[nodiscard]] bool IsStressAtTensionCutoffReturnZone(const Geo::SigmaTau& rTrialTraction) const;
    [[nodiscard]] bool IsStressAtCornerReturnZone(const Geo::SigmaTau& rTrialTraction,
                                                  Geo::PrincipalStresses::AveragingType AveragingType) const;

    [[nodiscard]] Geo::PrincipalStresses ReturnStressAtTensionApexReturnZone(const Geo::PrincipalStresses& rTrialPrincipalStresses) const;
    [[nodiscard]] Geo::PrincipalStresses ReturnStressAtTensionCutoffReturnZone(
        const Geo::PrincipalStresses& rTrialPrincipalStresses,
        const Matrix&                 rElasticConstitutiveTensor,
        Geo::PrincipalStresses::AveragingType) const;
    [[nodiscard]] Geo::PrincipalStresses ReturnStressAtRegularFailureZone(
        const Geo::PrincipalStresses&         rTrialPrincipalStresses,
        const Matrix&                         rElasticConstitutiveTensor,
        Geo::PrincipalStresses::AveragingType AveragingType) const;
    [[nodiscard]] Geo::PrincipalStresses ReturnStressAtCornerPoint(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                                   const Matrix& rElasticConstitutiveTensor,
                                                                   Geo::PrincipalStresses::AveragingType AveragingType) const;

    friend Serializer;
    void save(Serializer& rSerializer) const;
    void load(Serializer& rSerializer);
};

} // namespace Kratos
