// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Mohamed Nabi
//                   Wijtze Pieter Kikstra
//                   Anne van de Graaf
//

#include "custom_constitutive/coulomb_yield_surface.h"
#include "custom_constitutive/p_q_theta.hpp"
#include "custom_constitutive/sigma_tau.hpp"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "custom_utilities/function_object_utilities.h"
#include "custom_utilities/stress_strain_utilities.h"
#include "custom_utilities/string_utilities.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/serializer.h"

namespace
{

using namespace Kratos;

std::string GetCoulombHardeningTypeFrom(const Properties& rMaterialProperties)
{
    return GeoStringUtilities::ToLower(rMaterialProperties[GEO_COULOMB_HARDENING_TYPE]);
}

Geo::KappaDependentFunction MakeFrictionAngleCalculator(const Properties& rMaterialProperties)
{
    const auto hardening_type = GetCoulombHardeningTypeFrom(rMaterialProperties);
    if (hardening_type == "none") {
        return FunctionObjectUtilities::MakeConstantFunction(
            GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInRadians(rMaterialProperties));
    }

    if (hardening_type == "linear") {
        return FunctionObjectUtilities::MakeLinearFunction(
            GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInRadians(rMaterialProperties),
            rMaterialProperties[GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS][0]);
    }

    if (hardening_type == "exponential") {
        auto&      coefficients = rMaterialProperties[GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS];
        const auto converted_coefficients =
            UblasUtilities::CreateVector({MathUtils<>::DegreesToRadians(coefficients(0)), coefficients(1)});
        return FunctionObjectUtilities::MakeExponentialFunction(
            GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInRadians(rMaterialProperties),
            converted_coefficients);
    }

    KRATOS_ERROR << "Cannot create a kappa-dependent function for the friction angle of material "
                 << rMaterialProperties.Id() << ": unknown hardening type '" << hardening_type << "'\n";
}

Geo::KappaDependentFunction MakeCohesionCalculator(const Properties& rMaterialProperties)
{
    const auto hardening_type = GetCoulombHardeningTypeFrom(rMaterialProperties);
    if (hardening_type == "none") {
        return FunctionObjectUtilities::MakeConstantFunction(
            GeoMechanicsConstitutiveLawUtilities::GetCohesion(rMaterialProperties));
    }

    if (hardening_type == "linear") {
        return FunctionObjectUtilities::MakeLinearFunction(
            GeoMechanicsConstitutiveLawUtilities::GetCohesion(rMaterialProperties),
            rMaterialProperties[GEO_COHESION_FUNCTION_COEFFICIENTS][0]);
    }

    if (hardening_type == "exponential") {
        return FunctionObjectUtilities::MakeExponentialFunction(
            GeoMechanicsConstitutiveLawUtilities::GetCohesion(rMaterialProperties),
            rMaterialProperties[GEO_COHESION_FUNCTION_COEFFICIENTS]);
    }

    KRATOS_ERROR << "Cannot create a kappa-dependent function for the cohesion of material "
                 << rMaterialProperties.Id() << ": unknown hardening type '" << hardening_type << "'\n";
}

Geo::KappaDependentFunction MakeDilatancyAngleCalculator(const Properties& rMaterialProperties)
{
    const auto hardening_type = GetCoulombHardeningTypeFrom(rMaterialProperties);
    if (hardening_type == "none") {
        return FunctionObjectUtilities::MakeConstantFunction(
            MathUtils<>::DegreesToRadians(rMaterialProperties[GEO_DILATANCY_ANGLE]));
    }

    if (hardening_type == "linear") {
        return FunctionObjectUtilities::MakeLinearFunction(
            MathUtils<>::DegreesToRadians(rMaterialProperties[GEO_DILATANCY_ANGLE]),
            rMaterialProperties[GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS][0]);
    }

    if (hardening_type == "exponential") {
        auto&      coefficients = rMaterialProperties[GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS];
        const auto converted_coefficients =
            UblasUtilities::CreateVector({MathUtils<>::DegreesToRadians(coefficients(0)), coefficients(1)});
        return FunctionObjectUtilities::MakeExponentialFunction(
            MathUtils<>::DegreesToRadians(rMaterialProperties[GEO_DILATANCY_ANGLE]), converted_coefficients);
    }

    KRATOS_ERROR << "Cannot create a kappa-dependent function for the dilatancy angle of material "
                 << rMaterialProperties.Id() << ": unknown hardening type '" << hardening_type << "'\n";
}

} // namespace

namespace Kratos
{

CoulombYieldSurface::CoulombYieldSurface()
{
    mMaterialProperties.SetValue(GEO_COULOMB_HARDENING_TYPE, "None");
    mMaterialProperties.SetValue(GEO_FRICTION_ANGLE, 0.0);
    mMaterialProperties.SetValue(GEO_COHESION, 0.0);
    mMaterialProperties.SetValue(GEO_DILATANCY_ANGLE, 0.0);

    InitializeKappaDependentFunctions();
}

CoulombYieldSurface::CoulombYieldSurface(const Properties& rMaterialProperties)
    : mMaterialProperties{rMaterialProperties}
{
    // For backward compatibility, if no hardening type is given, we assume no hardening at all
    if (!mMaterialProperties.Has(GEO_COULOMB_HARDENING_TYPE)) {
        mMaterialProperties.SetValue(GEO_COULOMB_HARDENING_TYPE, "None");
    }

    CheckMaterialProperties();
    InitializeKappaDependentFunctions();
}

double CoulombYieldSurface::GetFrictionAngleInRadians() const
{
    return mFrictionAngleCalculator(mKappa);
}

double CoulombYieldSurface::GetCohesion() const { return mCohesionCalculator(mKappa); }

double CoulombYieldSurface::GetDilatancyAngleInRadians() const
{
    return mDilatancyAngleCalculator(mKappa);
}

double CoulombYieldSurface::GetKappa() const { return mKappa; }

void CoulombYieldSurface::SetKappa(double kappa)
{
    KRATOS_ERROR_IF(kappa < 0.0) << "Kappa must be non-negative, but got " << kappa << std::endl;
    mKappa = kappa;
}

double CoulombYieldSurface::YieldFunctionValue(const Geo::SigmaTau& rSigmaTau) const
{
    return rSigmaTau.Tau() + rSigmaTau.Sigma() * std::sin(GetFrictionAngleInRadians()) -
           GetCohesion() * std::cos(GetFrictionAngleInRadians());
}

double CoulombYieldSurface::YieldFunctionValue(const Geo::PrincipalStresses& rPrincipalStresses) const
{
    return YieldFunctionValue(StressStrainUtilities::TransformPrincipalStressesToSigmaTau(rPrincipalStresses));
}

double CoulombYieldSurface::YieldFunctionValue(const Geo::PQTheta& rPQTheta) const
{
    return YieldFunctionValue(StressStrainUtilities::TransformPQThetaToPrincipalStresses(rPQTheta));
}

Vector CoulombYieldSurface::DerivativeOfFlowFunction(const Geo::SigmaTau&,
                                                     Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto sin_psi = std::sin(GetDilatancyAngleInRadians());
    switch (AveragingType) {
        using enum Geo::PrincipalStresses::AveragingType;
    case LOWEST_PRINCIPAL_STRESSES:
        return UblasUtilities::CreateVector({-(1.0 - 3.0 * sin_psi) / 4.0, (3.0 - sin_psi) / 4.0});
    case NO_AVERAGING:
        return UblasUtilities::CreateVector({sin_psi, 1.0});
    case HIGHEST_PRINCIPAL_STRESSES:
        return UblasUtilities::CreateVector({(1.0 + 3.0 * sin_psi) / 4.0, (3.0 + sin_psi) / 4.0});
    default:
        KRATOS_ERROR << "Unsupported Averaging Type: " << static_cast<std::size_t>(AveragingType) << "\n";
    }
}

Vector CoulombYieldSurface::DerivativeOfFlowFunction(const Geo::PrincipalStresses&,
                                                     Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto sin_psi = std::sin(GetDilatancyAngleInRadians());
    switch (AveragingType) {
        using enum Geo::PrincipalStresses::AveragingType;
    case LOWEST_PRINCIPAL_STRESSES:
        return UblasUtilities::CreateVector(
            {(1.0 + sin_psi) / 4.0, (1.0 + sin_psi) / 4.0, (-1.0 + sin_psi) / 2.0});
    case NO_AVERAGING:
        return UblasUtilities::CreateVector({(1.0 + sin_psi) / 2.0, 0.0, (-1.0 + sin_psi) / 2.0});
    case HIGHEST_PRINCIPAL_STRESSES:
        return UblasUtilities::CreateVector(
            {(1.0 + sin_psi) / 2.0, (-1.0 + sin_psi) / 4.0, (-1.0 + sin_psi) / 4.0});
    default:
        KRATOS_ERROR << "Unsupported Averaging Type: " << static_cast<std::size_t>(AveragingType) << "\n";
    }
}

Geo::SigmaTau CoulombYieldSurface::CalculateApex() const
{
    return Geo::SigmaTau{GetCohesion() / std::tan(GetFrictionAngleInRadians()), 0.0};
}

void CoulombYieldSurface::InitializeKappaDependentFunctions()
{
    mFrictionAngleCalculator  = MakeFrictionAngleCalculator(mMaterialProperties);
    mCohesionCalculator       = MakeCohesionCalculator(mMaterialProperties);
    mDilatancyAngleCalculator = MakeDilatancyAngleCalculator(mMaterialProperties);
}

double CoulombYieldSurface::CalculatePlasticMultiplier(const Geo::SigmaTau& rTrialSigmaTau,
                                                       const Vector& rDerivativeOfFlowFunction,
                                                       const Matrix& rElasticMatrix) const
{
    const auto sin_phi           = std::sin(GetFrictionAngleInRadians());
    const auto stress_correction = Vector{prod(rElasticMatrix, rDerivativeOfFlowFunction)};
    return -YieldFunctionValue(rTrialSigmaTau) / (stress_correction[0] * sin_phi + stress_correction[1]);
}

double CoulombYieldSurface::CalculatePlasticMultiplier(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                       const Vector& rDerivativeOfFlowFunction,
                                                       const Matrix& rElasticMatrix) const
{
    const auto sin_phi           = std::sin(GetFrictionAngleInRadians());
    const auto elastic_matrix    = subrange(rElasticMatrix, 0, 3, 0, 3);
    const auto stress_correction = Vector{prod(elastic_matrix, rDerivativeOfFlowFunction)};
    const auto c1                = (stress_correction[0] - stress_correction[2]) / 2.0;
    const auto c2                = (stress_correction[0] + stress_correction[2]) * sin_phi / 2.0;
    return -YieldFunctionValue(rTrialPrincipalStresses) / (c1 + c2);
}

double CoulombYieldSurface::CalculateEquivalentPlasticStrainIncrement(const Geo::SigmaTau& rTrialSigmaTau,
                                                                      const Matrix& rElasticMatrix,
                                                                      Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto derivative_of_G_to_sigma = DerivativeOfFlowFunction(rTrialSigmaTau, AveragingType);
    const auto principal_strain_vector  = UblasUtilities::CreateVector(
        {(derivative_of_G_to_sigma[0] + derivative_of_G_to_sigma[1]) / 2.0, 0.0,
          (derivative_of_G_to_sigma[0] - derivative_of_G_to_sigma[1]) / 2.0});
    const auto mean = std::accumulate(principal_strain_vector.begin(), principal_strain_vector.end(), 0.0) /
                      static_cast<double>(principal_strain_vector.size());
    auto deviatoric_strain_vector = Vector{3};
    std::ranges::transform(principal_strain_vector, deviatoric_strain_vector.begin(),
                           [mean](auto sigma) { return sigma - mean; });
    return -std::sqrt(2.0 / 3.0) * MathUtils<>::Norm(deviatoric_strain_vector) *
           CalculatePlasticMultiplier(
               rTrialSigmaTau, DerivativeOfFlowFunction(rTrialSigmaTau, AveragingType), rElasticMatrix);
}

double CoulombYieldSurface::CalculateEquivalentPlasticStrainIncrement(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                                      const Matrix& rElasticMatrix,
                                                                      Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto derivative_of_G_to_sigma = DerivativeOfFlowFunction(rTrialPrincipalStresses, AveragingType);
    const auto volumetric_strain =
        std::accumulate(derivative_of_G_to_sigma.begin(), derivative_of_G_to_sigma.end(), 0.0) /
        static_cast<double>(derivative_of_G_to_sigma.size());
    auto deviatoric_principle_stress_vector = Vector{3};
    std::ranges::transform(derivative_of_G_to_sigma, deviatoric_principle_stress_vector.begin(),
                           [volumetric_strain](auto strain) { return strain - volumetric_strain; });
    return -std::sqrt(2.0 / 3.0) * MathUtils<>::Norm(deviatoric_principle_stress_vector) *
           CalculatePlasticMultiplier(rTrialPrincipalStresses, derivative_of_G_to_sigma, rElasticMatrix);
}

void CoulombYieldSurface::CheckMaterialProperties() const
{
    const CheckProperties check_properties(mMaterialProperties, "property", CheckProperties::Bounds::AllInclusive);
    check_properties.Check(GEO_COHESION);
    check_properties.Check(GEO_FRICTION_ANGLE);
    check_properties.Check(GEO_DILATANCY_ANGLE, mMaterialProperties[GEO_FRICTION_ANGLE]);

    if (GetCoulombHardeningTypeFrom(mMaterialProperties) != "none") {
        CheckHardeningTypeAndCoefficients(GEO_COHESION_FUNCTION_COEFFICIENTS, check_properties);
        CheckHardeningTypeAndCoefficients(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, check_properties);
        CheckHardeningTypeAndCoefficients(GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS, check_properties);
    }
}

void CoulombYieldSurface::CheckHardeningTypeAndCoefficients(const Variable<Vector>& rCoefficientsVariable,
                                                            const CheckProperties& rChecker) const
{
    rChecker.CheckAvailability(rCoefficientsVariable);

    const auto hardening_type = GetCoulombHardeningTypeFrom(mMaterialProperties);
    const auto expected_size  = [&]() -> std::size_t {
        if (hardening_type == "linear") return 1;
        if (hardening_type == "exponential") return 2;
        KRATOS_ERROR << "Unknown Coulomb hardening type '" << hardening_type << "' for material "
                     << mMaterialProperties.Id() << ".";
        return 0; // This line will never be reached, but it silences compiler warnings about missing return statements.
    }();

    const auto& coefficients = mMaterialProperties[rCoefficientsVariable];
    KRATOS_ERROR_IF(coefficients.size() != expected_size)
        << rCoefficientsVariable.Name() << " must contain exactly " << expected_size
        << " coefficient(s) for Coulomb hardening type '" << hardening_type
        << "'. Actual size: " << coefficients.size() << " (material " << mMaterialProperties.Id() << ").";
    for (auto i = std::size_t{0}; i < coefficients.size(); ++i) {
        KRATOS_ERROR_IF(coefficients[i] < 0.0)
            << "Entry " << i + 1 << " in " << rCoefficientsVariable.Name()
            << " out of range. Actual value: " << coefficients[i] << " (material "
            << mMaterialProperties.Id() << ").";
    }
}

void CoulombYieldSurface::save(Serializer& rSerializer) const
{
    rSerializer.save("Kappa", mKappa);
    rSerializer.save("MaterialProperties", mMaterialProperties);

    // Members `mFrictionAngleCalculator`, `mCohesionCalculator`, and `mDilatancyAngleCalculator`
    // will be reconstructed using data from `mMaterialProperties`. No additional serialization is
    // needed.
}

void CoulombYieldSurface::load(Serializer& rSerializer)
{
    rSerializer.load("Kappa", mKappa);
    rSerializer.load("MaterialProperties", mMaterialProperties);

    InitializeKappaDependentFunctions();
}

} // Namespace Kratos
