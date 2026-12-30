// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt

#include "soft_soil_integrator.h"
#include "includes/exception.h"
#include <Eigen/Eigenvalues>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace Kratos::Geo::SoftSoil
{
namespace
{
using Tensor          = Eigen::Matrix3d;
using Pair            = Eigen::Vector2d;
using Principal       = Eigen::Vector3d;
const Tensor identity = Tensor::Identity();

// Both stress and strain change sign at the Kratos boundary. Only strain has engineering shear.
constexpr std::array<int, 6> rows{0, 1, 2, 0, 1, 2};
constexpr std::array<int, 6> cols{0, 1, 2, 1, 2, 0};

Tensor to_tensor(const Vector& rVector, bool IsStrain)
{
    Tensor result = Tensor::Zero();
    for (std::size_t i = 0; i < rVector.size(); ++i) {
        result(rows[i], cols[i]) = result(cols[i], rows[i]) = -rVector[i] * (IsStrain && i >= 3 ? 0.5 : 1.);
    }
    return result;
}

Tensor dev(const Tensor& rTensor) { return rTensor - identity * (rTensor.trace() / 3.); }

struct State {
    Tensor Stress     = Tensor::Zero();
    double Compaction = 0.;
};

// Return the radial cap predictor to the full Mohr-Coulomb hexagon at fixed mean pressure.
// In descending compression order the outer pair governs. At an edge both active
// planes must give the same returned principal stress in the coalescing directions.
struct ShearReturn {
    Tensor    Basis      = identity;
    Tensor    Average    = identity;
    Principal Trial      = Principal::Zero();
    Principal Returned   = Principal::Zero();
    Principal Normal     = Principal::Zero();
    Principal Flow       = Principal::Zero();
    double    Correction = 0.;

    bool Project(const Tensor& rTrial, double P, const Material& rMat)
    {
        const Eigen::SelfAdjointEigenSolver<Tensor> eigen(rTrial);
        if (eigen.info() != Eigen::Success) return false;
        Basis              = eigen.eigenvectors().rowwise().reverse();
        Trial              = eigen.eigenvalues().reverse();
        const auto f       = rMat.SinPhi;
        const auto b       = rMat.SinPsi;
        Normal             = Principal(1. - f, 0., -1. - f);
        Flow               = Principal(1. - b, 0., -1. - b).array() + 2. * b / 3.;
        const double limit = 2. * f * P;
        if (Normal.dot(Trial) <= limit) {
            Returned = Trial;
            return true;
        }
        const auto project = [&] {
            Correction = (Normal.dot(Average * Trial) - limit) / Normal.dot(Average * Flow);
            Returned   = Average * (Trial - Correction * Flow);
        };
        project();
        if (Returned[0] < Returned[1] || Returned[1] < Returned[2]) {
            const int i = Returned[0] < Returned[1] ? 0 : 1;
            Average.block<2, 2>(i, i).setConstant(0.5);
            project();
        }
        return Correction >= 0. && Returned[0] >= Returned[1] && Returned[1] >= Returned[2];
    }

    // Frechet derivative of the spectral return. At repeated trial eigenvalues the
    // map is either the identity on the pair or collapses it to a common value.
    Tensor Differentiate(const Tensor& rDirection, double DLimit, double& rDMultiplier) const
    {
        if (Correction == 0.) {
            rDMultiplier = 0.;
            return rDirection;
        }
        Tensor ds     = Basis.transpose() * rDirection * Basis;
        rDMultiplier  = (Normal.dot(Average * ds.diagonal()) - DLimit) / Normal.dot(Average * Flow);
        ds.diagonal() = (Average * (ds.diagonal() - rDMultiplier * Flow)).eval();
        for (int i = 0; i < 3; ++i) {
            for (int j = i + 1; j < 3; ++j) {
                const double factor =
                    Returned[i] == Returned[j] ? 0. : (Returned[i] - Returned[j]) / (Trial[i] - Trial[j]);
                ds(i, j) *= factor;
                ds(j, i) = ds(i, j);
            }
        }
        return Basis * ds * Basis.transpose();
    }
};

// log((exp(u)-1)/u) and its derivative, including the removable singularity.
Pair log_exprel(double U)
{
    if (std::abs(U) < 1.e-4) return {U * (0.5 + U / 24.), 0.5 + U / 12.};
    const double e = std::expm1(-std::abs(U));
    return {std::max(0., U) + std::log(-e / std::abs(U)), (U > 0. ? -1. / e : 1. + 1. / e) - 1. / U};
}

struct Compaction {
    double Value     = 0.;
    double DLogStart = 0.;
    double DLogEnd   = 0.;
    double DVolume   = 0.;
};

// Integrate dt/dx assuming log equivalent pressure varies linearly with creep
// volume x inside a substep. Exact for a stress hold and isotropic relaxation.
// Using log1p instead of powers keeps this regular at a vanishing creep rate.
Compaction compaction(const Material& rMat, double Start, double End, double LogPc, double Volume, double Dt)
{
    const double b = rMat.Lambda - rMat.Kappa;
    if (rMat.Type == Model::RateIndependent) {
        const double ratio = std::log(End) - LogPc;
        return ratio > 0. ? Compaction{b * ratio, 0., b, 0.} : Compaction{};
    }
    if (Dt == 0.) return {};
    const double y = Volume / rMat.Mu;
    const double n = b / rMat.Mu;
    const auto   u = log_exprel(y);
    const auto   v = log_exprel(y - n * std::log(End / Start));
    const double a =
        std::log(Dt) - std::log(rMat.ReferenceTime) + n * (std::log(Start) - LogPc) + u[0] - v[0];
    const double e      = std::exp(-std::abs(a));
    const double weight = (a > 0. ? 1. : e) / (1. + e);
    return {rMat.Mu * (std::max(a, 0.) + std::log1p(e)), b * weight * (1. - v[1]),
            b * weight * v[1], weight * (u[1] - v[1])};
}

struct Variation {
    State Change;
    Pair  Residual;
};

// Unknowns z=ln(p/p_old) and t=6 G_bar gamma_cap/(M^2 P). The volumetric
// gradient alpha multiplies gamma_cap, avoiding division by a small alpha.
struct LocalSystem {
    const Material& Mat;
    const State&    Old;
    const Tensor&   Strain;
    double          LogPc;
    double          Dt;
    ShearReturn     Shear{};
    double          p = 0., P = 0., H = 0., HPrime = 0., T = 0., Alpha = 0., Equivalent = 0.;
    Tensor          Predictor = Tensor::Zero();
    Compaction      Volume{};
    double          StartP = Old.Stress.trace() / 3. + Mat.Shift;
    double StartEquivalent = StartP + 1.5 * dev(Old.Stress).squaredNorm() / (Mat.M2 * StartP);
    State  Updated{};
    Pair   Residual = Pair::Zero();

    bool Evaluate(double Z, double Factor)
    {
        if (std::abs(Z) > 40. || Factor < 0.) return false;
        T               = Factor;
        Shear           = ShearReturn{};
        const double p0 = Old.Stress.trace() / 3.;
        p               = p0 * std::exp(Z);
        P               = p + Mat.Shift;
        // Twice the shear modulus integrated over a linear elastic volume path.
        const double scale = 3. * (1. - 2. * Mat.Nu) / (1. + Mat.Nu) / Mat.Kappa * p0;
        H                  = scale * (Z == 0. ? 1. : std::expm1(Z) / Z);
        HPrime = std::abs(Z) < 1.e-5 ? scale * (0.5 + Z / 3. + Z * Z / 8.) : (scale * std::exp(Z) - H) / Z;
        Predictor = (dev(Old.Stress) + H * dev(Strain)) / (1. + T);
        if (!Predictor.allFinite() || !Shear.Project(Predictor, P, Mat)) return false;
        const double ratio = 1.5 * Shear.Returned.squaredNorm() / (Mat.M2 * P * P);
        Alpha              = 1. - ratio;
        if (!(Alpha > 0.)) return false;
        Equivalent     = P * (1. + ratio);
        const double x = T * Alpha * Mat.M2 * P / (3. * H);
        Volume         = compaction(Mat, StartEquivalent, Equivalent, LogPc, x, Dt);
        Updated.Stress = p * identity + Shear.Basis * Shear.Returned.asDiagonal() * Shear.Basis.transpose();
        Updated.Compaction = Old.Compaction + Volume.Value;
        Residual[0]        = Mat.Kappa * Z + Volume.Value -
                             2. * Mat.SinPsi * (1. + T) * Shear.Correction / H - Strain.trace();
        Residual[1]        = x - Volume.Value;
        return Residual.allFinite();
    }

    Variation Differentiate(double Dz, double DtFactor, const State& rHistory = {}, const Tensor& rDe = Tensor::Zero()) const
    {
        const double dp = p * (Dz + rHistory.Stress.trace() / Old.Stress.trace());
        const double dh = HPrime * Dz + H * rHistory.Stress.trace() / Old.Stress.trace();
        const Tensor dy =
            (dev(rHistory.Stress) + dh * dev(Strain) + H * dev(rDe) - DtFactor * Predictor) / (1. + T);
        double       dl  = 0.;
        const Tensor ds  = Shear.Differentiate(dy, 2. * Mat.SinPhi * dp, dl);
        const double dq2 = 3. * (dev(Updated.Stress).cwiseProduct(ds)).sum();
        const double da  = 2. * (1. - Alpha) * dp / P - dq2 / (Mat.M2 * P * P);
        const double deq = Alpha * dp + dq2 / (Mat.M2 * P);
        const double dstart = (2. - StartEquivalent / StartP) * rHistory.Stress.trace() / 3. +
                              3. * dev(Old.Stress).cwiseProduct(rHistory.Stress).sum() / (Mat.M2 * StartP);
        const double dvol =
            Mat.M2 * P / (3. * H) * (Alpha * DtFactor + T * (da + Alpha * (dp / P - dh / H)));
        const double dlogpc = rHistory.Compaction / (Mat.Lambda - Mat.Kappa);
        const double dx     = Volume.DLogStart * (dstart / StartEquivalent - dlogpc) +
                              Volume.DLogEnd * (deq / Equivalent - dlogpc) + Volume.DVolume * dvol;
        const double dg = ((1. + T) * dl + Shear.Correction * (DtFactor - (1. + T) * dh / H)) / H;
        Variation    result;
        result.Change      = {dp * identity + ds, rHistory.Compaction + dx};
        result.Residual[0] = Mat.Kappa * Dz + dx - 2. * Mat.SinPsi * dg - rDe.trace();
        result.Residual[1] = dvol - dx;
        return result;
    }
};

using Sensitivities = std::array<State, 6>;

bool solve(LocalSystem& rSystem, Sensitivities& rHistory, std::size_t Columns, double Fraction)
{
    const auto& r_mat = rSystem.Mat;
    if (rSystem.Strain.norm() > 0.5 * r_mat.Kappa) return false;
    Pair unknowns{rSystem.Strain.trace() / r_mat.Kappa, 0.};
    if (!rSystem.Evaluate(unknowns[0], unknowns[1])) return false;

    for (int iteration = 0; iteration < 35; ++iteration) {
        const auto      dz = rSystem.Differentiate(1., 0.);
        const auto      dt = rSystem.Differentiate(0., 1.);
        Eigen::Matrix2d jacobian;
        jacobian.col(0) = dz.Residual;
        jacobian.col(1) = dt.Residual;
        if (!jacobian.allFinite() || jacobian.determinant() == 0.) return false;
        const Eigen::Matrix2d inverse = jacobian.inverse();
        const double          norm    = rSystem.Residual.norm();
        if (norm <= 1.e-12 * r_mat.Kappa) {
            if (r_mat.Type == Model::Creep && rSystem.Dt > 0.) {
                // Resolve both increases and decreases of the creep rate during an increment.
                const double change = (r_mat.Lambda - r_mat.Kappa) *
                                      std::log(rSystem.Equivalent / rSystem.StartEquivalent);
                if (rSystem.Volume.Value > 0.05 * r_mat.Kappa) return false;
                if (std::abs(change) > r_mat.Mu) {
                    // The current cap and larger endpoint pressure bound the rate
                    // on this log-linear path. Ignore relative changes below underflow.
                    const double upper = std::max(rSystem.StartEquivalent, rSystem.Equivalent);
                    const double log_upper = std::log(rSystem.Dt) - std::log(r_mat.ReferenceTime) +
                                             (r_mat.Lambda - r_mat.Kappa) / r_mat.Mu *
                                                 (std::log(upper) - rSystem.LogPc);
                    if (log_upper > std::log(std::numeric_limits<double>::min())) return false;
                }
            }
            for (std::size_t i = 0; i < Columns; ++i) {
                Tensor direction = Tensor::Zero();
                direction(rows[i], cols[i]) = direction(cols[i], rows[i]) = i < 3 ? -Fraction : -0.5 * Fraction;
                const auto partial = rSystem.Differentiate(0., 0., rHistory[i], direction);
                const Pair change  = -inverse * partial.Residual;
                rHistory[i].Stress =
                    partial.Change.Stress + change[0] * dz.Change.Stress + change[1] * dt.Change.Stress;
                rHistory[i].Compaction = partial.Change.Compaction + change[0] * dz.Change.Compaction +
                                         change[1] * dt.Change.Compaction;
            }
            return true;
        }
        const Pair correction = inverse * rSystem.Residual;
        bool       accepted   = false;
        for (double length = 1.; length >= 1. / 1024.; length *= 0.5) {
            Pair candidate = unknowns - length * correction;
            candidate[1]   = std::max(0., candidate[1]);
            if (rSystem.Evaluate(candidate[0], candidate[1]) && rSystem.Residual.norm() < norm) {
                unknowns = candidate;
                accepted = true;
                break;
            }
        }
        if (!accepted) return false;
    }
    return false;
}
} // namespace

double EquivalentPressure(const Material& rMaterial, const Vector& rStress)
{
    const Tensor stress = to_tensor(rStress, false);
    const double p      = stress.trace() / 3.;
    KRATOS_ERROR_IF(!stress.allFinite() || p <= 0.)
        << "Soft Soil requires positive initial effective mean compression.\n";
    const double                                P = p + rMaterial.Shift;
    const Eigen::SelfAdjointEigenSolver<Tensor> solver(stress, Eigen::EigenvaluesOnly);
    KRATOS_ERROR_IF(solver.info() != Eigen::Success || !std::isfinite(P))
        << "Invalid Soft Soil initial principal stresses.\n";
    const auto& eigenvalues = solver.eigenvalues();
    KRATOS_ERROR_IF((1. - rMaterial.SinPhi) * eigenvalues.maxCoeff() -
                        (1. + rMaterial.SinPhi) * eigenvalues.minCoeff() >
                    2. * rMaterial.SinPhi * rMaterial.Shift + 1.e-10 * P)
        << "Initial stress violates Mohr-Coulomb strength.\n";
    return P + 1.5 * dev(stress).squaredNorm() / (rMaterial.M2 * P);
}

Response Integrate(const Material& rMaterial,
                   const Vector&   rStress,
                   const Vector&   rStrainIncrement,
                   double          CapPressure,
                   double          DeltaTime,
                   bool            ComputeTangent)
{
    const auto   size   = rStress.size();
    const Tensor strain = to_tensor(rStrainIncrement, true);
    KRATOS_ERROR_IF_NOT(strain.allFinite()) << "Non-finite Soft Soil strain increment.\n";
    State         state{to_tensor(rStress, false), 0.};
    Sensitivities derivatives{};
    const double  log_pc = std::log(CapPressure);
    // Each bisection adds exactly one interval. Store the second half explicitly:
    // rapid initial relaxation can require more than 60 successive halvings.
    int                 splits_left = rMaterial.MaxSubsteps - 1;
    double              fraction    = 1.;
    std::vector<double> pending;
    while (true) {
        const Tensor increment = fraction * strain;
        LocalSystem  system{rMaterial, state, increment,
                            log_pc + state.Compaction / (rMaterial.Lambda - rMaterial.Kappa),
                            fraction * DeltaTime};
        if (solve(system, derivatives, ComputeTangent ? size : 0, fraction)) {
            state = system.Updated;
            if (pending.empty()) break;
            fraction = pending.back();
            pending.pop_back();
        } else {
            fraction *= 0.5;
            KRATOS_ERROR_IF(splits_left-- == 0 || fraction == 0. || (DeltaTime > 0. && fraction * DeltaTime == 0.))
                << "Soft Soil substep limit exceeded. Reduce the step size.\n";
            pending.push_back(fraction);
        }
    }
    KRATOS_ERROR_IF(!state.Stress.allFinite() || !(state.Stress.trace() > 0.))
        << "Invalid Soft Soil effective stress.\n";

    Response result{Vector(size), Matrix{}, state.Compaction};
    if (ComputeTangent) result.Tangent.resize(size, size, false);
    for (std::size_t i = 0; i < size; ++i) {
        result.Stress[i] = -state.Stress(rows[i], cols[i]);
        if (ComputeTangent) {
            KRATOS_ERROR_IF_NOT(derivatives[i].Stress.allFinite())
                << "Non-finite Soft Soil tangent.\n";
            for (std::size_t j = 0; j < size; ++j) {
                result.Tangent(i, j) = -derivatives[j].Stress(rows[i], cols[i]);
            }
        }
    }
    return result;
}

} // namespace Kratos::Geo::SoftSoil
