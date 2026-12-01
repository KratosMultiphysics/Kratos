#pragma once
// Fixed reference L2 projection and strain energy in the patch degrees of freedom.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include "timoshenko_beam_kinematics.h"

namespace Kratos::TimoshenkoBeamStrainProjection
{
using Dense = std::vector<double>; // Row-major storage; dimensions are explicit.
using Jets = std::array<TimoshenkoBeamKinematics::Jet, 6>;
inline void Require(bool Condition, const char* Message)
{
    if (!Condition) throw std::runtime_error(Message);
}

/** S(S^T W S)^{-1}S^T W, formed by equilibrated Cholesky solves, never an inverse.
 * W is the positive original reference measure. Scaling all W by one number
 * and diagonal congruence equilibration do not change the mathematical P.
 * No regularization, pseudoinverse, rank truncation or changed quadrature.
 */
inline Dense MakeProjector(const Dense& S, const Dense& W, std::size_t M)
{
    const auto Q = W.size();
    Require(Q > 0 && M > 0 && M <= Q && S.size() == Q*M, "Invalid projection basis dimensions.");
    double weight_scale = 0.0;
    for (double w : W) {
        Require(std::isfinite(w) && w > 0.0, "Projection weights must be positive and finite.");
        weight_scale = std::max(weight_scale, w);
    }
    for (double s : S) Require(std::isfinite(s), "Nonfinite projection basis.");
    Dense gram(M*M, 0.0), scale(M), lower(M*M, 0.0);
    for (std::size_t i=0; i<M; ++i) {
        for (std::size_t j=0; j<M; ++j)
            for (std::size_t q=0; q<Q; ++q)
                gram[i*M+j] += (W[q]/weight_scale)*S[q*M+i]*S[q*M+j];
        Require(gram[i*M+i] > 0.0 && std::isfinite(gram[i*M+i]), "Empty projection basis column.");
        scale[i] = std::sqrt(gram[i*M+i]);
    }
    const double pivot_limit = 64.0*std::numeric_limits<double>::epsilon()*M;
    for (std::size_t i=0; i<M; ++i) {
        for (std::size_t j=0; j<=i; ++j) {
            double value = gram[i*M+j]/(scale[i]*scale[j]);
            for (std::size_t k=0; k<j; ++k) value -= lower[i*M+k]*lower[j*M+k];
            if (i == j) {
                Require(std::isfinite(value) && value > pivot_limit,
                    "Projection Gram system is rank deficient or numerically unresolved.");
                lower[i*M+j] = std::sqrt(value);
            } else lower[i*M+j] = value/lower[j*M+j];
        }
    }
    Dense projector(Q*Q, 0.0), rhs(M), solution(M);
    for (std::size_t source=0; source<Q; ++source) {
        for (std::size_t i=0; i<M; ++i) {
            double value = (W[source]/weight_scale)*S[source*M+i]/scale[i];
            for (std::size_t j=0; j<i; ++j) value -= lower[i*M+j]*rhs[j];
            rhs[i] = value/lower[i*M+i];
        }
        for (std::size_t back=0; back<M; ++back) {
            const auto i=M-1-back;
            double value=rhs[i];
            for (std::size_t j=i+1; j<M; ++j) value -= lower[j*M+i]*solution[j];
            solution[i]=value/lower[i*M+i];
        }
        for (std::size_t q=0; q<Q; ++q)
            for (std::size_t i=0; i<M; ++i)
                projector[q*Q+source] += S[q*M+i]*solution[i]/scale[i];
    }
    return projector;
}

struct Sample {
    Jets Raw;
    Dense Map; // 9 by common grouped DOFs, NEVER a point-local DOF ordering.
    double Weight = 0.0;
};
struct PatchStrain {
    double Value = 0.0;
    Dense Gradient;
    Dense Hessian;
};
using PatchStrains = std::array<PatchStrain, 6>;

inline PatchStrain MapJet(const TimoshenkoBeamKinematics::Jet& Jet,
    const Dense& H, std::size_t N, bool Gradient, bool Hessian)
{
    Require(H.size() == 9*N, "Expected 9 by grouped-DOF field map.");
    PatchStrain result;
    result.Value = Jet.Value;
    if (Gradient || Hessian) {
        result.Gradient.assign(N, 0.0);
        for (std::size_t i=0; i<N; ++i)
            for (std::size_t a=0; a<9; ++a)
                result.Gradient[i] += Jet.Gradient[a]*H[a*N+i];
    }
    if (Hessian) {
        result.Hessian.assign(N*N, 0.0);
        for (std::size_t i=0; i<N; ++i)
            for (std::size_t a=0; a<9; ++a) {
                if (H[a*N+i] == 0.0) continue;
                for (std::size_t j=0; j<N; ++j)
                    for (std::size_t b=0; b<9; ++b)
                        result.Hessian[i*N+j] += H[a*N+i]*Jet.Hessian[9*a+b]*H[b*N+j];
            }
    }
    return result;
}

struct Result {
    std::vector<PatchStrains> Strains;
    std::vector<std::array<double, 6>> Stresses;
    Dense EnergyDensity, Force, Material, Geometric, Projector;
    double Energy = 0.0;
};

inline Result Evaluate(const std::vector<Sample>& Samples, const Dense& Basis,
    std::size_t Columns, const std::array<double, 6>& C, std::size_t N,
    bool Gradient = true, bool Hessian = true)
{
    const auto Q=Samples.size();
    Require(Q > 0 && N > 0, "Empty projected patch.");
    for (double c : C) Require(std::isfinite(c) && c > 0.0, "Uniform positive diagonal section required.");
    Dense weights;
    std::vector<PatchStrains> raw(Q);
    for (std::size_t q=0; q<Q; ++q) {
        Require(std::isfinite(Samples[q].Weight) && Samples[q].Weight > 0.0, "Invalid reference weight.");
        weights.push_back(Samples[q].Weight);
        for (std::size_t a=0; a<6; ++a)
            raw[q][a]=MapJet(Samples[q].Raw[a], Samples[q].Map, N, Gradient, Hessian);
    }
    Result result;
    result.Strains=raw;
    // A basis with zero columns leaves all strains unprojected.
    // The Kratos element assembles this identity case directly in CalculateAll.
    if (Columns != 0) {
        result.Projector=MakeProjector(Basis, weights, Columns);
        for (std::size_t q=0; q<Q; ++q) {
            for (std::size_t a=0; a<3; ++a) { // axial and two shears ONLY
                auto& output=result.Strains[q][a];
                output.Value=0.0;
                std::fill(output.Gradient.begin(), output.Gradient.end(), 0.0);
                std::fill(output.Hessian.begin(), output.Hessian.end(), 0.0);
                for (std::size_t k=0; k<Q; ++k) {
                    const double p=result.Projector[q*Q+k];
                    output.Value += p*raw[k][a].Value;
                    for (std::size_t i=0; i<output.Gradient.size(); ++i)
                        output.Gradient[i] += p*raw[k][a].Gradient[i];
                    for (std::size_t ij=0; ij<output.Hessian.size(); ++ij)
                        output.Hessian[ij] += p*raw[k][a].Hessian[ij];
                }
            }
        }
    } else Require(Basis.empty(), "Identity helper takes an empty basis.");
    result.Stresses.resize(Q);
    result.EnergyDensity.assign(Q, 0.0);
    if (Gradient || Hessian) result.Force.assign(N, 0.0);
    if (Hessian) {
        result.Material.assign(N*N, 0.0);
        result.Geometric.assign(N*N, 0.0);
    }
    for (std::size_t q=0; q<Q; ++q) {
        for (std::size_t a=0; a<6; ++a) {
            const auto& strain=result.Strains[q][a];
            const double stress=C[a]*strain.Value;
            result.Stresses[q][a]=stress;
            result.EnergyDensity[q] += 0.5*stress*strain.Value;
            for (std::size_t i=0; i<result.Force.size(); ++i)
                result.Force[i] += weights[q]*stress*strain.Gradient[i];
            if (Hessian) {
                for (std::size_t i=0; i<N; ++i)
                    for (std::size_t j=0; j<N; ++j) {
                        result.Material[i*N+j] += weights[q]*C[a]*strain.Gradient[i]*strain.Gradient[j];
                        result.Geometric[i*N+j] += weights[q]*stress*strain.Hessian[i*N+j];
                    }
            }
        }
        result.Energy += weights[q]*result.EnergyDensity[q];
    }
    return result;
}
} // namespace Kratos::TimoshenkoBeamStrainProjection
