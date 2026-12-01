// Geometrically nonlinear shear-deformable beam kinematics.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

namespace Kratos::TimoshenkoBeamKinematics
{
// Nine local variables: u_,s (3), step rotation increment (3), increment_,s (3).
// Differentiate in this small space before mapping to the control-point DOFs.
constexpr std::size_t FieldSize = 9;

struct Jet
{
    double Value = 0.0;
    std::array<double, FieldSize> Gradient{};
    std::array<double, FieldSize * FieldSize> Hessian{};

    Jet() = default;
    Jet(double ValueIn) : Value(ValueIn) {}

    static Jet Independent(double ValueIn, std::size_t Index)
    {
        Jet result(ValueIn);
        result.Gradient[Index] = 1.0;
        return result;
    }
};

inline Jet operator+(const Jet& rA, const Jet& rB)
{
    Jet result(rA.Value + rB.Value);
    for (std::size_t i = 0; i < FieldSize; ++i) {
        result.Gradient[i] = rA.Gradient[i] + rB.Gradient[i];
        for (std::size_t j = 0; j < FieldSize; ++j) {
            result.Hessian[FieldSize * i + j] =
                rA.Hessian[FieldSize * i + j] + rB.Hessian[FieldSize * i + j];
        }
    }
    return result;
}

inline Jet operator-(const Jet& rA)
{
    Jet result(-rA.Value);
    for (std::size_t i = 0; i < FieldSize; ++i) {
        result.Gradient[i] = -rA.Gradient[i];
        for (std::size_t j = 0; j < FieldSize; ++j) {
            result.Hessian[FieldSize * i + j] = -rA.Hessian[FieldSize * i + j];
        }
    }
    return result;
}

inline Jet operator-(const Jet& rA, const Jet& rB)
{
    return rA + (-rB);
}

inline Jet operator*(const Jet& rA, const Jet& rB)
{
    Jet result(rA.Value * rB.Value);
    for (std::size_t i = 0; i < FieldSize; ++i) {
        result.Gradient[i] = rA.Gradient[i] * rB.Value + rA.Value * rB.Gradient[i];
        for (std::size_t j = 0; j < FieldSize; ++j) {
            result.Hessian[FieldSize * i + j] =
                rA.Hessian[FieldSize * i + j] * rB.Value
                + rA.Gradient[i] * rB.Gradient[j]
                + rA.Gradient[j] * rB.Gradient[i]
                + rA.Value * rB.Hessian[FieldSize * i + j];
        }
    }
    return result;
}

// Exact chain rule through a scalar function, including its second derivative.
inline Jet compose(const Jet& rA, double Value, double First, double Second)
{
    Jet result(Value);
    for (std::size_t i = 0; i < FieldSize; ++i) {
        result.Gradient[i] = First * rA.Gradient[i];
        for (std::size_t j = 0; j < FieldSize; ++j) {
            result.Hessian[FieldSize * i + j] =
                First * rA.Hessian[FieldSize * i + j]
                + Second * rA.Gradient[i] * rA.Gradient[j];
        }
    }
    return result;
}

inline Jet reciprocal(const Jet& rA)
{
    const double inverse = 1.0 / rA.Value;
    return compose(rA, inverse, -inverse * inverse, 2.0 * inverse * inverse * inverse);
}

inline Jet sine(const Jet& rA)
{
    return compose(rA, std::sin(rA.Value), std::cos(rA.Value), -std::sin(rA.Value));
}

inline Jet cosine(const Jet& rA)
{
    return compose(rA, std::cos(rA.Value), -std::sin(rA.Value), -std::cos(rA.Value));
}

inline Jet square_root(const Jet& rA)
{
    const double root = std::sqrt(rA.Value);
    return compose(rA, root, 0.5 / root, -0.25 / (rA.Value * root));
}

using Vector3 = std::array<Jet, 3>;
using Frame = std::array<std::array<double, 3>, 3>;

inline Vector3 cross(const Vector3& rA, const Vector3& rB)
{
    return {rA[1] * rB[2] - rA[2] * rB[1],
            rA[2] * rB[0] - rA[0] * rB[2],
            rA[0] * rB[1] - rA[1] * rB[0]};
}

// a=sin(t)/t, b=(1-cos(t))/t^2, c=(t-sin(t))/t^3.
// Series in z=t^2 remove the removable singularity and cancellation near zero.
inline std::array<Jet, 3> rotation_coefficients(const Vector3& rTheta)
{
    const Jet z = rTheta[0] * rTheta[0] + rTheta[1] * rTheta[1] + rTheta[2] * rTheta[2];
    if (z.Value < 0.01) {
        const Jet a = Jet(1.0) + z * (Jet(-1.0 / 6.0) + z * (Jet(1.0 / 120.0)
            + z * (Jet(-1.0 / 5040.0) + z * (Jet(1.0 / 362880.0)
            + z * Jet(-1.0 / 39916800.0)))));
        const Jet b = Jet(0.5) + z * (Jet(-1.0 / 24.0) + z * (Jet(1.0 / 720.0)
            + z * (Jet(-1.0 / 40320.0) + z * (Jet(1.0 / 3628800.0)
            + z * Jet(-1.0 / 479001600.0)))));
        const Jet c = Jet(1.0 / 6.0) + z * (Jet(-1.0 / 120.0) + z * (Jet(1.0 / 5040.0)
            + z * (Jet(-1.0 / 362880.0) + z * (Jet(1.0 / 39916800.0)
            + z * Jet(-1.0 / 6227020800.0)))));
        return {a, b, c};
    }
    const Jet angle = square_root(z);
    const Jet inverse_z = reciprocal(z);
    return {sine(angle) * reciprocal(angle),
            (Jet(1.0) - cosine(angle)) * inverse_z,
            (Jet(1.0) - sine(angle) * reciprocal(angle)) * inverse_z};
}

// Apply exp(-[theta]x) or the SO(3) right Jacobian without a matrix allocation.
inline Vector3 apply_polynomial(
    const Vector3& rTheta, const Vector3& rVector, const Jet& rFirst, const Jet& rSecond)
{
    const Vector3 first_cross = cross(rTheta, rVector);
    const Vector3 second_cross = cross(rTheta, first_cross);
    Vector3 result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = rVector[i] - rFirst * first_cross[i] + rSecond * second_cross[i];
    }
    return result;
}

// Lambda maps the INITIAL directors into the committed physical directors.
// Its derivative is with respect to reference arc length, not the NURBS parameter.
struct RotationState
{
    Frame Lambda{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    Frame Derivative{};
};

inline Frame multiply(const Frame& rA, const Frame& rB)
{
    Frame result{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                result[i][j] += rA[i][k] * rB[k][j];
            }
        }
    }
    return result;
}

inline Frame transpose(const Frame& rA)
{
    Frame result{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            result[i][j] = rA[j][i];
        }
    }
    return result;
}

inline RotationState trial_state(
    const std::array<double, FieldSize>& rFields, const RotationState& rCommitted)
{
    Vector3 increment{}, derivative{};
    for (std::size_t i = 0; i < 3; ++i) {
        increment[i] = Jet(rFields[3 + i]);
        derivative[i] = Jet(rFields[6 + i]);
    }
    const auto coefficients = rotation_coefficients(increment);
    const auto spin = apply_polynomial(increment, derivative, coefficients[1], coefficients[2]);
    Frame d{};
    for (std::size_t j = 0; j < 3; ++j) {
        Vector3 basis{};
        basis[j] = Jet(1.0);
        const auto column = apply_polynomial(increment, basis, -coefficients[0], coefficients[1]);
        for (std::size_t i = 0; i < 3; ++i) {
            d[i][j] = column[i].Value;
        }
    }
    const Frame skew{{{0.0, -spin[2].Value, spin[1].Value},
                       {spin[2].Value, 0.0, -spin[0].Value},
                       {-spin[1].Value, spin[0].Value, 0.0}}};
    const Frame d_s = multiply(d, skew); // D_,s = D hat(Jr(Delta w) Delta w_,s).
    RotationState trial;
    trial.Lambda = multiply(d, rCommitted.Lambda);
    trial.Derivative = multiply(d_s, rCommitted.Lambda);
    const Frame transported = multiply(d, rCommitted.Derivative);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            trial.Derivative[i][j] += transported[i][j];
        }
    }
    return trial;
}

// Qc=Lambda_c Q0, Qtrial=D Qc. Reference tangent remains Q0 e1.
// K=axl(Qtrial^T Qtrial_,s - Q0^T Q0_,s)
//  = Q0^T axl(Lambda_c^T Lambda_c_,s) + Qc^T Jr(Delta w) Delta w_,s.
// Thus Q0_,s cancels ONCE, including curved and pre-twisted reference frames.
// Committed state is constant in all nine Jet derivatives and is never modified.
inline std::array<Jet, 6> evaluate_strains(
    const std::array<double, FieldSize>& rFields, const Frame& rReference,
    const RotationState& rCommitted)
{
    const Frame committed_frame = multiply(rCommitted.Lambda, rReference);
    const Frame committed_spin = multiply(transpose(rCommitted.Lambda), rCommitted.Derivative);
    const std::array<double, 3> committed_curvature{
        0.5 * (committed_spin[2][1] - committed_spin[1][2]),
        0.5 * (committed_spin[0][2] - committed_spin[2][0]),
        0.5 * (committed_spin[1][0] - committed_spin[0][1])};
    Vector3 tangent{}, theta{}, theta_derivative{};
    for (std::size_t i = 0; i < 3; ++i) {
        tangent[i] = Jet(rReference[i][0]) + Jet::Independent(rFields[i], i);
        theta[i] = Jet::Independent(rFields[3 + i], 3 + i);
        theta_derivative[i] = Jet::Independent(rFields[6 + i], 6 + i);
    }
    const auto coefficients = rotation_coefficients(theta);
    const Vector3 rotated_tangent = apply_polynomial(theta, tangent, coefficients[0], coefficients[1]);
    const Vector3 curvature = apply_polynomial(theta, theta_derivative, coefficients[1], coefficients[2]);
    std::array<Jet, 6> result{};
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t i = 0; i < 3; ++i) {
            result[a] = result[a] + Jet(committed_frame[i][a]) * rotated_tangent[i];
            result[3 + a] = result[3 + a] + Jet(committed_frame[i][a]) * curvature[i]
                + Jet(rReference[i][a] * committed_curvature[i]);
        }
    }
    result[0] = result[0] - Jet(1.0);
    return result;
}
} // namespace Kratos::TimoshenkoBeamKinematics
