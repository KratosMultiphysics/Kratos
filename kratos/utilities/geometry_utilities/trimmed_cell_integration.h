//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Quadrature rules for a trimmed knot span. The boundary of the span is given by pieces of the exact trimming
//  curves and of the span sides, counter-clockwise. Used by BrepTrimmingUtilities.
//
//    GaussGreenRule:        integration over the boundary (Sommariva & Vianello 2009; Gunderman et al. 2021)
//    FanRule:               triangles with one curved side (Kim, Seo & Youn 2009)
//    CompressMomentFitting: fewer interior points with positive weights (Nagy & Benson 2015; Messmer et al. 2022)

#pragma once

#include <array>
#include <vector>
#include <functional>
#include <cmath>
#include <algorithm>

#include "includes/define.h"
#include "integration/integration_point_utilities.h"
#include "utilities/nnls.h"

namespace Kratos
{
namespace TrimmedCellIntegration
{

using Point2 = std::array<double, 2>;

struct QuadPoint { double S; double R; double W; };

/// Piece of the boundary, with the domain on its left.
struct BoundaryPiece {
    std::function<void(double, Point2&, Point2&)> Evaluate;   // position and derivative at t
    double T0 = 0.0;
    double T1 = 1.0;
    std::size_t Degree = 1;      // 1: straight
    bool Rational = false;
};

inline BoundaryPiece StraightPiece(const Point2& rA, const Point2& rB)
{
    BoundaryPiece piece;
    piece.Evaluate = [rA, rB](const double t, Point2& rX, Point2& rDX) {
        rX = {rA[0] + t * (rB[0] - rA[0]), rA[1] + t * (rB[1] - rA[1])};
        rDX = {rB[0] - rA[0], rB[1] - rA[1]};
    };
    piece.T0 = 0.0; piece.T1 = 1.0; piece.Degree = 1; piece.Rational = false;
    return piece;
}

/// Gauss-Legendre rule with n points on [0, 1]. The number of points is limited to the available rules.
inline const std::vector<std::array<double, 2>>& Gauss01(std::size_t n)
{
    const std::size_t n_max = IntegrationPointUtilities::s_gauss_legendre.size();
    n = std::max<std::size_t>(1, std::min(n, n_max));
    return IntegrationPointUtilities::s_gauss_legendre[n - 1];
}

/// Points along a piece, exact for polynomials of degree 2p per direction. Rational pieces get more points.
inline std::size_t PointsAlong(const BoundaryPiece& rPiece, const std::size_t p)
{
    return rPiece.Rational ? 2 * (2 * p + 1) * (rPiece.Degree + 1) : (2 * p + 1) * rPiece.Degree;
}

/// Gauss-Green rule: columns from the line s = S0 (or r = S0 for ColumnDirection 1) to the boundary.
/// The weights are signed and the points can lie outside the domain.
inline void GaussGreenRule(
    const std::vector<BoundaryPiece>& rPieces, const double S0, const std::size_t p, std::vector<QuadPoint>& rOut,
    const std::size_t ColumnDirection = 0)
{
    const std::size_t c = ColumnDirection, o = 1 - ColumnDirection;
    const double sign = (ColumnDirection == 0) ? 1.0 : -1.0;
    const auto& r_inner = Gauss01(p + 1);
    for (const auto& r_piece : rPieces) {
        const auto& r_along = Gauss01(PointsAlong(r_piece, p));
        const double length_t = r_piece.T1 - r_piece.T0;
        for (const auto& g_t : r_along) {
            Point2 x, dx;
            r_piece.Evaluate(r_piece.T0 + g_t[0] * length_t, x, dx);
            const double column = x[c] - S0;
            const double w_t = sign * g_t[1] * length_t * dx[o];
            if (w_t == 0.0 || column == 0.0) continue;
            for (const auto& g_s : r_inner) {
                Point2 q; q[c] = S0 + g_s[0] * column; q[o] = x[o];
                rOut.push_back({q[0], q[1], w_t * g_s[1] * column});
            }
        }
    }
}

/// Triangles between the boundary pieces and the apex: x(t, z) = (1 - z) C(t) + z V.
/// rMinMaxDet returns the smallest and largest scaled Jacobian. All weights are positive if both are positive.
inline void FanRule(
    const std::vector<BoundaryPiece>& rPieces, const Point2& rApex, const std::size_t p,
    std::vector<QuadPoint>& rOut, std::array<double, 2>& rMinMaxDet)
{
    rMinMaxDet = {1e300, -1e300};
    const auto& r_z = Gauss01(2 * p + 1);
    for (const auto& r_piece : rPieces) {
        const auto& r_along = Gauss01(PointsAlong(r_piece, p));
        const double length_t = r_piece.T1 - r_piece.T0;
        for (const auto& g_t : r_along) {
            Point2 c, dc;
            r_piece.Evaluate(r_piece.T0 + g_t[0] * length_t, c, dc);
            const double cross = dc[0] * (rApex[1] - c[1]) - dc[1] * (rApex[0] - c[0]);
            const double scale = std::sqrt(dc[0] * dc[0] + dc[1] * dc[1])
                * std::sqrt((rApex[0] - c[0]) * (rApex[0] - c[0]) + (rApex[1] - c[1]) * (rApex[1] - c[1]));
            if (scale > 0.0) {
                rMinMaxDet[0] = std::min(rMinMaxDet[0], cross / scale);
                rMinMaxDet[1] = std::max(rMinMaxDet[1], cross / scale);
            }
            if (cross == 0.0) continue;
            for (const auto& g_z : r_z) {
                const double z = g_z[0];
                rOut.push_back({(1.0 - z) * c[0] + z * rApex[0], (1.0 - z) * c[1] + z * rApex[1],
                                g_t[1] * length_t * g_z[1] * (1.0 - z) * cross});
            }
        }
    }
}

/// Legendre polynomial of degree n at x in [-1, 1].
inline double Legendre(const int n, const double x)
{
    if (n == 0) return 1.0;
    double p_prev = 1.0, p = x;
    for (int k = 2; k <= n; ++k) {
        const double p_next = ((2.0 * k - 1.0) * x * p - (k - 1.0) * p_prev) / k;
        p_prev = p; p = p_next;
    }
    return p;
}

/// Moment fitting with non-negative least squares. The moments of the reference points are reproduced for polynomials
/// up to the given degree per direction. Candidates are Gauss points in rBox = {s0, s1, r0, r1} inside the domain and
/// the points in rExtraCandidates. Returns false if the residual stays above the tolerance.
inline bool CompressMomentFitting(
    const std::vector<QuadPoint>& rReference,
    const std::array<double, 4>& rCell, const std::array<double, 4>& rBox,
    const std::size_t Degree, const std::function<bool(double, double)>& rInside,
    std::vector<QuadPoint>& rOut, double& rResidual,
    const std::vector<Point2>& rExtraCandidates)
{
    const double strict_tolerance = 1e-11;   // more candidates are tried until this is reached
    const double tolerance = 1e-8;           // the best result is accepted below this value

    const std::size_t n1 = Degree + 1;
    const std::size_t m = n1 * n1;
    // The polynomials are scaled to the trimmed region, since scaling to the cell is ill-conditioned for small regions.
    std::array<double, 4> bb = rBox;
    for (const auto& q : rReference) {
        bb[0] = std::min(bb[0], q.S); bb[1] = std::max(bb[1], q.S); bb[2] = std::min(bb[2], q.R); bb[3] = std::max(bb[3], q.R);
    }
    const double min_w = 1e-6 * std::max(rCell[1] - rCell[0], rCell[3] - rCell[2]);
    if (!(bb[1] - bb[0] > min_w) || !(bb[3] - bb[2] > min_w)) bb = rCell;
    auto basis = [&](const double s, const double r, std::vector<double>& rValues) {
        const double xs = 2.0 * (s - bb[0]) / (bb[1] - bb[0]) - 1.0;
        const double xr = 2.0 * (r - bb[2]) / (bb[3] - bb[2]) - 1.0;
        std::vector<double> ls(n1), lr(n1);
        for (std::size_t i = 0; i < n1; ++i) { ls[i] = Legendre(static_cast<int>(i), xs); lr[i] = Legendre(static_cast<int>(i), xr); }
        for (std::size_t i = 0; i < n1; ++i)
            for (std::size_t j = 0; j < n1; ++j) rValues[i * n1 + j] = ls[i] * lr[j];
    };
    nnls::VectorType moments(m);
    for (std::size_t k = 0; k < m; ++k) moments[k] = 0.0;
    std::vector<double> values(m);
    for (const auto& q : rReference) {
        basis(q.S, q.R, values);
        for (std::size_t k = 0; k < m; ++k) moments[k] += q.W * values[k];
    }
    double norm_b = 0.0;
    for (std::size_t k = 0; k < m; ++k) norm_b += moments[k] * moments[k];
    norm_b = std::sqrt(norm_b);
    rResidual = 1e300;
    if (norm_b == 0.0) { rOut.clear(); rResidual = 0.0; return true; }

    const std::size_t half = Degree / 2 + 1;
    // Solves the fitting for a set of candidates and keeps the best result.
    auto try_set = [&](const std::vector<Point2>& rCandidates) {
        if (rCandidates.empty()) return;
        nnls::MatrixType a(m, rCandidates.size());
        for (std::size_t c = 0; c < rCandidates.size(); ++c) {
            basis(rCandidates[c][0], rCandidates[c][1], values);
            for (std::size_t k = 0; k < m; ++k) a(k, c) = values[k];
        }
        nnls::MatrixType a_copy = a;
        nnls::VectorType b_copy = moments;
        nnls::VectorType w(rCandidates.size());
        nnls::nnls(a_copy, b_copy, w);
        double res = 0.0;
        for (std::size_t k = 0; k < m; ++k) {
            double row = -moments[k];
            for (std::size_t c = 0; c < rCandidates.size(); ++c) row += a(k, c) * w[c];
            res += row * row;
        }
        res = std::sqrt(res) / norm_b;
        if (res < rResidual) {
            rResidual = res;
            rOut.clear();
            for (std::size_t c = 0; c < rCandidates.size(); ++c)
                if (w[c] > 0.0) rOut.push_back({rCandidates[c][0], rCandidates[c][1], w[c]});
        }
    };
    const std::size_t n_max = IntegrationPointUtilities::s_gauss_legendre.size();
    std::size_t previous_n = 0;
    for (const std::size_t gamma : {2, 3, 4, 6, 8, 12, 16}) {
        const std::size_t n_grid = std::min<std::size_t>(gamma * half, n_max);
        if (n_grid == previous_n) break;
        previous_n = n_grid;
        const auto& g = Gauss01(n_grid);
        std::vector<Point2> grid;
        for (const auto& gs : g) {
            for (const auto& gr : g) {
                const double s = rBox[0] + gs[0] * (rBox[1] - rBox[0]);
                const double r = rBox[2] + gr[0] * (rBox[3] - rBox[2]);
                if (rInside(s, r)) grid.push_back({s, r});
            }
        }
        try_set(grid);
        if (rResidual >= strict_tolerance && !rExtraCandidates.empty()) {
            grid.insert(grid.end(), rExtraCandidates.begin(), rExtraCandidates.end());
            try_set(grid);
        }
        if (rResidual < strict_tolerance) return true;
    }
    return rResidual < tolerance;
}

} // namespace TrimmedCellIntegration
} // namespace Kratos
