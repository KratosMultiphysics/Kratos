//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//

#pragma once

// System includes
#include <memory>
#include <string>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"

// Application includes

namespace Kratos {
///@name Kratos Classes
///@{

/**
 * @brief Limit surface evaluation of a Catmull-Clark control polygon (OpenSubdiv, Far API)
 *
 * Evaluates the basis of the limit surface at (ptex face, s, t) locations. Every evaluation returns weights over
 * the "points" of the adaptive patch table. They are numbered
 *
 *      [ control vertices | refined vertices (all levels) | local points ]
 *
 * and the stencils of the refined and the local points are available, so that the caller can compose the weights
 * over the control vertices only (limit position  X = sum_j N_j(s,t) C_j,  tangents with the derivative weights).
 *
 * Only OpenSubdiv's Sdc/Vtr/Far parts are used. OpenSubdiv headers are NOT exposed (pimpl), so including this
 * header requires no OpenSubdiv include path. If the application is built with
 * OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=OFF, IsAvailable() returns false and the constructor throws.
 *
 * Notes
 *  - OpenSubdiv computes weights in single precision; they are returned as double.
 *  - Faces with n != 4 vertices are split into n ptex faces by OpenSubdiv (see GetNumberOfPtexFaces).
 *  - EvaluateBasis is const and thread safe.
 */
class KRATOS_API(OPTIMIZATION_APPLICATION) CatmullClarkLimitCore
{
public:
    ///@name Type definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(CatmullClarkLimitCore);

    /// Stencils in CSR format: stencil i has entries [Indptr[i], Indptr[i+1]) of Indices and Weights.
    struct StencilData
    {
        int NumberOfStencils = 0;
        std::vector<int> Indptr{0};
        std::vector<int> Indices;
        std::vector<double> Weights;
    };

    /// Basis of all evaluation locations in CSR format over the combined point numbering.
    struct BasisData
    {
        std::vector<int> Indptr{0};
        std::vector<int> Indices;
        std::vector<double> Weights;      /// position
        std::vector<double> WeightsU;     /// derivative w.r.t. s
        std::vector<double> WeightsV;     /// derivative w.r.t. t
    };

    ///@}
    ///@name Life cycle
    ///@{

    /**
     * @param rFaceVertexCounts         number of vertices of each control face
     * @param rFaceVertexIndices        control vertex indices of all faces, concatenated (0 based)
     * @param NumberOfVertices          number of control vertices
     * @param rCreaseVertexPairs        2 vertex indices per crease edge (may be empty)
     * @param rCreaseWeights            sharpness per crease edge (may be empty; >= 10 is infinitely sharp)
     * @param rBoundaryInterpolation    "none" | "edge_only" | "edge_and_corner"
     * @param IsolationLevel            adaptive refinement depth for the patch construction (3 is a good default)
     */
    CatmullClarkLimitCore(
        const std::vector<int>& rFaceVertexCounts,
        const std::vector<int>& rFaceVertexIndices,
        const int NumberOfVertices,
        const std::vector<int>& rCreaseVertexPairs,
        const std::vector<double>& rCreaseWeights,
        const std::string& rBoundaryInterpolation,
        const int IsolationLevel);

    ~CatmullClarkLimitCore();

    CatmullClarkLimitCore(const CatmullClarkLimitCore&) = delete;
    CatmullClarkLimitCore& operator=(const CatmullClarkLimitCore&) = delete;

    ///@}
    ///@name Operations
    ///@{

    /// True if the application was compiled with OpenSubdiv.
    static bool IsAvailable();

    /// Version string of the OpenSubdiv library compiled into the application, empty if not available.
    static std::string GetOpenSubdivVersion();

    int GetNumberOfControlVertices() const;

    int GetNumberOfPtexFaces() const;

    /// Control + refined + local points.
    int GetNumberOfPoints() const;

    /// Stencils expressing the refined points with the control vertices.
    const StencilData& GetRefinementStencils() const;

    /// Stencils expressing the local points with the control + refined points (may be empty).
    const StencilData& GetLocalPointStencils() const;

    /**
     * @brief Basis of the patches at the given ptex locations (s, t clamped to [0, 1]).
     */
    BasisData EvaluateBasis(
        const std::vector<int>& rPtexFaces,
        const std::vector<double>& rS,
        const std::vector<double>& rT) const;

    ///@}

private:
    ///@name Private classes
    ///@{

    struct Impl;

    ///@}
    ///@name Member Variables
    ///@{

    std::unique_ptr<Impl> mpImpl;

    ///@}
}; // Class CatmullClarkLimitCore

///@}

} // namespace Kratos
