//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//

// System includes
#include <algorithm>
#include <string>
#include <vector>

// External includes
#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV
#include <opensubdiv/far/patchMap.h>
#include <opensubdiv/far/patchTable.h>
#include <opensubdiv/far/patchTableFactory.h>
#include <opensubdiv/far/stencilTable.h>
#include <opensubdiv/far/stencilTableFactory.h>
#include <opensubdiv/far/topologyDescriptor.h>
#include <opensubdiv/far/topologyRefiner.h>
#include <opensubdiv/sdc/options.h>
#include <opensubdiv/version.h>
#endif

// Project includes
#include "includes/define.h"

// Application includes
#include "catmull_clark_limit_core.h"

namespace Kratos {

#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV

namespace CatmullClarkLimitCoreHelperUtilities {

namespace Far = OpenSubdiv::Far;
namespace Sdc = OpenSubdiv::Sdc;

using TopologyDescriptor = Far::TopologyDescriptor;
using TopologyRefinerFactory = Far::TopologyRefinerFactory<TopologyDescriptor>;

/// CSR copy of a stencil table. Does not use StencilTable::GetStencil, which needs the offsets to be generated.
CatmullClarkLimitCore::StencilData PackStencilTable(
    const Far::StencilTable& rTable,
    const std::string& rName)
{
    CatmullClarkLimitCore::StencilData result;

    const auto& r_sizes = rTable.GetSizes();
    const auto& r_offsets = rTable.GetOffsets();
    const auto& r_indices = rTable.GetControlIndices();
    const auto& r_weights = rTable.GetWeights();

    const std::size_t number_of_stencils = r_sizes.size();
    const bool have_offsets = (r_offsets.size() == number_of_stencils);

    long running_start = 0; // start of the next stencil if the offsets are not available
    for (std::size_t i = 0; i < number_of_stencils; ++i) {
        const long start = have_offsets ? static_cast<long>(r_offsets[i]) : running_start;
        const long end = start + r_sizes[i];
        running_start = end;

        KRATOS_ERROR_IF(start < 0 || end > static_cast<long>(r_indices.size()) || end > static_cast<long>(r_weights.size()))
            << "Stencil table \"" << rName << "\" is inconsistent: stencil " << i << " needs [" << start << ", " << end
            << ") but indices = " << r_indices.size() << ", weights = " << r_weights.size()
            << ", offsets = " << r_offsets.size() << ", sizes = " << number_of_stencils << ".\n";

        for (long k = start; k < end; ++k) {
            result.Indices.push_back(r_indices[k]);
            result.Weights.push_back(static_cast<double>(r_weights[k]));
        }
        result.Indptr.push_back(static_cast<int>(result.Indices.size()));
    }
    result.NumberOfStencils = static_cast<int>(number_of_stencils);
    return result;
}

Sdc::Options::VtxBoundaryInterpolation GetBoundaryInterpolation(const std::string& rName)
{
    if (rName == "none") {
        return Sdc::Options::VTX_BOUNDARY_NONE;
    } else if (rName == "edge_only") {
        return Sdc::Options::VTX_BOUNDARY_EDGE_ONLY;
    } else if (rName == "edge_and_corner") {
        return Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER;
    }
    KRATOS_ERROR << "Unsupported boundary interpolation \"" << rName << "\". Supported are: none, edge_only, edge_and_corner.\n";
}

} // namespace CatmullClarkLimitCoreHelperUtilities

struct CatmullClarkLimitCore::Impl
{
    int mNumberOfControlVertices = 0;
    int mNumberOfPtexFaces = 0;
    StencilData mRefinementStencils;
    StencilData mLocalPointStencils;

    std::unique_ptr<OpenSubdiv::Far::TopologyRefiner> mpRefiner;
    std::unique_ptr<const OpenSubdiv::Far::PatchTable> mpPatchTable;
    std::unique_ptr<const OpenSubdiv::Far::PatchMap> mpPatchMap;
};

#else

// OpenSubdiv is not compiled in
struct CatmullClarkLimitCore::Impl
{
    StencilData mEmpty;
};

#endif

CatmullClarkLimitCore::CatmullClarkLimitCore(
    const std::vector<int>& rFaceVertexCounts,
    const std::vector<int>& rFaceVertexIndices,
    const int NumberOfVertices,
    const std::vector<int>& rCreaseVertexPairs,
    const std::vector<double>& rCreaseWeights,
    const std::string& rBoundaryInterpolation,
    const int IsolationLevel)
    : mpImpl(new Impl())
{
    KRATOS_TRY

#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV

    namespace utils = CatmullClarkLimitCoreHelperUtilities;
    namespace Far = OpenSubdiv::Far;
    namespace Sdc = OpenSubdiv::Sdc;

    KRATOS_ERROR_IF(rFaceVertexCounts.empty()) << "The control polygon has no faces.\n";
    KRATOS_ERROR_IF(IsolationLevel < 1 || IsolationLevel > 10) << "Isolation level must be in [1, 10]. [ isolation level = " << IsolationLevel << " ].\n";
    KRATOS_ERROR_IF(rCreaseVertexPairs.size() != 2 * rCreaseWeights.size())
        << "Crease data mismatch: expected 2 vertex indices per crease weight. [ number of vertex indices = "
        << rCreaseVertexPairs.size() << ", number of weights = " << rCreaseWeights.size() << " ].\n";

    long expected_number_of_indices = 0;
    for (const int count : rFaceVertexCounts) {
        KRATOS_ERROR_IF(count < 3) << "Control faces need at least 3 vertices.\n";
        expected_number_of_indices += count;
    }
    KRATOS_ERROR_IF(expected_number_of_indices != static_cast<long>(rFaceVertexIndices.size()))
        << "The face vertex indices do not match the face vertex counts. [ sum of counts = " << expected_number_of_indices
        << ", number of indices = " << rFaceVertexIndices.size() << " ].\n";
    for (const int index : rFaceVertexIndices) {
        KRATOS_ERROR_IF(index < 0 || index >= NumberOfVertices)
            << "Face vertex index out of range. [ index = " << index << ", number of vertices = " << NumberOfVertices << " ].\n";
    }

    Sdc::Options sdc_options;
    sdc_options.SetVtxBoundaryInterpolation(utils::GetBoundaryInterpolation(rBoundaryInterpolation));

    // OpenSubdiv's descriptor needs non-const pointers and float crease weights
    std::vector<int> counts(rFaceVertexCounts);
    std::vector<int> indices(rFaceVertexIndices);
    std::vector<int> crease_pairs(rCreaseVertexPairs);
    std::vector<float> crease_weights(rCreaseWeights.begin(), rCreaseWeights.end());

    utils::TopologyDescriptor descriptor;
    descriptor.numVertices = NumberOfVertices;
    descriptor.numFaces = static_cast<int>(counts.size());
    descriptor.numVertsPerFace = counts.data();
    descriptor.vertIndicesPerFace = indices.data();
    descriptor.numCreases = static_cast<int>(crease_weights.size());
    descriptor.creaseVertexIndexPairs = crease_pairs.empty() ? nullptr : crease_pairs.data();
    descriptor.creaseWeights = crease_weights.empty() ? nullptr : crease_weights.data();

    Far::TopologyRefiner* p_refiner = utils::TopologyRefinerFactory::Create(descriptor, utils::TopologyRefinerFactory::Options(Sdc::SCHEME_CATMARK, sdc_options));
    KRATOS_ERROR_IF(p_refiner == nullptr) << "OpenSubdiv could not create the topology refiner. Is the control polygon manifold with consistent face orientation?\n";
    mpImpl->mpRefiner.reset(p_refiner);
    mpImpl->mpRefiner->RefineAdaptive(Far::TopologyRefiner::AdaptiveOptions(IsolationLevel));
    mpImpl->mNumberOfControlVertices = NumberOfVertices;

    // stencils of the refined points (all levels are needed for adaptive patches)
    Far::StencilTableFactory::Options stencil_options;
    stencil_options.generateOffsets = true;
    stencil_options.generateIntermediateLevels = true;
    const std::unique_ptr<const Far::StencilTable> p_stencils(Far::StencilTableFactory::Create(*mpImpl->mpRefiner, stencil_options));
    mpImpl->mRefinementStencils = utils::PackStencilTable(*p_stencils, "refinement");

    // patches: Gregory basis end caps at extraordinary vertices
    Far::PatchTableFactory::Options patch_options(IsolationLevel);
    patch_options.SetEndCapType(Far::PatchTableFactory::Options::ENDCAP_GREGORY_BASIS);
    mpImpl->mpPatchTable.reset(Far::PatchTableFactory::Create(*mpImpl->mpRefiner, patch_options));
    mpImpl->mpPatchMap.reset(new Far::PatchMap(*mpImpl->mpPatchTable));

    if (const Far::StencilTable* p_local = mpImpl->mpPatchTable->GetLocalPointStencilTable()) {
        mpImpl->mLocalPointStencils = utils::PackStencilTable(*p_local, "local points");
    }
    mpImpl->mNumberOfPtexFaces = mpImpl->mpPatchTable->GetNumPtexFaces();

#else

    KRATOS_ERROR << "CatmullClarkLimitCore requires OpenSubdiv. The OptimizationApplication was compiled with "
                 << "OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=OFF. See custom_external_libraries/README.md.\n";
    (void)rFaceVertexCounts; (void)rFaceVertexIndices; (void)NumberOfVertices; (void)rCreaseVertexPairs;
    (void)rCreaseWeights; (void)rBoundaryInterpolation; (void)IsolationLevel;

#endif

    KRATOS_CATCH("");
}

CatmullClarkLimitCore::~CatmullClarkLimitCore() = default;

bool CatmullClarkLimitCore::IsAvailable()
{
#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV
    return true;
#else
    return false;
#endif
}

std::string CatmullClarkLimitCore::GetOpenSubdivVersion()
{
#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV
    return std::to_string(OPENSUBDIV_VERSION_MAJOR) + "." + std::to_string(OPENSUBDIV_VERSION_MINOR) + "." + std::to_string(OPENSUBDIV_VERSION_PATCH);
#else
    return "";
#endif
}

#ifdef OPTIMIZATION_APPLICATION_WITH_OPENSUBDIV

int CatmullClarkLimitCore::GetNumberOfControlVertices() const
{
    return mpImpl->mNumberOfControlVertices;
}

int CatmullClarkLimitCore::GetNumberOfPtexFaces() const
{
    return mpImpl->mNumberOfPtexFaces;
}

int CatmullClarkLimitCore::GetNumberOfPoints() const
{
    return mpImpl->mNumberOfControlVertices + mpImpl->mRefinementStencils.NumberOfStencils + mpImpl->mLocalPointStencils.NumberOfStencils;
}

const CatmullClarkLimitCore::StencilData& CatmullClarkLimitCore::GetRefinementStencils() const
{
    return mpImpl->mRefinementStencils;
}

const CatmullClarkLimitCore::StencilData& CatmullClarkLimitCore::GetLocalPointStencils() const
{
    return mpImpl->mLocalPointStencils;
}

CatmullClarkLimitCore::BasisData CatmullClarkLimitCore::EvaluateBasis(
    const std::vector<int>& rPtexFaces,
    const std::vector<double>& rS,
    const std::vector<double>& rT) const
{
    KRATOS_TRY

    namespace Far = OpenSubdiv::Far;

    const std::size_t number_of_locations = rPtexFaces.size();
    KRATOS_ERROR_IF(rS.size() != number_of_locations || rT.size() != number_of_locations)
        << "Size mismatch of ptex faces, s and t. [ ptex faces = " << number_of_locations << ", s = " << rS.size() << ", t = " << rT.size() << " ].\n";

    BasisData result;
    result.Indptr.assign(1, 0);
    std::vector<float> w(64), w_s(64), w_t(64);

    for (std::size_t i = 0; i < number_of_locations; ++i) {
        const int ptex = rPtexFaces[i];
        KRATOS_ERROR_IF(ptex < 0 || ptex >= mpImpl->mNumberOfPtexFaces)
            << "Ptex face index out of range. [ ptex face = " << ptex << ", number of ptex faces = " << mpImpl->mNumberOfPtexFaces << " ].\n";

        const float s = static_cast<float>(std::min(1.0, std::max(0.0, rS[i])));
        const float t = static_cast<float>(std::min(1.0, std::max(0.0, rT[i])));

        const Far::PatchTable::PatchHandle* p_handle = mpImpl->mpPatchMap->FindPatch(ptex, s, t);
        KRATOS_ERROR_IF(p_handle == nullptr) << "OpenSubdiv found no patch at ptex face " << ptex << " (hole or invalid face).\n";

        const Far::ConstIndexArray points = mpImpl->mpPatchTable->GetPatchVertices(*p_handle);
        if (static_cast<std::size_t>(points.size()) > w.size()) {
            w.resize(points.size());
            w_s.resize(points.size());
            w_t.resize(points.size());
        }
        mpImpl->mpPatchTable->EvaluateBasis(*p_handle, s, t, w.data(), w_s.data(), w_t.data());

        for (int k = 0; k < points.size(); ++k) {
            result.Indices.push_back(points[k]);
            result.Weights.push_back(static_cast<double>(w[k]));
            result.WeightsU.push_back(static_cast<double>(w_s[k]));
            result.WeightsV.push_back(static_cast<double>(w_t[k]));
        }
        result.Indptr.push_back(static_cast<int>(result.Indices.size()));
    }

    return result;

    KRATOS_CATCH("");
}

#else

int CatmullClarkLimitCore::GetNumberOfControlVertices() const { return 0; }
int CatmullClarkLimitCore::GetNumberOfPtexFaces() const { return 0; }
int CatmullClarkLimitCore::GetNumberOfPoints() const { return 0; }
const CatmullClarkLimitCore::StencilData& CatmullClarkLimitCore::GetRefinementStencils() const { return mpImpl->mEmpty; }
const CatmullClarkLimitCore::StencilData& CatmullClarkLimitCore::GetLocalPointStencils() const { return mpImpl->mEmpty; }
CatmullClarkLimitCore::BasisData CatmullClarkLimitCore::EvaluateBasis(const std::vector<int>&, const std::vector<double>&, const std::vector<double>&) const
{
    KRATOS_ERROR << "CatmullClarkLimitCore requires OpenSubdiv (OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=ON).\n";
}

#endif

} // namespace Kratos
