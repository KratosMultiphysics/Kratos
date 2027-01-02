//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         SystemIdentificationApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes
#include <cmath>
#include <functional>
#include <sstream>
#include <utility>

// External includes

// Project includes
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/control/smooth_clamper.h"
#include "custom_utilities/filtering/filter_function.h"

// Include base h
#include "spatial_crowding_kernel.h"

namespace Kratos {

SpatialCrowdingKernel::SpatialCrowdingKernel(
    const DistanceMatrix& rDistanceMatrix,
    TensorAdaptor<double>::Pointer pCrowdingRadius,
    const std::string& rKernelFunctionType)
    : mNumberOfItems(rDistanceMatrix.GetNumberOfItems()),
      mpCrowdingRadius(pCrowdingRadius),
      mKernelFunctionType(rKernelFunctionType)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mpCrowdingRadius) << "CrowdingRadius TensorAdaptor pointer must not be null.\n";
    KRATOS_ERROR_IF(mpCrowdingRadius->Shape().size() != 1)
        << "CrowdingRadius TensorAdaptor must be 1D [ shape size = " << mpCrowdingRadius->Shape().size() << " ].\n";
    KRATOS_ERROR_IF(mpCrowdingRadius->Size() != mNumberOfItems)
        << "CrowdingRadius TensorAdaptor size mismatch [ expected = " << mNumberOfItems
        << ", given = " << mpCrowdingRadius->Size() << " ].\n";

    const auto radius_view = mpCrowdingRadius->ViewData();
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        const double radius = radius_view[i_sensor];
        KRATOS_ERROR_IF_NOT(std::isfinite(radius) && radius >= 0.0)
            << "CrowdingRadius entries must be finite and non-negative [ sensor index = " << i_sensor
            << ", crowding_radius = " << radius << " ].\n";
    }

    Build(rDistanceMatrix);

    KRATOS_CATCH("");
}

SpatialCrowdingKernel::IndexType SpatialCrowdingKernel::GetNumberOfItems() const
{
    return mNumberOfItems;
}

TensorAdaptor<double>::Pointer SpatialCrowdingKernel::GetCrowdingRadius() const
{
    return mpCrowdingRadius;
}

const std::string& SpatialCrowdingKernel::GetKernelFunctionType() const
{
    return mKernelFunctionType;
}

const std::vector<SpatialCrowdingKernel::IndexType>& SpatialCrowdingKernel::GetCrowdingNeighborOffsets() const
{
    return mCrowdingNeighborOffsets;
}

const std::vector<SpatialCrowdingKernel::IndexType>& SpatialCrowdingKernel::GetCrowdingNeighborIndices() const
{
    return mCrowdingNeighborIndices;
}

const std::vector<double>& SpatialCrowdingKernel::GetCrowdingNeighborWeights() const
{
    return mCrowdingNeighborWeights;
}

const std::vector<SpatialCrowdingKernel::IndexType>& SpatialCrowdingKernel::GetTransposeCrowdingNeighborOffsets() const
{
    return mTransposeCrowdingNeighborOffsets;
}

const std::vector<SpatialCrowdingKernel::IndexType>& SpatialCrowdingKernel::GetTransposeCrowdingNeighborIndices() const
{
    return mTransposeCrowdingNeighborIndices;
}

const std::vector<double>& SpatialCrowdingKernel::GetTransposeCrowdingNeighborWeights() const
{
    return mTransposeCrowdingNeighborWeights;
}

void SpatialCrowdingKernel::Build(const DistanceMatrix& rDistanceMatrix)
{
    // Construct kernel evaluator upfront to validate mKernelFunctionType even when mMaxCrowdingRadius == 0.
    std::function<double(const double, const double)> compute_kernel;
    if (mKernelFunctionType == "smooth_clamper") {
        SmoothClamper clamper(0.0, 1.0);
        compute_kernel = [clamper](const double Radius, const double Distance) {
            return (Distance < Radius) ? clamper.ProjectForward(1.0 - Distance / Radius) : 0.0;
        };
    } else {
        FilterFunction filter_function(mKernelFunctionType);
        compute_kernel = [filter_function](const double Radius, const double Distance) {
            return (Distance < Radius) ? filter_function.ComputeWeight(Radius, Distance) : 0.0;
        };
    }

    mCrowdingNeighborOffsets.assign(mNumberOfItems + 1, 0);
    mTransposeCrowdingNeighborOffsets.assign(mNumberOfItems + 1, 0);

    // Collect off-diagonal neighbors (j_sensor != i_sensor) within per-sensor crowding radius in parallel.
    const auto radius_view = mpCrowdingRadius->ViewData();
    std::vector<std::vector<std::pair<IndexType, double>>> rows(mNumberOfItems);
    IndexPartition<IndexType>(mNumberOfItems).for_each([&](const auto i_sensor) {
        const double radius = radius_view[i_sensor];
        if (radius <= 0.0) {
            return;
        }
        auto& r_row = rows[i_sensor];
        for (IndexType j_sensor = 0; j_sensor < mNumberOfItems; ++j_sensor) {
            // Enforce zero diagonal (K_ii = 0) so sensors do not self-discount.
            if (j_sensor == i_sensor) {
                continue;
            }
            const double d = rDistanceMatrix.GetDistance(i_sensor, j_sensor);
            if (d < radius) {
                const double w = compute_kernel(radius, d);
                if (w > 0.0) {
                    r_row.emplace_back(j_sensor, w);
                }
            }
        }
    });

    // Build forward CSR offsets and count transpose column nonzeros.
    std::vector<IndexType> transpose_counts(mNumberOfItems, 0);
    IndexType total_nnz = 0;
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        mCrowdingNeighborOffsets[i_sensor] = total_nnz;
        total_nnz += rows[i_sensor].size();
        for (const auto& [col, weight] : rows[i_sensor]) {
            ++transpose_counts[col];
        }
    }
    mCrowdingNeighborOffsets[mNumberOfItems] = total_nnz;

    // Flatten forward CSR indices and weights.
    mCrowdingNeighborIndices.reserve(total_nnz);
    mCrowdingNeighborWeights.reserve(total_nnz);
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        for (const auto& [col, weight] : rows[i_sensor]) {
            mCrowdingNeighborIndices.push_back(col);
            mCrowdingNeighborWeights.push_back(weight);
        }
    }

    // Build transpose CSR offsets and scatter entries (ascending i_sensor preserves sorted column indices).
    IndexType transpose_nnz = 0;
    for (IndexType j_sensor = 0; j_sensor < mNumberOfItems; ++j_sensor) {
        mTransposeCrowdingNeighborOffsets[j_sensor] = transpose_nnz;
        transpose_nnz += transpose_counts[j_sensor];
    }
    mTransposeCrowdingNeighborOffsets[mNumberOfItems] = transpose_nnz;

    mTransposeCrowdingNeighborIndices.resize(total_nnz);
    mTransposeCrowdingNeighborWeights.resize(total_nnz);
    std::vector<IndexType> transpose_write_pos = mTransposeCrowdingNeighborOffsets;
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        for (const auto& [col, weight] : rows[i_sensor]) {
            const IndexType pos = transpose_write_pos[col]++;
            mTransposeCrowdingNeighborIndices[pos] = i_sensor;
            mTransposeCrowdingNeighborWeights[pos] = weight;
        }
    }
}

std::string SpatialCrowdingKernel::Info() const
{
    return "SpatialCrowdingKernel";
}

void SpatialCrowdingKernel::PrintInfo(std::ostream& rOStream) const
{
    rOStream << Info();
}

void SpatialCrowdingKernel::PrintData(std::ostream& rOStream) const
{
    rOStream << "Number of items: " << mNumberOfItems
             << ", Kernel type: " << mKernelFunctionType
             << ", Non-zeros: " << mCrowdingNeighborWeights.size();
}

} /* namespace Kratos.*/
