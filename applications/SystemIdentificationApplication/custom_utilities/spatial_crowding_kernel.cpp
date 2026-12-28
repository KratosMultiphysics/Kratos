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
    const double CrowdingRadius,
    const std::string& rKernelFunctionType)
    : mNumberOfItems(rDistanceMatrix.GetNumberOfItems()),
      mCrowdingRadius(CrowdingRadius),
      mKernelFunctionType(rKernelFunctionType)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mCrowdingRadius < 0.0)
        << "CrowdingRadius must be non-negative [ crowding_radius = " << mCrowdingRadius << " ].\n";

    Build(rDistanceMatrix);

    KRATOS_CATCH("");
}

SpatialCrowdingKernel::IndexType SpatialCrowdingKernel::GetNumberOfItems() const
{
    return mNumberOfItems;
}

double SpatialCrowdingKernel::GetCrowdingRadius() const
{
    return mCrowdingRadius;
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

void SpatialCrowdingKernel::Build(const DistanceMatrix& rDistanceMatrix)
{
    // Construct kernel evaluator upfront to validate mKernelFunctionType even when mCrowdingRadius == 0.
    std::function<double(const double)> compute_kernel;
    if (mKernelFunctionType == "smooth_clamper") {
        SmoothClamper clamper(0.0, 1.0);
        const double radius = mCrowdingRadius;
        compute_kernel = [clamper, radius](const double Distance) {
            return (Distance < radius) ? clamper.ProjectForward(1.0 - Distance / radius) : 0.0;
        };
    } else {
        FilterFunction filter_function(mKernelFunctionType);
        const double radius = mCrowdingRadius;
        compute_kernel = [filter_function, radius](const double Distance) {
            return (Distance < radius) ? filter_function.ComputeWeight(radius, Distance) : 0.0;
        };
    }

    mCrowdingNeighborOffsets.assign(mNumberOfItems + 1, 0);
    if (mCrowdingRadius <= 0.0) {
        return;
    }

    // Collect off-diagonal neighbors (j_sensor != i_sensor) within crowding radius in parallel.
    std::vector<std::vector<std::pair<IndexType, double>>> rows(mNumberOfItems);
    IndexPartition<IndexType>(mNumberOfItems).for_each([&](const auto i_sensor) {
        auto& r_row = rows[i_sensor];
        for (IndexType j_sensor = 0; j_sensor < mNumberOfItems; ++j_sensor) {
            // Enforce zero diagonal (K_ii = 0) so sensors do not self-discount.
            if (j_sensor == i_sensor) {
                continue;
            }
            const double d = rDistanceMatrix.GetDistance(i_sensor, j_sensor);
            if (d < mCrowdingRadius) {
                const double w = compute_kernel(d);
                if (w > 0.0) {
                    r_row.emplace_back(j_sensor, w);
                }
            }
        }
    });

    // Build CSR offsets via prefix sum of per-row nonzeros.
    IndexType total_nnz = 0;
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        mCrowdingNeighborOffsets[i_sensor] = total_nnz;
        total_nnz += rows[i_sensor].size();
    }
    mCrowdingNeighborOffsets[mNumberOfItems] = total_nnz;

    // Flatten neighbor indices and weights into contiguous CSR arrays.
    mCrowdingNeighborIndices.reserve(total_nnz);
    mCrowdingNeighborWeights.reserve(total_nnz);
    for (IndexType i_sensor = 0; i_sensor < mNumberOfItems; ++i_sensor) {
        for (const auto& [col, weight] : rows[i_sensor]) {
            mCrowdingNeighborIndices.push_back(col);
            mCrowdingNeighborWeights.push_back(weight);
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
             << ", Crowding radius: " << mCrowdingRadius
             << ", Kernel type: " << mKernelFunctionType
             << ", Non-zeros: " << mCrowdingNeighborWeights.size();
}

} /* namespace Kratos.*/
