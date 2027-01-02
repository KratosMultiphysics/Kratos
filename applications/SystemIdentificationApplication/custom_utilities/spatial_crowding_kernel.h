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

#pragma once

// System includes
#include <ostream>
#include <string>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"
#include "tensor_adaptors/tensor_adaptor.h"

// Application includes
#include "custom_utilities/distance_matrix.h"

namespace Kratos {
///@name Kratos Classes
///@{

/**
 * @class SpatialCrowdingKernel
 * @brief Precomputes and stores a sparse CSR spatial crowding kernel K_{il} = K(R_i, d_{il}).
 * @details Stores off-diagonal forward (K) and transpose (K^T) CSR arrays for pairs with d_{il} < R_i
 *          so multiple sensor localization responses can share one kernel instance.
 */
class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) SpatialCrowdingKernel
{
public:
    ///@name Type definitions
    ///@{

    using IndexType = std::size_t;

    KRATOS_CLASS_POINTER_DEFINITION(SpatialCrowdingKernel);

    ///@}
    ///@name Life cycle
    ///@{

    /**
     * @brief Builds the sparse CSR spatial crowding kernel using per-sensor cutoff radii.
     * @param rDistanceMatrix Symmetric pairwise sensor distance matrix.
     * @param pCrowdingRadius 1D nodal tensor adaptor of per-sensor cutoff radii R_i >= 0.
     * @param rKernelFunctionType Radial kernel type ("smooth_clamper" or FilterFunction name).
     */
    SpatialCrowdingKernel(
        const DistanceMatrix& rDistanceMatrix,
        TensorAdaptor<double>::Pointer pCrowdingRadius,
        const std::string& rKernelFunctionType = "linear");

    ///@}
    ///@name Public operations
    ///@{

    IndexType GetNumberOfItems() const;

    TensorAdaptor<double>::Pointer GetCrowdingRadius() const;

    const std::string& GetKernelFunctionType() const;

    const std::vector<IndexType>& GetCrowdingNeighborOffsets() const;

    const std::vector<IndexType>& GetCrowdingNeighborIndices() const;

    const std::vector<double>& GetCrowdingNeighborWeights() const;

    const std::vector<IndexType>& GetTransposeCrowdingNeighborOffsets() const;

    const std::vector<IndexType>& GetTransposeCrowdingNeighborIndices() const;

    const std::vector<double>& GetTransposeCrowdingNeighborWeights() const;

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const;

    void PrintInfo(std::ostream& rOStream) const;

    void PrintData(std::ostream& rOStream) const;

    ///@}

private:
    ///@name Private member variables
    ///@{

    IndexType mNumberOfItems;

    TensorAdaptor<double>::Pointer mpCrowdingRadius; /// Cutoff radius R_i per sensor.

    std::string mKernelFunctionType;

    std::vector<IndexType> mCrowdingNeighborOffsets; /// CSR start/end offsets per sensor.

    std::vector<IndexType> mCrowdingNeighborIndices; /// Neighbor sensor indices (excluding self) within crowding radius.

    std::vector<double> mCrowdingNeighborWeights; /// Spatial crowding weights K_{il} = K(R_i, d_{il}) per neighbor.

    std::vector<IndexType> mTransposeCrowdingNeighborOffsets; /// Transpose CSR start/end offsets per column sensor j.

    std::vector<IndexType> mTransposeCrowdingNeighborIndices; /// Transpose CSR row indices i where K_{ij} > 0.

    std::vector<double> mTransposeCrowdingNeighborWeights; /// Transpose CSR weights K_{ij} for K^T matvec.

    ///@}
    ///@name Private operations
    ///@{

    void Build(const DistanceMatrix& rDistanceMatrix);

    ///@}
};

///@} // Kratos Classes

inline std::ostream& operator<<(
    std::ostream& rOStream,
    const SpatialCrowdingKernel& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);
    return rOStream;
}

} /* namespace Kratos.*/
