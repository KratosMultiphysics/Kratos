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

// Application includes
#include "custom_utilities/distance_matrix.h"

namespace Kratos {
///@name Kratos Classes
///@{

/**
 * @class SpatialCrowdingKernel
 * @brief Precomputes and stores a sparse CSR spatial crowding kernel K_{il} = K(d_{il}).
 * @details Stores off-diagonal neighbor offsets, indices, and weights for pairs with d_{il} < R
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
     * @brief Builds the sparse CSR spatial crowding kernel from a pairwise distance matrix.
     * @param rDistanceMatrix Symmetric pairwise sensor distance matrix.
     * @param CrowdingRadius Spatial cutoff radius R >= 0.
     * @param rKernelFunctionType Radial kernel type ("smooth_clamper" or FilterFunction name).
     */
    SpatialCrowdingKernel(
        const DistanceMatrix& rDistanceMatrix,
        const double CrowdingRadius,
        const std::string& rKernelFunctionType = "linear");

    ///@}
    ///@name Public operations
    ///@{

    IndexType GetNumberOfItems() const;

    double GetCrowdingRadius() const;

    const std::string& GetKernelFunctionType() const;

    const std::vector<IndexType>& GetCrowdingNeighborOffsets() const;

    const std::vector<IndexType>& GetCrowdingNeighborIndices() const;

    const std::vector<double>& GetCrowdingNeighborWeights() const;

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

    double mCrowdingRadius;

    std::string mKernelFunctionType;

    std::vector<IndexType> mCrowdingNeighborOffsets; /// CSR start/end offsets per sensor.

    std::vector<IndexType> mCrowdingNeighborIndices; /// Neighbor sensor indices (excluding self) within crowding radius.

    std::vector<double> mCrowdingNeighborWeights; /// Spatial crowding weights K_{il} = K(d_{il}) per neighbor.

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
