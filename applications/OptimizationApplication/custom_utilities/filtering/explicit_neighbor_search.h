//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

#pragma once

// System includes
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

// External includes
#include "nanoflann/include/nanoflann.hpp"

// Project includes
#include "includes/model_part.h"

// Application includes
#include "filter_utils.h"

namespace Kratos
{

///@name Kratos Classes
///@{

template<class TContainerType>
class KRATOS_API(OPTIMIZATION_APPLICATION) ExplicitNeighborSearch
{
public:
    ///@name Type definitions
    ///@{

    using EntityType = typename TContainerType::value_type;

    using EntityPointerType = typename EntityType::Pointer;

    using PointerVectorType = std::vector<EntityPointerType>;

    using ThreadLocalStorageType = NanoFlannKDTreeThreadLocalStorage<PointerVectorType>;

    /// Pointer definition of ExplicitNeighborSearch
    KRATOS_CLASS_POINTER_DEFINITION(ExplicitNeighborSearch);

    ///@}
    ///@name Life Cycle
    ///@{

    virtual ~ExplicitNeighborSearch() = default;

    ///@}
    ///@name Operations
    ///@{

    virtual void Update(
        const ModelPart& rModelPart,
        const TContainerType& rContainer) = 0;

    virtual void Search(
        const IndexType Index,
        const double Radius,
        ThreadLocalStorageType& rTLS) const = 0;

    virtual void Release() = 0;

    ///@}
};

template<class TContainerType>
class KRATOS_API(OPTIMIZATION_APPLICATION) EuclideanNeighborSearch : public ExplicitNeighborSearch<TContainerType>
{
public:
    ///@name Type definitions
    ///@{

    using BaseType = ExplicitNeighborSearch<TContainerType>;

    using typename BaseType::EntityPointerType;

    using typename BaseType::PointerVectorType;

    using typename BaseType::ThreadLocalStorageType;

    using PositionAdapter = NanoFlannSingleContainerPositionAdapter<TContainerType>;

    using DistanceMetricType = typename nanoflann::metric_L2_Simple::traits<double, PositionAdapter>::distance_t;

    using KDTreeIndexType = nanoflann::KDTreeSingleIndexAdaptor<DistanceMetricType, PositionAdapter, 3>;

    ///@}
    ///@name Life Cycle
    ///@{

    explicit EuclideanNeighborSearch(const IndexType MaxLeafSize = 10);

    ///@}
    ///@name Operations
    ///@{

    void Update(
        const ModelPart& rModelPart,
        const TContainerType& rContainer) override;

    void Search(
        const IndexType Index,
        const double Radius,
        ThreadLocalStorageType& rTLS) const override;

    void Release() override;

    ///@}
private:
    ///@name Private member variables
    ///@{

    const TContainerType* mpContainer = nullptr;

    IndexType mLeafMaxSize;

    std::unique_ptr<PositionAdapter> mpAdapter;

    std::unique_ptr<KDTreeIndexType> mpKDTreeIndex;

    ///@}
};

template<class TContainerType>
class KRATOS_API(OPTIMIZATION_APPLICATION) TopologicalNeighborSearch : public ExplicitNeighborSearch<TContainerType>
{
public:
    ///@name Type definitions
    ///@{

    using BaseType = ExplicitNeighborSearch<TContainerType>;

    using typename BaseType::EntityPointerType;

    using typename BaseType::PointerVectorType;

    using typename BaseType::ThreadLocalStorageType;

    ///@}
    ///@name Life Cycle
    ///@{

    TopologicalNeighborSearch() = default;

    ///@}
    ///@name Operations
    ///@{

    void Update(
        const ModelPart& rModelPart,
        const TContainerType& rContainer) override;

    void Search(
        const IndexType Index,
        const double Radius,
        ThreadLocalStorageType& rTLS) const override;

    void Release() override;

    ///@}
private:
    ///@name Private member variables
    ///@{

    const ModelPart* mpModelPart = nullptr;

    const TContainerType* mpContainer = nullptr;

    std::vector<array_1d<double, 3>> mPositions;

    std::vector<IndexType> mNodeEntityRowPtr;

    std::vector<IndexType> mNodeEntityIndices;

    std::vector<IndexType> mEntityNodeRowPtr;

    std::vector<IndexType> mEntityNodeIndices;

    std::size_t mTopologyHash = 0;

    bool mIsTopologyBuilt = false;

    ///@}
    ///@name Private operations
    ///@{

    std::size_t ComputeTopologyHash(
        const ModelPart& rModelPart,
        const TContainerType& rContainer) const;

    ///@}
};

///@}

} // namespace Kratos
