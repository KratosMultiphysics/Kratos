//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//
//  Main authors:    Baumgaertner Daniel
//                   Aditya Ghantasala
//                   Suneth Warnakulasuriya
//

#pragma once

// System includes
#include <string>

// External includes
#include "nanoflann/include/nanoflann.hpp"

// Project includes
#include "includes/model_part.h"
#include "includes/default_interface.h"
#include "tensor_adaptors/tensor_adaptor.h"

// Application includes
#include "filter_function.h"
#include "explicit_damping.h"
#include "filter_utils.h"

namespace Kratos {

///@name Kratos Classes
///@{

template<class TContainerType>
class KRATOS_API(OPTIMIZATION_APPLICATION) ExplicitFilterUtils
{
public:
    ///@name Type definitions
    ///@{

    /// Pointer definition of ContainerMapper
    KRATOS_CLASS_POINTER_DEFINITION(ExplicitFilterUtils);

    ///@}
    ///@name Nanoflann KD Tree type definitions
    ///@{

    using PositionAdapter = NanoFlannSingleContainerPositionAdapter<TContainerType>;

    using ResultVectorType = typename PositionAdapter::ResultVectorType;

    using PointerVectorType = typename PositionAdapter::PointerVectorType;

    using DistanceMetricType = typename nanoflann::metric_L2_Simple::traits<double, PositionAdapter>::distance_t;

    using KDTreeIndexType = nanoflann::KDTreeSingleIndexAdaptor<DistanceMetricType, PositionAdapter, 3>;

    using KDTreeThreadLocalStorage = NanoFlannKDTreeThreadLocalStorage<PointerVectorType>;

    ///@}
    ///@name LifeCycle
    ///@{

    /**
     * @brief Construct a new Explicit Filter Utils object
     * @param rModelPart            Model part whose nodes, conditions or elements (TContainerType) are filtered.
     * @param rKernelFunctionType   Filter kernel function type (e.g. "linear", "gaussian").
     * @param MaxLeafSize           Max leaf size of the KD tree.
     * @param EchoLevel             Echo level.
     * @param ExactGradient         If true, uses unit entity weights (exact gradient): every entity gets unit weight
     *                              instead of its (nodal) domain size. Valid for all container types; needed for
     *                              zero-measure entities such as point conditions.
     * @param StoreFilterMatrix     If true, stores the filtering matrix in Update and reuses it.
     */
    ExplicitFilterUtils(
        const ModelPart& rModelPart,
        const std::string& rKernelFunctionType,
        const IndexType MaxLeafSize = 10,
        const IndexType EchoLevel = 0,
        const bool ExactGradient = false,
        const bool StoreFilterMatrix = false);

    ///@}
    ///@name Public operations

    void SetRadius(TensorAdaptor<double>::Pointer pTensorAdaptor);

    TensorAdaptor<double>::Pointer GetRadius() const;

    void SetDamping(typename ExplicitDamping<TContainerType>::Pointer pExplicitDamping);

    /**
     * @brief Updates the internal KD trees or searching neighbours
     *
     */
    void Update();

    /**
     * @brief Filters the given input.
     * @details This method filters the given control space mesh-independent input field using the following formulae where
     *          \f$\tilde{\underline{s}}\f$ represents the control space variables,
     *          \f$\underline{s}\f$ represents the physical space variables, \f$\mathbf{D}\f$ is
     *          the damping matrix and \f$\mathbf{A}\f$ is the smoothing matrix.
     *          \f[
     *              \Delta \underline{s} = \mathbf{D}\mathbf{A}\Delta \tilde{\underline{s}}
     *          \f]
     *
     * @param rTensorAdaptor  mesh-independent update field in control space.
     * @return TensorAdaptor<double>::Pointer Filtered/Smoothened mesh-independent update field in physical space
     */
    TensorAdaptor<double>::Pointer ForwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const;

    /**
     * @brief Filters the given mesh-independent physical space gradients to mesh-independent control space gradients.
     * @details This method transforms physical space gradients to control space gradients
     *          by using the transpose of the @ref ForwardFilterField method.
     *
     * @param rTensorAdaptor  Mesh-independent physical space gradient.
     * @return TensorAdaptor<double>::Pointer Mesh-independent control space gradient.
     */
    TensorAdaptor<double>::Pointer BackwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const;

    /**
     * @brief Filters the given mesh-dependent physical space gradients to mesh-independent control space gradients.
     * @details This method transforms physical space gradients to control space gradients
     *          by using the transpose of the @ref ForwardFilterField method.
     *
     * @param rTensorAdaptor  Mesh-dependent physical space gradient.
     * @return TensorAdaptor<double>::Pointer Mesh-independent control space gradient.
     */
    TensorAdaptor<double>::Pointer BackwardFilterIntegratedField(const TensorAdaptor<double>& rTensorAdaptor) const;

    /**
     * @brief Get the Integration Weights object
     */
    void GetIntegrationWeights(TensorAdaptor<double>& rTensorAdaptor) const;

    /**
     * @brief Calculates the filtering matrix used in this filter.
     * @details This method only calculate the filtering matrix and damping is not applied at all.
     *          If one wishes to calculate the filtering matrix with damping, then they can use the
     *          Damping coefficient matrix along with this filtering matrix to do so.
     *          Uses the same entity weights as @ref ForwardFilterField (unit entity weights if ExactGradient).
     *          Requires the KD tree, which is released once the filter matrix is built, so this does
     *          not work when StoreFilterMatrix is true.
     *
     * @param rOutput           Output filtering matrix
     */
    void CalculateMatrix(Matrix& rOutput) const;

    /**
     * @brief Prints info about the filtering.
     */
    std::string Info() const;

    ///@}
private:
    ///@name Private member variables
    ///@{

    const ModelPart& mrModelPart;

    FilterFunction::UniquePointer mpKernelFunction;

    TensorAdaptor<double>::Pointer mpFilterRadiusTensorAdaptor;

    typename ExplicitDamping<TContainerType>::Pointer mpDamping;

    std::vector<double> mNodalDomainSizes;

    IndexType mLeafMaxSize;

    IndexType mEchoLevel;

    std::unique_ptr<PositionAdapter> mpAdapter;

    std::unique_ptr<KDTreeIndexType> mpKDTreeIndex;

    bool mExactGradient;

    bool mStoreFilteringMatrix;

    // The filtering matrix stored in CSR (Compressed Sparse Row) format.
    //      row_ptr  : size n_entities+1; row_ptr[i] is the start index into col_idx/values for entity i.
    //      col_idx  : neighbour entity indices, total_nnz entries.
    //      values   : filter coefficients stored neighbour-major, stride-minor:
    //                 values[(row_ptr[i] + k) * stride + j] is the j-th component weight
    //                 for the k-th neighbour of entity i.
    //      stride   : number of dof components per entity (from mpDamping->GetStride()).
    struct FilteringMatrixCSR {
        std::vector<IndexType> row_ptr;
        std::vector<IndexType> col_idx;
        std::vector<double>    values;
        IndexType              stride = 0;
    };
    FilteringMatrixCSR mFilteringMatrix;

    ///@}
    ///@name Private operations
    ///@{

    void CheckField(const TensorAdaptor<double>& rTensorAdaptor) const;

    template<class TMeshDependencyType>
    void ComputeForwardFilteringMatrix();

    template<class TMeshDependencyType>
    void GenericCalculateMatrix(Matrix& rOutput) const;

    template<class TMeshDependencyType>
    void GenericGetIntegrationWeights(TensorAdaptor<double>& rTensorAdapto) const;

    template<class TMeshDependencyType, bool TUseFilterMatrix = false>
    TensorAdaptor<double>::Pointer GenericForwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const;

    template<class TMeshDependencyType, bool TUseFilterMatrix = false>
    TensorAdaptor<double>::Pointer GenericBackwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const;

    ///@}
};

///@name Input and output
///@{

/// output stream function
template<class TContainerType>
inline std::ostream& operator<<(
    std::ostream& rOStream,
    const ExplicitFilterUtils<TContainerType>& rThis)
{
    return rOStream << rThis.Info();
}

///@}

///@}
} // namespace Kratos