//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Wataru Fukuda
//                   Juan Ignacio Camarotti
//

#pragma once

// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "geometries/local_refined_surface_geometry.h"
#include "geometries/nurbs_surface_geometry.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_surface_refinement_utilities.h"
#include "utilities/math_utils.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_surface_shape_functions.h"
#include "geometries/nurbs_shape_function_utilities/thb_surface_shape_functions.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_interval.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_utilities.h"
#include "utilities/quadrature_points_utility.h"
#include "integration/integration_point_utilities.h"

namespace Kratos {

template <int TWorkingSpaceDimension, class TContainerPointType>
class THBSurfaceGeometry
    : public LocalRefinedSurfaceGeometry<TWorkingSpaceDimension, TContainerPointType>
{
public:
    ///@name Type Definitions
    ///@{

    typedef LocalRefinedSurfaceGeometry<TWorkingSpaceDimension, TContainerPointType> BaseType;

    typedef typename BaseType::NodeType                   NodeType;
    typedef typename BaseType::IndexType                  IndexType;
    typedef typename BaseType::SizeType                   SizeType;
    typedef typename BaseType::CoordinatesArrayType       CoordinatesArrayType;
    typedef typename BaseType::PointsArrayType            PointsArrayType;
    typedef typename BaseType::GeometriesArrayType        GeometriesArrayType;
    typedef typename BaseType::IntegrationPointsArrayType IntegrationPointsArrayType;

    struct THBLevel {
        SizeType DegreeU;
        SizeType DegreeV;
        Vector   KnotsU;
        Vector   KnotsV;
        Vector   Weights;
        std::vector<std::array<double, 3>> CoordsSnapshot; // physical CP coords at level-creation time
    };

    struct THBRefinementDomain {
        SizeType Level;
        double MinU;
        double MaxU;
        double MinV;
        double MaxV;
    };

    struct TruncationEntry {
        SizeType FineLevel;
        SizeType FineFlatIndex;
        double   Coefficient;
    };

    using THBLevelContainer         = std::vector<THBLevel>;
    using RefinementDomainContainer = std::vector<THBRefinementDomain>;
    using TruncationEntryContainer  = std::vector<TruncationEntry>;

    KRATOS_CLASS_POINTER_DEFINITION(THBSurfaceGeometry);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructs the initial level-0 B-Spline surface.
    THBSurfaceGeometry(
        const PointsArrayType& rThisPoints,
        const SizeType PolynomialDegreeU,
        const SizeType PolynomialDegreeV,
        const Vector& rKnotsU,
        const Vector& rKnotsV)
        : BaseType(rThisPoints)
    {
        mLevels.push_back(THBLevel{PolynomialDegreeU, PolynomialDegreeV, rKnotsU, rKnotsV, {}});
        const SizeType num_cps_u = rKnotsU.size() - PolynomialDegreeU + 1;
        const SizeType num_cps_v = rKnotsV.size() - PolynomialDegreeV + 1;
        mActiveFunctions.push_back(std::vector<bool>(num_cps_u * num_cps_v, true));
        auto& snap = mLevels[0].CoordsSnapshot;
        snap.reserve(rThisPoints.size());
        for (SizeType i = 0; i < static_cast<SizeType>(rThisPoints.size()); ++i)
            snap.push_back({rThisPoints[i].X(), rThisPoints[i].Y(), rThisPoints[i].Z()});
    }

    /// Constructs the initial level-0 NURBS surface (with weights).
    THBSurfaceGeometry(
        const PointsArrayType& rThisPoints,
        const SizeType PolynomialDegreeU,
        const SizeType PolynomialDegreeV,
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        const Vector& rWeights)
        : BaseType(rThisPoints)
    {
        KRATOS_ERROR_IF(rWeights.size() != rThisPoints.size())
            << "Number of control points and weights do not match!" << std::endl;

        mLevels.push_back(THBLevel{PolynomialDegreeU, PolynomialDegreeV, rKnotsU, rKnotsV, rWeights});
        const SizeType num_cps_u = rKnotsU.size() - PolynomialDegreeU + 1;
        const SizeType num_cps_v = rKnotsV.size() - PolynomialDegreeV + 1;
        mActiveFunctions.push_back(std::vector<bool>(num_cps_u * num_cps_v, true));
        auto& snap = mLevels[0].CoordsSnapshot;
        snap.reserve(rThisPoints.size());
        for (SizeType i = 0; i < static_cast<SizeType>(rThisPoints.size()); ++i)
            snap.push_back({rThisPoints[i].X(), rThisPoints[i].Y(), rThisPoints[i].Z()});
    }

    ~THBSurfaceGeometry() override = default;

    ///@}
    ///@name Refinement
    ///@{

    /// Adds one level with explicit knot vectors. CPs computed via knot insertion;
    /// new nodes are orphan (not registered in any ModelPart).
    void AddLevelByHRefinement(
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        const Vector& rWeights = Vector())
    {
        AddLevelByHRefinementImpl(rKnotsU, rKnotsV, rWeights,
            [](IndexType id, double x, double y, double z) {
                return Kratos::make_intrusive<NodeType>(id, x, y, z);
            });
    }

    /// Adds one level with explicit knot vectors. CPs computed via knot insertion;
    /// new nodes are created via rModelPart.CreateNewNode and registered there.
    void AddLevelByHRefinement(
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        ModelPart& rModelPart,
        const Vector& rWeights = Vector())
    {
        IndexType next_id = 1;
        for (const auto& node : rModelPart.GetRootModelPart().Nodes())
            next_id = std::max(next_id, node.Id() + IndexType(1));

        AddLevelByHRefinementImpl(rKnotsU, rKnotsV, rWeights,
            [&rModelPart](IndexType id, double x, double y, double z)
                -> typename NodeType::Pointer {
                return rModelPart.CreateNewNode(id, x, y, z);
            },
            next_id);
    }

    /// Adds NLevels via uniform bisection; new nodes are orphan.
    void AddLevelByHRefinement(const SizeType NLevels)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByHRefinement: no base level defined." << std::endl;
        for (SizeType i = 0; i < NLevels; ++i) {
            const THBLevel& previous_level = mLevels.back();
            AddLevelByHRefinement(BisectKnots(previous_level.KnotsU), BisectKnots(previous_level.KnotsV));
        }
    }

    /// Adds NLevels via uniform bisection; new nodes are registered in rModelPart.
    void AddLevelByHRefinement(const SizeType NLevels, ModelPart& rModelPart)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByHRefinement: no base level defined." << std::endl;
        for (SizeType i = 0; i < NLevels; ++i) {
            const THBLevel& previous_level = mLevels.back();
            AddLevelByHRefinement(BisectKnots(previous_level.KnotsU), BisectKnots(previous_level.KnotsV), rModelPart);
        }
    }

    /// Like AddLevelByHRefinement(NLevels, rModelPart) but the first level's nodes start at StartingId.
    /// Use when sibling geometries' nodes are not yet in rModelPart at call time —
    /// StartingId should be set to (max CP id across entire JSON) + 1.
    void AddLevelByHRefinement(const SizeType NLevels, ModelPart& rModelPart, IndexType StartingId)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByHRefinement: no base level defined." << std::endl;
        for (SizeType i = 0; i < NLevels; ++i) {
            const THBLevel& previous_level = mLevels.back();
            const Vector knotsU = BisectKnots(previous_level.KnotsU);
            const Vector knotsV = BisectKnots(previous_level.KnotsV);
            if (i == 0 && StartingId > 0) {
                IndexType effective_start = StartingId;
                for (const auto& node : rModelPart.GetRootModelPart().Nodes())
                    effective_start = std::max(effective_start, node.Id() + IndexType(1));
                AddLevelByHRefinementImpl(knotsU, knotsV, Vector(),
                    [&rModelPart](IndexType id, double x, double y, double z)
                        -> typename NodeType::Pointer {
                        return rModelPart.CreateNewNode(id, x, y, z);
                    },
                    effective_start);
            } else {
                AddLevelByHRefinement(knotsU, knotsV, rModelPart);
            }
        }
    }

    /// Adds one p-refined level (degree elevated by 1); new nodes are orphan.
    void AddLevelByPRefinement()
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByPRefinement: no base level defined." << std::endl;
        AddLevelByPRefinementImpl(
            [](IndexType id, double x, double y, double z) {
                return Kratos::make_intrusive<NodeType>(id, x, y, z);
            });
    }

    /// Adds one p-refined level (degree elevated by 1); new nodes are registered in rModelPart.
    void AddLevelByPRefinement(ModelPart& rModelPart)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByPRefinement: no base level defined." << std::endl;
        AddLevelByPRefinementImpl(
            [&rModelPart](IndexType id, double x, double y, double z)
                -> typename NodeType::Pointer {
                return rModelPart.CreateNewNode(id, x, y, z);
            });
    }

    /// Like AddLevelByPRefinement(rModelPart) but the first new node starts at StartingId.
    void AddLevelByPRefinement(ModelPart& rModelPart, IndexType StartingId)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByPRefinement: no base level defined." << std::endl;
        IndexType effective_start = StartingId;
        for (const auto& node : rModelPart.GetRootModelPart().Nodes())
            effective_start = std::max(effective_start, node.Id() + IndexType(1));
        AddLevelByPRefinementImpl(
            [&rModelPart](IndexType id, double x, double y, double z)
                -> typename NodeType::Pointer {
                return rModelPart.CreateNewNode(id, x, y, z);
            },
            effective_start);
    }

    /**
     * @brief Adds one k-refined level (degree elevation + uniform knot bisection in one step).
     *
     * K-refinement elevates both polynomial degrees by 1 and inserts the midpoint of every
     * unique knot span in U and V simultaneously. The combined refinement matrix
     * M_k = (M_hV ⊗ M_hU) * M_p maps directly from the base-level CPs to the k-refined CPs,
     * giving maximum C^{p} continuity at all interior knots of the new level.
     *
     * Nodes are created without a ModelPart; use AddLevelByKRefinement(ModelPart&) to register them.
     */
    void AddLevelByKRefinement()
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByKRefinement: no base level defined." << std::endl;
        AddLevelKRefinementImpl(
            [](IndexType id, double x, double y, double z) {
                return Kratos::make_intrusive<NodeType>(id, x, y, z);
            });
    }

    /// Adds one k-refined level; new nodes are registered in rModelPart.
    void AddLevelByKRefinement(ModelPart& rModelPart)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByKRefinement: no base level defined." << std::endl;
        AddLevelKRefinementImpl(
            [&rModelPart](IndexType id, double x, double y, double z)
                -> typename NodeType::Pointer {
                return rModelPart.CreateNewNode(id, x, y, z);
            });
    }

    /// Like AddLevelByKRefinement(rModelPart) but the first new node starts at StartingId.
    void AddLevelByKRefinement(ModelPart& rModelPart, IndexType StartingId)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByKRefinement: no base level defined." << std::endl;
        IndexType effective_start = StartingId;
        for (const auto& node : rModelPart.GetRootModelPart().Nodes())
            effective_start = std::max(effective_start, node.Id() + IndexType(1));
        AddLevelKRefinementImpl(
            [&rModelPart](IndexType id, double x, double y, double z)
                -> typename NodeType::Pointer {
                return rModelPart.CreateNewNode(id, x, y, z);
            },
            effective_start);
    }

    /**
     * @brief Adds a refinement region on an existing level.
     *
     * Can be called multiple times for the same level to register
     * multiple disjoint refinement regions.
     *
     * @param Level  Index of the level this region belongs to (≥ 1).
     */
    void AddRefinementDomain(
        const SizeType Level,
        const double OmegaMinU, const double OmegaMaxU,
        const double OmegaMinV, const double OmegaMaxV)
    {
        KRATOS_ERROR_IF(Level == 0 || Level >= mLevels.size())
            << "THBSurfaceGeometry::AddRefinementDomain: level " << Level
            << " does not exist (call AddLevelByHRefinement first)." << std::endl;

        mRefinementDomains.push_back(THBRefinementDomain{Level, OmegaMinU, OmegaMaxU, OmegaMinV, OmegaMaxV});
        ComputeActiveFunctions();
        ComputeTruncationData();
    }

    /// Replaces level-0 data after degree elevation. Must be called before AddLevelByHRefinement/AddRefinementDomain.
    void SetLevel0(
        const PointsArrayType& rPoints,
        SizeType NewDegreeU,
        SizeType NewDegreeV,
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        const Vector& rWeights = Vector())
    {
        KRATOS_ERROR_IF(mLevels.size() != 1)
            << "THBSurfaceGeometry::SetLevel0: degree elevation must be applied before adding refinement levels." << std::endl;
        KRATOS_ERROR_IF(mIsEliminated)
            << "THBSurfaceGeometry::SetLevel0: cannot modify after EliminateInactiveFunctions." << std::endl;

        mLevels[0].DegreeU  = NewDegreeU;
        mLevels[0].DegreeV  = NewDegreeV;
        mLevels[0].KnotsU   = rKnotsU;
        mLevels[0].KnotsV   = rKnotsV;
        mLevels[0].Weights  = rWeights;

        this->Points() = rPoints;

        const SizeType num_cps_u = rKnotsU.size() - NewDegreeU + 1;
        const SizeType num_cps_v = rKnotsV.size() - NewDegreeV + 1;
        mActiveFunctions[0].assign(num_cps_u * num_cps_v, true);
    }

    /**
     * @brief Removes inactive control points from the ModelPart and compacts Points().
     *
     * After this call:
     *   - Inactive nodes are removed from rModelPart (if they are registered there).
     *   - this->Points() contains only active control points, ordered level-by-level.
     *   - CreateQuadraturePointGeometries uses the compacted index layout automatically.
     *
     * Preconditions: AddRefinementDomain must have been called at least once.
     * This method may only be called once; calling it again raises an error.
     * AddLevelByHRefinement must not be called after this method.
     */
    void EliminateInactiveFunctions(ModelPart& rModelPart)
    {
        KRATOS_ERROR_IF(mIsEliminated)
            << "THBSurfaceGeometry::EliminateInactiveFunctions: already eliminated." << std::endl;
        KRATOS_ERROR_IF(mRefinementDomains.empty())
            << "THBSurfaceGeometry::EliminateInactiveFunctions: no refinement domains defined — "
               "call AddRefinementDomain first." << std::endl;

        const SizeType num_levels = mLevels.size();

        mActiveOffset.resize(num_levels);
        mActiveLocalIndex.resize(num_levels);

        PointsArrayType packed_points;
        SizeType running_offset = 0;

        for (SizeType l = 0; l < num_levels; ++l) {
            const SizeType num_cps_u_at_level =
                mLevels[l].KnotsU.size() - mLevels[l].DegreeU + 1;
            const SizeType num_cps_v_at_level =
                mLevels[l].KnotsV.size() - mLevels[l].DegreeV + 1;
            const SizeType num_cps_at_level = num_cps_u_at_level * num_cps_v_at_level;
            const SizeType level_offset = ControlPointOffset(l);

            mActiveOffset[l] = running_offset;
            mActiveLocalIndex[l].assign(num_cps_at_level, -1);

            int packed_count = 0;
            for (SizeType flat = 0; flat < num_cps_at_level; ++flat) {
                auto p_node = this->pGetPoint(level_offset + flat);
                if (mActiveFunctions[l][flat]) {
                    mActiveLocalIndex[l][flat] = packed_count++;
                    packed_points.push_back(p_node);
                } else {
                    if (rModelPart.HasNode(p_node->Id()))
                        rModelPart.RemoveNode(p_node->Id());
                }
            }
            running_offset += static_cast<SizeType>(packed_count);
        }

        this->Points() = packed_points;
        mIsEliminated = true;
    }

    ///@}
    ///@name Getters
    ///@{

    const THBLevelContainer& Levels() const { return mLevels; }

    const RefinementDomainContainer& RefinementDomains() const { return mRefinementDomains; }

    SizeType NumberOfLevels() const { return mLevels.size(); }

    /**
     * @brief Returns the active-function flags for a given level.
     *
     * mActiveFunctions[l][i_v * nU + i_u] is true when basis function (i_u, i_v)
     * at level l is active (its support is NOT fully covered by finer refinement
     * domains) and false when it has been eliminated.
     *
     * Recomputed automatically every time AddRefinementDomain is called.
     */
    const std::vector<bool>& GetActiveFunctions(SizeType Level) const
    {
        KRATOS_DEBUG_ERROR_IF(Level >= mActiveFunctions.size())
            << "THBSurfaceGeometry::GetActiveFunctions: level " << Level
            << " out of range." << std::endl;
        return mActiveFunctions[Level];
    }

    /// Returns the number of active basis functions at the given level.
    SizeType NumberOfActiveFunctions(SizeType Level) const
    {
        KRATOS_DEBUG_ERROR_IF(Level >= mActiveFunctions.size())
            << "THBSurfaceGeometry::NumberOfActiveFunctions: level " << Level
            << " out of range." << std::endl;
        SizeType count = 0;
        for (bool active : mActiveFunctions[Level])
            if (active) ++count;
        return count;
    }

    /// Returns the truncation entries for active coarse CP at (Level, FlatIndex).
    /// Empty when the CP has no active children — no truncation needed.
    const TruncationEntryContainer& GetTruncationData(SizeType Level, SizeType FlatIndex) const
    {
        static const TruncationEntryContainer empty;
        if (Level >= mTruncationData.size()) return empty;
        if (FlatIndex >= mTruncationData[Level].size()) return empty;
        return mTruncationData[Level][FlatIndex];
    }

    /// Evaluates THB shape functions at each parameter point in rUVValues.
    /// rUVValues: (num_eval_pts × 2) matrix, column 0 = u, column 1 = v.
    /// Returns a (num_eval_pts × num_active_cps) matrix; result(i,j) is the value
    /// of the j-th active CP's basis function at rUVValues[i], zero if not in support.
    Matrix EvaluateShapeFunctions(const Matrix& rUVValues) const
    {
        const SizeType num_eval_pts = rUVValues.size1();
        const SizeType num_active_cps = this->PointsNumber();
        Matrix result = ZeroMatrix(num_eval_pts, num_active_cps);

        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, 0);
        for (SizeType i = 0; i < num_eval_pts; ++i) {
            shape_function_container.ComputeShapeFunctionValues(
                *this, rUVValues(i, 0), rUVValues(i, 1));
            const auto& cp_indices = shape_function_container.ControlPointIndices();
            for (SizeType j = 0; j < shape_function_container.NumberOfNonzeroControlPoints(); ++j)
                result(i, cp_indices[j]) = shape_function_container(j, 0);
        }
        return result;
    }

    /// Evaluates THB shape function values at a single (u, v) point.
    /// rResult is sized to the number of nonzero active basis functions at (u, v)
    /// (varies per point in the hierarchy, differs from NURBS's fixed (p+1)*(q+1)).
    Vector& ShapeFunctionsValues(
        Vector& rResult,
        const CoordinatesArrayType& rCoordinates) const override
    {
        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, 0);
        shape_function_container.ComputeShapeFunctionValues(
            *this, rCoordinates[0], rCoordinates[1]);

        const SizeType num_nonzero = shape_function_container.NumberOfNonzeroControlPoints();
        if (rResult.size() != num_nonzero)
            rResult.resize(num_nonzero, false);

        for (SizeType j = 0; j < num_nonzero; ++j)
            rResult[j] = shape_function_container(j, 0);

        return rResult;
    }

    /// Evaluates THB shape functions at a single (u, v) point, returning node IDs
    /// and values for the nonzero active basis functions.
    void ShapeFunctionsValuesAndCPIndices(
        const CoordinatesArrayType& rCoordinates,
        std::vector<IndexType>& rControlPointIndices,
        Vector& rShapeFunctionsValues,
        const IndexType DerivativeOrder = 0,
        DenseVector<Matrix>* pShapeFunctionDerivatives = nullptr) const
    {
        const double u = rCoordinates[0];
        const double v = rCoordinates[1];

        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, DerivativeOrder);
        shape_function_container.ComputeShapeFunctionValues(*this, u, v);

        const SizeType num_nonzero = shape_function_container.NumberOfNonzeroControlPoints();
        const auto& packed_indices = shape_function_container.ControlPointIndices();

        rControlPointIndices.resize(num_nonzero);
        for (SizeType j = 0; j < num_nonzero; ++j)
            rControlPointIndices[j] = this->pGetPoint(packed_indices[j])->Id();

        rShapeFunctionsValues.resize(num_nonzero, false);
        for (SizeType j = 0; j < num_nonzero; ++j)
            rShapeFunctionsValues[j] = shape_function_container(j, 0);

        if (pShapeFunctionDerivatives != nullptr && DerivativeOrder > 0) {
            pShapeFunctionDerivatives->resize(DerivativeOrder, true);
            IndexType deriv_flat_index = 1;
            for (IndexType nd = 0; nd < DerivativeOrder; ++nd) {
                (*pShapeFunctionDerivatives)[nd].resize(num_nonzero, nd + 2, true);
                for (IndexType k = 0; k < nd + 2; ++k)
                    for (IndexType j = 0; j < num_nonzero; ++j)
                        (*pShapeFunctionDerivatives)[nd](j, k) =
                            shape_function_container(j, deriv_flat_index + k);
                deriv_flat_index += nd + 2;
            }
        }
    }

    void ShapeFunctionsValuesAndCPNodes(
        const CoordinatesArrayType& rCoordinates,
        PointsArrayType& rNonzeroControlPoints,
        Vector& rShapeFunctionsValues,
        const IndexType DerivativeOrder = 0,
        DenseVector<Matrix>* pShapeFunctionDerivatives = nullptr) const override
    {
        const double u = rCoordinates[0];
        const double v = rCoordinates[1];

        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, DerivativeOrder);
        shape_function_container.ComputeShapeFunctionValues(*this, u, v);

        const SizeType num_nonzero_cps = shape_function_container.NumberOfNonzeroControlPoints();
        const auto& cp_indices = shape_function_container.ControlPointIndices();

        rNonzeroControlPoints.resize(num_nonzero_cps);
        for (SizeType j = 0; j < num_nonzero_cps; ++j)
            rNonzeroControlPoints(j) = this->pGetPoint(cp_indices[j]);

        rShapeFunctionsValues.resize(num_nonzero_cps, false);
        for (SizeType j = 0; j < num_nonzero_cps; ++j)
            rShapeFunctionsValues[j] = shape_function_container(j, 0);

        if (pShapeFunctionDerivatives != nullptr && DerivativeOrder > 0) {
            const SizeType n_deriv_matrices = DerivativeOrder - 1;
            pShapeFunctionDerivatives->resize(n_deriv_matrices, true);
            IndexType deriv_flat_index = 1;
            for (IndexType nd = 0; nd < n_deriv_matrices; ++nd) {
                (*pShapeFunctionDerivatives)[nd].resize(num_nonzero_cps, nd + 2, true);
                for (IndexType k = 0; k < nd + 2; ++k)
                    for (IndexType j = 0; j < num_nonzero_cps; ++j)
                        (*pShapeFunctionDerivatives)[nd](j, k) =
                            shape_function_container(j, deriv_flat_index + k);
                deriv_flat_index += nd + 2;
            }
        }
    }

    /// Returns the finest level whose refinement domain contains (u, v), or 0 if none.
    SizeType ActiveLevelAtPoint(double u, double v, double eps = 1e-10) const
    {
        SizeType active_level = 0;
        for (SizeType l = 1; l < mLevels.size(); ++l) {
            for (const auto& dom : mRefinementDomains) {
                if (dom.Level == l &&
                    u >= dom.MinU - eps && u <= dom.MaxU + eps &&
                    v >= dom.MinV - eps && v <= dom.MaxV + eps) {
                    active_level = l;
                    break;
                }
            }
        }
        return active_level;
    }

    /// Maps (level, flat-index-within-level) to the index in the packed Points() array.
    /// Works both before and after EliminateInactiveFunctions.
    SizeType PackedControlPointIndex(SizeType Level, SizeType FlatIndex) const
    {
        if (mIsEliminated) {
            KRATOS_ERROR_IF(mActiveLocalIndex[Level][FlatIndex] < 0)
                << "THBSurfaceGeometry::PackedControlPointIndex: "
                   "inactive CP requested at level " << Level << " flat " << FlatIndex
                << " -- the evaluation point used a level whose active CP set is incomplete. "
                   "Ensure refinement domain boundaries align with knot span boundaries." << std::endl;
            return mActiveOffset[Level] + static_cast<SizeType>(mActiveLocalIndex[Level][FlatIndex]);
        } else {
            return ControlPointOffset(Level) + FlatIndex;
        }
    }

    /// Returns a lookup {node_id -> CP weight} covering every active CP across
    /// every level of this THB surface.
    std::unordered_map<IndexType, double> WeightsByNodeId() const
    {
        std::unordered_map<IndexType, double> result;
        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const auto& level = mLevels[l];
            const bool is_rational = level.Weights.size() > 0;
            const SizeType n_u = level.KnotsU.size() - level.DegreeU + 1;
            const SizeType n_v = level.KnotsV.size() - level.DegreeV + 1;
            const SizeType total = n_u * n_v;
            for (SizeType flat = 0; flat < total; ++flat) {
                if (!mActiveFunctions[l][flat]) continue;
                const SizeType packed = PackedControlPointIndex(l, flat);
                const IndexType node_id = this->pGetPoint(packed)->Id();
                result[node_id] = is_rational ? level.Weights[flat] : 1.0;
            }
        }
        return result;
    }

    ///@}
    ///@name LocalRefinedSurfaceGeometry interface
    ///@{

    /// Returns level-0 polynomial degree. For p-refinement meshes use mLevels[l].DegreeU/V directly.
    SizeType PolynomialDegree(IndexType LocalDirectionIndex) const override
    {
        KRATOS_DEBUG_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::PolynomialDegree: no levels defined." << std::endl;

        return (LocalDirectionIndex == 0) ? mLevels[0].DegreeU : mLevels[0].DegreeV;
    }

    SizeType PointsNumberInDirection(IndexType DirectionIndex) const override
    {
        KRATOS_DEBUG_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::PointsNumberInDirection: no levels defined." << std::endl;

        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const SizeType num_of_cps_u = NumberOfControlPointsU(l);
            const SizeType num_of_cps_v = NumberOfControlPointsV(l);
            SizeType count = 0;
            if (DirectionIndex == 0) {
                for (SizeType i = 0; i < num_of_cps_u; ++i)
                    for (SizeType j = 0; j < num_of_cps_v; ++j)
                        if (mActiveFunctions[l][i + j * num_of_cps_u]) { ++count; break; }
            } else {
                for (SizeType j = 0; j < num_of_cps_v; ++j)
                    for (SizeType i = 0; i < num_of_cps_u; ++i)
                        if (mActiveFunctions[l][i + j * num_of_cps_u]) { ++count; break; }
            }
            if (count > 0) return count;
        }
        return 0;
    }

    void GetActiveBoundaryPoints(
        double LocalCoordinateU,
        double LocalCoordinateV,
        IndexType VariationU,
        IndexType VariationV,
        std::vector<typename NodeType::Pointer>& rPoints) const override
    {
        rPoints.clear();
        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const SizeType num_of_cps_u = NumberOfControlPointsU(l);
            const SizeType num_of_cps_v = NumberOfControlPointsV(l);

            // Determine target u index range for this level.
            // VariationU is the offset from the boundary (0 = boundary row, 1 = second row).
            // It is only applied when a specific boundary is selected (coordinate >= 0).
            SizeType u_start = 0, u_end = num_of_cps_u;
            if (LocalCoordinateU == 0.0 && VariationU < num_of_cps_u) {
                u_start = VariationU;
                u_end   = VariationU + 1;
            } else if (LocalCoordinateU == 1.0 && VariationU < num_of_cps_u) {
                u_start = num_of_cps_u - 1 - VariationU;
                u_end   = num_of_cps_u - VariationU;
            }

            // Determine target v index range for this level.
            SizeType v_start = 0, v_end = num_of_cps_v;
            if (LocalCoordinateV == 0.0 && VariationV < num_of_cps_v) {
                v_start = VariationV;
                v_end   = VariationV + 1;
            } else if (LocalCoordinateV == 1.0 && VariationV < num_of_cps_v) {
                v_start = num_of_cps_v - 1 - VariationV;
                v_end   = num_of_cps_v - VariationV;
            }

            for (SizeType i = u_start; i < u_end; ++i) {
                for (SizeType j = v_start; j < v_end; ++j) {
                    const SizeType flat = j * num_of_cps_u + i;
                    if (mActiveFunctions[l][flat])
                        rPoints.push_back(this->pGetPoint(PackedControlPointIndex(l, flat)));
                }
            }
        }
    }

    void SpansLocalSpace(
        std::vector<double>& rSpans,
        IndexType DirectionIndex) const override
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::SpansLocalSpace: no levels defined." << std::endl;

        rSpans.clear();

        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const auto spans_u = KnotSpanIntervals(mLevels[l].KnotsU);
            const auto spans_v = KnotSpanIntervals(mLevels[l].KnotsV);

            for (const auto& span_u : spans_u) {
                for (const auto& span_v : spans_v) {
                    const double mid_u = 0.5 * (span_u.GetT0() + span_u.GetT1());
                    const double mid_v = 0.5 * (span_v.GetT0() + span_v.GetT1());

                    const bool in_this_level =
                        (l == 0) || IsInsideDomain(mid_u, mid_v, l);
                    const bool in_next_level =
                        (l + 1 < mLevels.size()) && IsInsideDomain(mid_u, mid_v, l + 1);

                    if (!in_this_level || in_next_level)
                        continue;

                    if (DirectionIndex == 0) {
                        rSpans.push_back(span_u.GetT0());
                        rSpans.push_back(span_u.GetT1());
                    } else {
                        rSpans.push_back(span_v.GetT0());
                        rSpans.push_back(span_v.GetT1());
                    }
                }
            }
        }

        std::sort(rSpans.begin(), rSpans.end());
        rSpans.erase(
            std::unique(rSpans.begin(), rSpans.end(),
                [](double a, double b) { return std::abs(b - a) < 1e-10; }),
            rSpans.end());
    }

    void SpansLocalSpace(
        std::vector<double>& rSpans,
        IndexType DirectionIndex,
        double PositionOtherDirection) const override
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::SpansLocalSpace: no levels defined." << std::endl;

        rSpans.clear();

        const double tol = 1e-10;

        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const auto spans_u = KnotSpanIntervals(mLevels[l].KnotsU);
            const auto spans_v = KnotSpanIntervals(mLevels[l].KnotsV);

            for (const auto& span_u : spans_u) {
                for (const auto& span_v : spans_v) {
                    const double mid_u = 0.5 * (span_u.GetT0() + span_u.GetT1());
                    const double mid_v = 0.5 * (span_v.GetT0() + span_v.GetT1());

                    const bool in_this_level =
                        (l == 0) || IsInsideDomain(mid_u, mid_v, l);
                    const bool in_next_level =
                        (l + 1 < mLevels.size()) && IsInsideDomain(mid_u, mid_v, l + 1);

                    if (!in_this_level || in_next_level)
                        continue;

                    if (DirectionIndex == 0) {
                        if (PositionOtherDirection < span_v.GetT0() - tol ||
                            PositionOtherDirection > span_v.GetT1() + tol)
                            continue;
                        rSpans.push_back(span_u.GetT0());
                        rSpans.push_back(span_u.GetT1());
                    } else {
                        if (PositionOtherDirection < span_u.GetT0() - tol ||
                            PositionOtherDirection > span_u.GetT1() + tol)
                            continue;
                        rSpans.push_back(span_v.GetT0());
                        rSpans.push_back(span_v.GetT1());
                    }
                }
            }
        }

        std::sort(rSpans.begin(), rSpans.end());
        rSpans.erase(
            std::unique(rSpans.begin(), rSpans.end(),
                [](double a, double b) { return std::abs(b - a) < 1e-10; }),
            rSpans.end());
    }

    std::vector<std::array<double,4>> GetActiveCells() const
    {
        std::vector<std::array<double,4>> cells;
        std::vector<std::array<SizeType,2>> degrees;
        GetActiveCells(cells, degrees);
        return cells;
    }

    /// Active cells [u0, u1, v0, v1] together with the degrees {p, q} of their level.
    void GetActiveCells(
        std::vector<std::array<double,4>>& rCells,
        std::vector<std::array<SizeType,2>>& rDegrees) const override
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::GetActiveCells: no levels defined." << std::endl;

        std::vector<std::array<double,4>>& cells = rCells;
        cells.clear();
        rDegrees.clear();
        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const auto spans_u = KnotSpanIntervals(mLevels[l].KnotsU);
            const auto spans_v = KnotSpanIntervals(mLevels[l].KnotsV);
            for (const auto& su : spans_u) {
                for (const auto& sv : spans_v) {
                    const double mu = 0.5 * (su.GetT0() + su.GetT1());
                    const double mv = 0.5 * (sv.GetT0() + sv.GetT1());
                    const bool in_this = (l == 0) || IsInsideDomain(mu, mv, l);
                    const bool in_next = (l + 1 < mLevels.size()) && IsInsideDomain(mu, mv, l + 1);
                    if (in_this && !in_next) {
                        cells.push_back({su.GetT0(), su.GetT1(), sv.GetT0(), sv.GetT1()});
                        rDegrees.push_back({mLevels[l].DegreeU, mLevels[l].DegreeV});
                    }
                }
            }
        }
    }

    /**
     * @brief Default quadrature: (p+1) x (q+1) Gauss points per span, with the highest
     *        degrees of all levels, so that one rule is exact on every cell of the hierarchy.
     *        Used where a single rule is applied to all spans, e.g. the trimmed integration.
     */
    IntegrationInfo GetDefaultIntegrationInfo() const override
    {
        SizeType max_degree_u = 0;
        SizeType max_degree_v = 0;
        for (const auto& r_level : mLevels) {
            max_degree_u = std::max(max_degree_u, r_level.DegreeU);
            max_degree_v = std::max(max_degree_v, r_level.DegreeV);
        }
        return IntegrationInfo(
            { max_degree_u + 1, max_degree_v + 1 },
            { IntegrationInfo::QuadratureMethod::GAUSS, IntegrationInfo::QuadratureMethod::GAUSS });
    }

    /**
     * @brief Generates integration points for the hierarchical domain.
     *
     * Integration cells are assigned level by level:
     *   - Level 0: spans NOT covered by Omega^1
     *   - Level l: spans inside Omega^l but NOT inside Omega^{l+1}
     */
    void CreateIntegrationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        IntegrationInfo& rIntegrationInfo) const override
    {
        rIntegrationPoints.clear();

        for (SizeType l = 0; l < mLevels.size(); ++l) {
            const SizeType points_in_u = mLevels[l].DegreeU + 1;
            const SizeType points_in_v = mLevels[l].DegreeV + 1;
            IntegrationPointsArrayType span_ips(points_in_u * points_in_v);

            const auto knot_span_intervals_u = KnotSpanIntervals(mLevels[l].KnotsU);
            const auto knot_span_intervals_v = KnotSpanIntervals(mLevels[l].KnotsV);

            for (const auto& span_u : knot_span_intervals_u) {
                for (const auto& span_v : knot_span_intervals_v) {
                    const double span_mid_u = 0.5 * (span_u.GetT0() + span_u.GetT1());
                    const double span_mid_v = 0.5 * (span_v.GetT0() + span_v.GetT1());

                    // Active at level l: inside Omega^l (or level 0), AND not refined further
                    const bool in_this_level =
                        (l == 0) || IsInsideDomain(span_mid_u, span_mid_v, l);
                    const bool in_next_level =
                        (l + 1 < mLevels.size()) &&
                        IsInsideDomain(span_mid_u, span_mid_v, l + 1);

                    if (!in_this_level || in_next_level)
                        continue;

                    typename IntegrationPointsArrayType::iterator integration_point_iterator =
                        span_ips.begin();
                    IntegrationPointUtilities::IntegrationPoints2D(
                        integration_point_iterator,
                        points_in_u, points_in_v,
                        span_u.GetT0(), span_u.GetT1(),
                        span_v.GetT0(), span_v.GetT1());

                    for (const auto& ip : span_ips)
                        rIntegrationPoints.push_back(ip);
                }
            }
        }
    }

    /**
     * @brief Builds quadrature-point geometries for all given integration points.
     *
     * For each point (u, v), the finest active level is determined and
     * THBSurfaceShapeFunction evaluates the B-spline shape functions at that
     * level.  The resulting nonzero control points are looked up from the packed
     * Points() array (works both before and after EliminateInactiveFunctions).
     */
    void CreateQuadraturePointGeometries(
        GeometriesArrayType& rResultGeometries,
        IndexType NumberOfShapeFunctionDerivatives,
        const IntegrationPointsArrayType& rIntegrationPoints,
        IntegrationInfo& rIntegrationInfo) override
    {
        if (rResultGeometries.size() != rIntegrationPoints.size())
            rResultGeometries.resize(rIntegrationPoints.size());

        auto default_method = this->GetDefaultIntegrationMethod();

        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, NumberOfShapeFunctionDerivatives);

        for (IndexType i = 0; i < rIntegrationPoints.size(); ++i) {
            const double u = rIntegrationPoints[i][0];
            const double v = rIntegrationPoints[i][1];

            shape_function_container.ComputeShapeFunctionValues(*this, u, v);

            const SizeType num_nonzero_cps = shape_function_container.NumberOfNonzeroControlPoints();
            const auto& cp_indices = shape_function_container.ControlPointIndices();

            PointsArrayType nonzero_control_points(num_nonzero_cps);
            for (IndexType j = 0; j < num_nonzero_cps; ++j)
                nonzero_control_points(j) = this->pGetPoint(cp_indices[j]);

            Matrix N(1, num_nonzero_cps);
            for (IndexType j = 0; j < num_nonzero_cps; ++j)
                N(0, j) = shape_function_container(j, 0);

            DenseVector<Matrix> shape_function_derivatives(NumberOfShapeFunctionDerivatives - 1);
            for (IndexType n = 0; n < NumberOfShapeFunctionDerivatives - 1; ++n)
                shape_function_derivatives[n].resize(num_nonzero_cps, n + 2, true);

            if (NumberOfShapeFunctionDerivatives > 0) {
                IndexType shape_derivative_index = 1;
                for (IndexType n = 0; n < NumberOfShapeFunctionDerivatives - 1; ++n) {
                    for (IndexType k = 0; k < n + 2; ++k)
                        for (IndexType j = 0; j < num_nonzero_cps; ++j)
                            shape_function_derivatives[n](j, k) =
                                shape_function_container(j, shape_derivative_index + k);
                    shape_derivative_index += n + 2;
                }
            }

            GeometryShapeFunctionContainer<GeometryData::IntegrationMethod> data_container(
                default_method, rIntegrationPoints[i], N, shape_function_derivatives);

            rResultGeometries(i) = CreateQuadraturePointsUtility<NodeType>::CreateQuadraturePoint(
                this->WorkingSpaceDimension(), 2, data_container, nonzero_control_points, this);
        }
    }

    /// Projects a global point onto the level-0 NURBS surface and returns its
    /// parametric coordinates.
    /// Inactive level-0 CPs are reconstructed from CoordsSnapshot.
    int ProjectionPointGlobalToLocalSpace(
        const CoordinatesArrayType& rPointGlobalCoordinates,
        CoordinatesArrayType& rProjectedPointLocalCoordinates,
        const double Tolerance = std::numeric_limits<double>::epsilon()) const override
    {
        using TempSurfType = NurbsSurfaceGeometry<TWorkingSpaceDimension, PointerVector<NodeType>>;

        const auto& level_0 = mLevels[0];
        const SizeType num_cps_u = NumberOfControlPointsU(0);
        const SizeType num_cps_v = NumberOfControlPointsV(0);
        const bool is_rational = (level_0.Weights.size() > 0);

        PointerVector<NodeType> full_points(num_cps_u * num_cps_v);
        for (SizeType flat = 0; flat < num_cps_u * num_cps_v; ++flat) {
            if (mActiveFunctions[0][flat]) {
                const SizeType packed = PackedControlPointIndex(0, flat);
                const auto& pt = *this->pGetPoint(packed);
                full_points(flat) = Kratos::make_intrusive<NodeType>(0, pt.X(), pt.Y(), pt.Z());
            } else {
                const auto& c = level_0.CoordsSnapshot[flat];
                full_points(flat) = Kratos::make_intrusive<NodeType>(0, c[0], c[1], c[2]);
            }
        }

        if (is_rational) {
            TempSurfType level_0_surface(
                full_points, level_0.DegreeU, level_0.DegreeV,
                level_0.KnotsU, level_0.KnotsV, level_0.Weights);
            return level_0_surface.ProjectionPointGlobalToLocalSpace(
                rPointGlobalCoordinates, rProjectedPointLocalCoordinates, Tolerance);
        }
        TempSurfType level_0_surface(
            full_points, level_0.DegreeU, level_0.DegreeV,
            level_0.KnotsU, level_0.KnotsV);
        return level_0_surface.ProjectionPointGlobalToLocalSpace(
            rPointGlobalCoordinates, rProjectedPointLocalCoordinates, Tolerance);
    }

    CoordinatesArrayType& GlobalCoordinates(
        CoordinatesArrayType& rResult,
        const CoordinatesArrayType& rLocalCoordinates) const override
    {
        THBSurfaceShapeFunction shape_function_container(
            mLevels.back().DegreeU, mLevels.back().DegreeV, 0);
        shape_function_container.ComputeShapeFunctionValues(
            *this, rLocalCoordinates[0], rLocalCoordinates[1]);

        noalias(rResult) = ZeroVector(3);
        const auto& cp_indices = shape_function_container.ControlPointIndices();
        for (SizeType j = 0; j < shape_function_container.NumberOfNonzeroControlPoints(); ++j) {
            const CoordinatesArrayType& cp = this->GetPoint(cp_indices[j]);
            for (SizeType d = 0; d < 3; ++d)
                rResult[d] += shape_function_container(j, 0) * cp[d];
        }
        return rResult;
    }

    /// @todo Implement using THBSurfaceShapeFunction.
    void GlobalSpaceDerivatives(
        std::vector<CoordinatesArrayType>& rGlobalSpaceDerivatives,
        const CoordinatesArrayType& rLocalCoordinates,
        const SizeType DerivativeOrder) const override
    {
        KRATOS_ERROR << "THBSurfaceGeometry::GlobalSpaceDerivatives: not yet implemented." << std::endl;
    }

    ///@}
    ///@name Information
    ///@{

    std::string Info() const override
    {
        return std::to_string(TWorkingSpaceDimension)
            + "D THBSurfaceGeometry (" + std::to_string(mLevels.size()) + " level(s))";
    }

    /**
     * @brief Global refinement: inserts NbPerSpanU / NbPerSpanV knots into every span of level 0 and
     *        rebuilds the finer levels from it with the same steps they were created with (knot
     *        bisection, degree elevation or both) and the same refinement domains. Inserting the
     *        knots into every level separately would break the nesting of degree-elevated levels.
     */
    void InsertKnotsGlobal(
        const SizeType NbPerSpanU,
        const SizeType NbPerSpanV,
        ModelPart& rModelPart) override
    {
        KRATOS_ERROR_IF(!mIsEliminated)
            << "THBSurfaceGeometry::InsertKnotsGlobal: must be called after EliminateInactiveFunctions."
            << std::endl;

        using NodeType = Node;
        using TempSurfType = NurbsSurfaceGeometry<3, PointerVector<NodeType>>;

        // Steps that create every level from the one below: {degree elevation, knot bisection}
        std::vector<std::pair<bool, bool>> level_steps;
        for (SizeType l = 1; l < mLevels.size(); ++l) {
            const THBLevel& r_coarse = mLevels[l - 1];
            const THBLevel& r_fine = mLevels[l];
            const bool elevate = (r_fine.DegreeU == r_coarse.DegreeU + 1) && (r_fine.DegreeV == r_coarse.DegreeV + 1);
            KRATOS_ERROR_IF(!elevate && (r_fine.DegreeU != r_coarse.DegreeU || r_fine.DegreeV != r_coarse.DegreeV))
                << "THBSurfaceGeometry::InsertKnotsGlobal: unsupported degree change between levels "
                << l - 1 << " and " << l << "." << std::endl;
            Vector knots_u = elevate ? ComputeDegreeElevationMatrix1D(r_coarse.KnotsU, r_coarse.DegreeU).first : r_coarse.KnotsU;
            Vector knots_v = elevate ? ComputeDegreeElevationMatrix1D(r_coarse.KnotsV, r_coarse.DegreeV).first : r_coarse.KnotsV;
            const bool bisect = !SameKnots(knots_u, r_fine.KnotsU) || !SameKnots(knots_v, r_fine.KnotsV);
            if (bisect) {
                knots_u = BisectKnots(knots_u);
                knots_v = BisectKnots(knots_v);
            }
            KRATOS_ERROR_IF(!SameKnots(knots_u, r_fine.KnotsU) || !SameKnots(knots_v, r_fine.KnotsV))
                << "THBSurfaceGeometry::InsertKnotsGlobal: level " << l << " is not obtained from level "
                << l - 1 << " by uniform knot bisection and/or degree elevation." << std::endl;
            level_steps.emplace_back(elevate, bisect);
        }

        // Full control point grid of level 0: active points from the packed points, inactive ones from the snapshot
        const THBLevel level_0 = mLevels[0];
        const SizeType num_cps_u = NumberOfControlPointsU(0);
        const SizeType num_cps_v = NumberOfControlPointsV(0);
        const bool is_rational = (level_0.Weights.size() > 0);
        PointerVector<NodeType> full_points;
        full_points.resize(num_cps_u * num_cps_v);
        Vector full_weights(num_cps_u * num_cps_v);
        for (SizeType flat = 0; flat < num_cps_u * num_cps_v; ++flat) {
            full_weights[flat] = is_rational ? level_0.Weights[flat] : 1.0;
            if (mActiveFunctions[0][flat]) {
                const auto& r_point = *this->pGetPoint(mActiveOffset[0] + static_cast<SizeType>(mActiveLocalIndex[0][flat]));
                full_points(flat) = Kratos::make_intrusive<NodeType>(0, r_point.X(), r_point.Y(), r_point.Z());
            } else {
                const auto& r_coordinates = level_0.CoordsSnapshot[flat];
                full_points(flat) = Kratos::make_intrusive<NodeType>(0, r_coordinates[0], r_coordinates[1], r_coordinates[2]);
            }
        }

        // Knots inserted uniformly into every span of level 0
        const auto knots_to_insert = [](const Vector& rKnots, const SizeType NbPerSpan) {
            std::vector<double> boundaries, knots;
            for (SizeType k = 0; k < rKnots.size(); ++k)
                if (boundaries.empty() || rKnots[k] > boundaries.back() + 1e-12)
                    boundaries.push_back(rKnots[k]);
            for (SizeType i = 0; i + 1 < boundaries.size(); ++i)
                for (SizeType j = 1; j <= NbPerSpan; ++j)
                    knots.push_back(boundaries[i] + (boundaries[i + 1] - boundaries[i]) * j / (NbPerSpan + 1));
            return knots;
        };

        PointerVector<NodeType> points_after_u = full_points;
        Vector knots_u_refined = level_0.KnotsU;
        Vector weights_after_u = full_weights;
        if (NbPerSpanU > 0) {
            auto p_surface = Kratos::make_shared<TempSurfType>(
                full_points, level_0.DegreeU, level_0.DegreeV, level_0.KnotsU, level_0.KnotsV, full_weights);
            std::vector<double> inserted_knots_u = knots_to_insert(level_0.KnotsU, NbPerSpanU);
            NurbsSurfaceRefinementUtilities::KnotRefinementU(*p_surface, inserted_knots_u,
                points_after_u, knots_u_refined, weights_after_u);
        }
        PointerVector<NodeType> points_refined = points_after_u;
        Vector knots_v_refined = level_0.KnotsV;
        Vector weights_refined = weights_after_u;
        if (NbPerSpanV > 0) {
            auto p_surface = Kratos::make_shared<TempSurfType>(
                points_after_u, level_0.DegreeU, level_0.DegreeV, knots_u_refined, level_0.KnotsV, weights_after_u);
            std::vector<double> inserted_knots_v = knots_to_insert(level_0.KnotsV, NbPerSpanV);
            NurbsSurfaceRefinementUtilities::KnotRefinementV(*p_surface, inserted_knots_v,
                points_refined, knots_v_refined, weights_refined);
        }

        // Replace all control points by the refined level 0
        for (auto& r_point : this->Points())
            r_point.Set(TO_ERASE, true);
        rModelPart.RemoveNodesFromAllLevels(TO_ERASE);

        ModelPart& r_root_model_part = rModelPart.GetRootModelPart();
        IndexType next_id = 1;
        for (const auto& r_node : r_root_model_part.Nodes())
            next_id = std::max(next_id, r_node.Id() + 1);
        PointsArrayType level_0_points;
        for (SizeType i = 0; i < points_refined.size(); ++i)
            level_0_points.push_back(rModelPart.CreateNewNode(next_id++, points_refined[i][0], points_refined[i][1], points_refined[i][2]));

        // Rebuild the hierarchy: refined level 0, the finer levels with their original steps and the refinement domains
        const RefinementDomainContainer refinement_domains = mRefinementDomains;
        mLevels.clear();
        mActiveFunctions.clear();
        mRefinementDomains.clear();
        mTruncationData.clear();
        mActiveOffset.clear();
        mActiveLocalIndex.clear();
        mIsEliminated = false;

        this->Points() = level_0_points;
        mLevels.push_back(THBLevel{level_0.DegreeU, level_0.DegreeV, knots_u_refined, knots_v_refined,
                                   is_rational ? weights_refined : Vector()});
        mActiveFunctions.push_back(std::vector<bool>(level_0_points.size(), true));
        auto& r_snapshot = mLevels[0].CoordsSnapshot;
        for (const auto& r_point : level_0_points)
            r_snapshot.push_back({r_point.X(), r_point.Y(), r_point.Z()});

        for (const auto& [elevate, bisect] : level_steps) {
            if (elevate && bisect)
                AddLevelByKRefinement(rModelPart, 1);
            else if (elevate)
                AddLevelByPRefinement(rModelPart, 1);
            else
                AddLevelByHRefinement(1, rModelPart, 1);
        }

        mRefinementDomains = refinement_domains;
        ComputeActiveFunctions();
        ComputeTruncationData();
        EliminateInactiveFunctions(rModelPart);
    }

    /// True if both knot vectors are equal up to a tolerance.
    static bool SameKnots(const Vector& rKnotsA, const Vector& rKnotsB)
    {
        if (rKnotsA.size() != rKnotsB.size())
            return false;
        for (SizeType i = 0; i < rKnotsA.size(); ++i)
            if (std::abs(rKnotsA[i] - rKnotsB[i]) > 1e-10)
                return false;
        return true;
    }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

    void PrintData(std::ostream& rOStream) const override
    {
        for (SizeType l = 0; l < mLevels.size(); ++l) {
            rOStream << "  Level " << l
                     << ": p=" << mLevels[l].DegreeU << " q=" << mLevels[l].DegreeV
                     << " nKU=" << mLevels[l].KnotsU.size()
                     << " nKV=" << mLevels[l].KnotsV.size() << "\n";
        }
        for (const auto& dom : mRefinementDomains) {
            rOStream << "  Omega (level " << dom.Level << ") = ["
                     << dom.MinU << "," << dom.MaxU << "] x ["
                     << dom.MinV << "," << dom.MaxV << "]\n";
        }
    }

    ///@}

private:
    ///@name Private Member Variables
    ///@{

    THBLevelContainer         mLevels;
    RefinementDomainContainer mRefinementDomains;
    std::vector<std::vector<bool>> mActiveFunctions;

    bool                           mIsEliminated = false;
    std::vector<SizeType>          mActiveOffset;
    std::vector<std::vector<int>>  mActiveLocalIndex;

    std::vector<std::vector<TruncationEntryContainer>> mTruncationData;

    ///@}
    ///@name Private Helpers
    ///@{

    /// Shared implementation for all AddLevelByHRefinement overloads.
    /// TNodeFactory: callable (IndexType id, double x, double y, double z) -> NodeType::Pointer
    template<typename TNodeFactory>
    void AddLevelByHRefinementImpl(
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        const Vector& rWeights,
        TNodeFactory CreateNode,
        IndexType NextNodeId = 0)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByHRefinement: no base level defined." << std::endl;
        KRATOS_ERROR_IF(mIsEliminated)
            << "THBSurfaceGeometry::AddLevelByHRefinement: cannot add levels after EliminateInactiveFunctions." << std::endl;

        const SizeType last_level_index   = mLevels.size() - 1;
        const THBLevel& previous_level    = mLevels[last_level_index];
        const SizeType polynomial_degree_u = previous_level.DegreeU;
        const SizeType polynomial_degree_v = previous_level.DegreeV;

        const Matrix M_U = ComputeRefinementMatrix1D(previous_level.KnotsU, rKnotsU, polynomial_degree_u);
        const Matrix M_V = ComputeRefinementMatrix1D(previous_level.KnotsV, rKnotsV, polynomial_degree_v);

        AppendRefinedLevel(M_U, M_V, polynomial_degree_u, polynomial_degree_v, rKnotsU, rKnotsV, CreateNode, NextNodeId);
    }

    /**
     * @brief Appends a new level whose basis is obtained from the last level by the
     *        1D refinement matrices M_U and M_V (knot insertion, degree elevation or both).
     *
     * The control points are mapped in homogeneous coordinates, P^w' = (M_V x M_U) P^w,
     * so that rational (NURBS) levels reproduce the geometry exactly and the refined
     * weights w' = (M_V x M_U) w are stored for the new level.
     */
    template<typename TNodeFactory>
    void AppendRefinedLevel(
        const Matrix& rMU,
        const Matrix& rMV,
        const SizeType DegreeU,
        const SizeType DegreeV,
        const Vector& rKnotsU,
        const Vector& rKnotsV,
        TNodeFactory CreateNode,
        IndexType NextNodeId)
    {
        const SizeType last_level_index = mLevels.size() - 1;
        const THBLevel& previous_level  = mLevels[last_level_index];
        const SizeType num_cps_u_coarse = rMU.size2();
        const SizeType num_cps_v_coarse = rMV.size2();
        const SizeType num_cps_u_fine   = rMU.size1();
        const SizeType num_cps_v_fine   = rMV.size1();

        const SizeType coarse_cp_offset = ControlPointOffset(last_level_index);

        IndexType next_node_id = NextNodeId;
        if (next_node_id == 0) {
            next_node_id = 1;
            for (SizeType i = 0; i < this->PointsNumber(); ++i)
                next_node_id = std::max(next_node_id, this->GetPoint(i).Id() + IndexType(1));
        }

        // P'_{j_v, j_u} = sum_{i_v, i_u} M_V[j_v, i_v] * M_U[j_u, i_u] * P_{i_v, i_u}
        const bool is_rational = (previous_level.Weights.size() > 0);
        Vector new_weights;
        if (is_rational)
            new_weights.resize(num_cps_u_fine * num_cps_v_fine, false);

        std::vector<std::array<double, 3>> fine_coords_snapshot;
        fine_coords_snapshot.reserve(num_cps_u_fine * num_cps_v_fine);

        for (SizeType j_v = 0; j_v < num_cps_v_fine; ++j_v) {
            for (SizeType j_u = 0; j_u < num_cps_u_fine; ++j_u) {
                double x = 0.0, y = 0.0, z = 0.0, weight_new = 0.0;
                for (SizeType i_v = 0; i_v < num_cps_v_coarse; ++i_v) {
                    const double coeff_v = rMV(j_v, i_v);
                    if (std::abs(coeff_v) < 1e-15) continue;
                    for (SizeType i_u = 0; i_u < num_cps_u_coarse; ++i_u) {
                        const double coeff = coeff_v * rMU(j_u, i_u);
                        if (std::abs(coeff) < 1e-15) continue;
                        const SizeType flat = i_v * num_cps_u_coarse + i_u;
                        const auto& pt = this->GetPoint(coarse_cp_offset + flat);
                        const double weight = is_rational ? previous_level.Weights[flat] : 1.0;
                        x += coeff * weight * pt.X();
                        y += coeff * weight * pt.Y();
                        z += coeff * weight * pt.Z();
                        weight_new += coeff * weight;
                    }
                }
                const double inv_w = is_rational ? 1.0 / weight_new : 1.0;
                this->Points().push_back(CreateNode(next_node_id++, x * inv_w, y * inv_w, z * inv_w));
                fine_coords_snapshot.push_back({x * inv_w, y * inv_w, z * inv_w});
                if (is_rational)
                    new_weights[j_v * num_cps_u_fine + j_u] = weight_new;
            }
        }

        mLevels.push_back(THBLevel{
            DegreeU, DegreeV, rKnotsU, rKnotsV,
            is_rational ? new_weights : Vector()});
        mLevels.back().CoordsSnapshot = std::move(fine_coords_snapshot);
        mActiveFunctions.push_back(
            std::vector<bool>(num_cps_u_fine * num_cps_v_fine, true));
    }

    /// Returns a new internal-format knot vector with the midpoint of every unique
    /// span inserted (uniform bisection / h-refinement by factor 2).
    static Vector BisectKnots(const Vector& rKnots)
    {
        std::vector<double> result;
        result.reserve(rKnots.size() * 2);
        for (SizeType i = 0; i + 1 < rKnots.size(); ++i) {
            result.push_back(rKnots[i]);
            if (rKnots[i + 1] - rKnots[i] > 1e-10)
                result.push_back(0.5 * (rKnots[i] + rKnots[i + 1]));
        }
        result.push_back(rKnots[rKnots.size() - 1]);
        Vector v(result.size());
        for (SizeType i = 0; i < result.size(); ++i) v[i] = result[i];
        return v;
    }

    /**
     * @brief Computes the 1-D B-spline refinement matrix M (n_fine x n_coarse).
     *
     * Given internal-format knot vectors for a coarse and a fine level (fine must be
     * a refinement of coarse), returns the matrix M such that:
     *   P_fine[j] = sum_i  M[j, i] * P_coarse[i]
     *
     * Algorithm: iterative single-knot insertion (Boehm's algorithm).
     */
    static Matrix ComputeRefinementMatrix1D(
        const Vector& rCoarseKnots,
        const Vector& rFineKnots,
        const SizeType polynomial_degree)
    {
        const SizeType num_cps_coarse = rCoarseKnots.size() - polynomial_degree + 1;

        // Convert internal → external format: prepend/append first/last knot
        auto to_ext = [](const Vector& k) {
            std::vector<double> ext;
            ext.reserve(k.size() + 2);
            ext.push_back(k[0]);
            for (SizeType i = 0; i < k.size(); ++i) ext.push_back(k[i]);
            ext.push_back(k[k.size() - 1]);
            return ext;
        };

        const std::vector<double> ext_coarse = to_ext(rCoarseKnots);
        const std::vector<double> ext_fine   = to_ext(rFineKnots);

        // new_knots = ext_fine multiset minus ext_coarse multiset (both sorted)
        std::vector<double> new_knots;
        {
            SizeType ci = 0;
            for (SizeType fi = 0; fi < ext_fine.size(); ++fi) {
                if (ci < ext_coarse.size() &&
                    std::abs(ext_fine[fi] - ext_coarse[ci]) < 1e-10) {
                    ++ci;
                } else {
                    new_knots.push_back(ext_fine[fi]);
                }
            }
        }

        // Start with the num_cps_coarse × num_cps_coarse identity; grow by inserting knots.
        Matrix M = ZeroMatrix(num_cps_coarse, num_cps_coarse);
        for (SizeType i = 0; i < num_cps_coarse; ++i) M(i, i) = 1.0;

        std::vector<double> current_knots = ext_coarse;
        SizeType num_current_cps = num_cps_coarse;

        for (const double t : new_knots) {
            // knot_span_index: last index with current_knots[k] <= t
            SizeType knot_span_index = 0;
            for (SizeType i = 0; i + 1 < current_knots.size(); ++i)
                if (current_knots[i] <= t + 1e-10) knot_span_index = i;

            // insertion_matrix: (num_current_cps+1) × num_current_cps
            Matrix insertion_matrix = ZeroMatrix(num_current_cps + 1, num_current_cps);
            const int span_index = static_cast<int>(knot_span_index);
            const int degree     = static_cast<int>(polynomial_degree);
            for (int i = 0; i <= static_cast<int>(num_current_cps); ++i) {
                if (i <= span_index - degree) {
                    insertion_matrix(i, i) = 1.0;
                } else if (i > span_index) {
                    insertion_matrix(i, i - 1) = 1.0;
                } else {
                    // Blend: alpha * P_i + (1-alpha) * P_{i-1}
                    const double knot_span_length =
                        current_knots[i + polynomial_degree] - current_knots[i];
                    const double alpha =
                        (std::abs(knot_span_length) < 1e-15)
                            ? 1.0
                            : (t - current_knots[i]) / knot_span_length;
                    if (i < static_cast<int>(num_current_cps)) insertion_matrix(i, i) = alpha;
                    if (i > 0) insertion_matrix(i, i - 1) = 1.0 - alpha;
                }
            }

            M = prod(insertion_matrix, M);
            current_knots.insert(current_knots.begin() + knot_span_index + 1, t);
            ++num_current_cps;
        }

        return M;  // size n_fine x n_coarse
    }

    /// Returns unique non-zero knot span intervals from an internal-format knot vector.
    static std::vector<NurbsInterval> KnotSpanIntervals(const Vector& rKnots)
    {
        std::vector<NurbsInterval> result;
        for (SizeType i = 0; i + 1 < rKnots.size(); ++i) {
            if (rKnots[i + 1] - rKnots[i] > 1e-10)
                result.emplace_back(rKnots[i], rKnots[i + 1]);
        }
        return result;
    }

    /// Returns true if the closed cell [u_lo,u_hi]×[v_lo,v_hi] is entirely inside (closed)
    bool IsCellInsideRefinedRegion(
        double u_lo, double u_hi,
        double v_lo, double v_hi,
        SizeType min_level,
        double eps = 1e-10) const
    {
        for (const auto& dom : mRefinementDomains)
            if (dom.Level >= min_level &&
                u_lo >= dom.MinU - eps && u_hi <= dom.MaxU + eps &&
                v_lo >= dom.MinV - eps && v_hi <= dom.MaxV + eps)
                return true;
        return false;
    }

    /**
     * @brief Builds multi-level truncation coefficient lists for active coarse CPs.
     *
     * For each active CP i at level l, propagates refinement coefficients through the
     * hierarchy: pending coefficients for inactive level-m CPs are forwarded to level
     * m+1 via the refinement relation; coefficients landing on active CPs are stored as
     * TruncationEntry {m, cp_flat, accumulated_coefficient}.
     */
    void ComputeTruncationData()
    {
        const SizeType num_levels = mLevels.size();

        // Pre-compute per-level dimensions and consecutive refinement matrices.
        // For h-refinement (same degree) use ComputeRefinementMatrix1D;
        // for p-refinement (degree+1) use ComputeDegreeElevationMatrix1D.
        std::vector<SizeType> num_cps_u(num_levels), num_cps_v(num_levels);
        for (SizeType l = 0; l < num_levels; ++l) {
            num_cps_u[l] = mLevels[l].KnotsU.size() - mLevels[l].DegreeU + 1;
            num_cps_v[l] = mLevels[l].KnotsV.size() - mLevels[l].DegreeV + 1;
        }
        std::vector<Matrix> ref_mat_u(num_levels - 1), ref_mat_v(num_levels - 1);
        for (SizeType l = 0; l + 1 < num_levels; ++l) {
            if (mLevels[l + 1].DegreeU == mLevels[l].DegreeU) {
                ref_mat_u[l] = ComputeRefinementMatrix1D(
                    mLevels[l].KnotsU, mLevels[l + 1].KnotsU, mLevels[l].DegreeU);
            } else {
                const auto [elevated_knots_u, M_p_u] = ComputeDegreeElevationMatrix1D(
                    mLevels[l].KnotsU, mLevels[l].DegreeU);
                const Matrix M_h_u = ComputeRefinementMatrix1D(
                    elevated_knots_u, mLevels[l + 1].KnotsU, mLevels[l + 1].DegreeU);
                ref_mat_u[l] = prod(M_h_u, M_p_u);
            }
            if (mLevels[l + 1].DegreeV == mLevels[l].DegreeV) {
                ref_mat_v[l] = ComputeRefinementMatrix1D(
                    mLevels[l].KnotsV, mLevels[l + 1].KnotsV, mLevels[l].DegreeV);
            } else {
                const auto [elevated_knots_v, M_p_v] = ComputeDegreeElevationMatrix1D(
                    mLevels[l].KnotsV, mLevels[l].DegreeV);
                const Matrix M_h_v = ComputeRefinementMatrix1D(
                    elevated_knots_v, mLevels[l + 1].KnotsV, mLevels[l + 1].DegreeV);
                ref_mat_v[l] = prod(M_h_v, M_p_v);
            }
        }

        mTruncationData.resize(num_levels);
        for (SizeType l = 0; l < num_levels; ++l)
            mTruncationData[l].assign(num_cps_u[l] * num_cps_v[l], TruncationEntryContainer{});

        for (SizeType l = 0; l + 1 < num_levels; ++l) {
            for (SizeType coarse_v = 0; coarse_v < num_cps_v[l]; ++coarse_v) {
                for (SizeType coarse_u = 0; coarse_u < num_cps_u[l]; ++coarse_u) {
                    const SizeType coarse_flat = coarse_v * num_cps_u[l] + coarse_u;
                    if (!mActiveFunctions[l][coarse_flat]) continue;

                    auto& entries = mTruncationData[l][coarse_flat];

                    // Initialize pending_coefficients at level l+1 from the l -> l+1 refinement relation.
                    std::unordered_map<SizeType, double> pending_coefficients;
                    for (SizeType fine_v = 0; fine_v < num_cps_v[l + 1]; ++fine_v) {
                        const double cv = ref_mat_v[l](fine_v, coarse_v);
                        if (std::abs(cv) < 1e-15) continue;
                        for (SizeType fine_u = 0; fine_u < num_cps_u[l + 1]; ++fine_u) {
                            const double cu = ref_mat_u[l](fine_u, coarse_u);
                            if (std::abs(cu) < 1e-15) continue;
                            pending_coefficients[fine_v * num_cps_u[l + 1] + fine_u] += cu * cv;
                        }
                    }

                    // Propagate through levels l+1, l+2, ... stopping at active CPs.
                    for (SizeType m = l + 1; m < num_levels; ++m) {
                        std::unordered_map<SizeType, double> next_pending_coefficients;
                        for (const auto& [cp_flat, coeff] : pending_coefficients) {
                            if (std::abs(coeff) < 1e-15) continue;
                            if (mActiveFunctions[m][cp_flat]) {
                                // Active: store as truncation entry.
                                entries.push_back({m, cp_flat, coeff});
                            } else if (m + 1 < num_levels) {
                                // Inactive: propagate through the m -> m+1 refinement relation.
                                const SizeType cp_u = cp_flat % num_cps_u[m];
                                const SizeType cp_v = cp_flat / num_cps_u[m];
                                for (SizeType next_v = 0; next_v < num_cps_v[m + 1]; ++next_v) {
                                    const double kv = ref_mat_v[m](next_v, cp_v);
                                    if (std::abs(kv) < 1e-15) continue;
                                    for (SizeType next_u = 0; next_u < num_cps_u[m + 1]; ++next_u) {
                                        const double ku = ref_mat_u[m](next_u, cp_u);
                                        if (std::abs(ku) < 1e-15) continue;
                                        next_pending_coefficients[next_v * num_cps_u[m + 1] + next_u] += coeff * ku * kv;
                                    }
                                }
                            }
                        }
                        pending_coefficients = std::move(next_pending_coefficients);
                    }
                }
            }
        }
    }

    /**
     * @brief Two-phase THB active-function selection (supports the coexistence scenario).
     *
     * Initialization:
     *   mActiveFunctions[0]   = all true   (level 0 covers the full domain)
     *   mActiveFunctions[l>0] = all false  (activated below)
     *
     * For each level pair (l, l+1):
     *
     *   Phase 1 Children (T^B_{l+1}):
     *     Activate fine CP j at level l+1 if supp(B_j^{l+1}) ⊆ Ω^{≥l+1}.
     *     This is independent of parent status → coexistence is possible.
     *
     *   Phase 2 Parents (T^A_{l+1}):
     *     Deactivate active coarse CP i at level l if supp(B_i^l) ⊆ Ω^{≥l+1}.
     *     CPs whose support straddles the boundary are retained (truncated at eval time).
     *
     * Called automatically by AddRefinementDomain.
     */
    void ComputeActiveFunctions()
    {
        std::fill(mActiveFunctions[0].begin(), mActiveFunctions[0].end(), true);
        for (SizeType l = 1; l < mLevels.size(); ++l)
            std::fill(mActiveFunctions[l].begin(), mActiveFunctions[l].end(), false);

        for (SizeType l = 0; l + 1 < mLevels.size(); ++l) {
            const THBLevel& coarse_level = mLevels[l];
            const THBLevel& fine_level   = mLevels[l + 1];
            const SizeType num_cps_u_coarse = coarse_level.KnotsU.size() - coarse_level.DegreeU + 1;
            const SizeType num_cps_v_coarse = coarse_level.KnotsV.size() - coarse_level.DegreeV + 1;
            const SizeType num_cps_u_fine   = fine_level.KnotsU.size()   - fine_level.DegreeU + 1;
            const SizeType num_cps_v_fine   = fine_level.KnotsV.size()   - fine_level.DegreeV + 1;

            // Phase 1 (T^B_{l+1}): activate fine children
            for (SizeType j_v = 0; j_v < num_cps_v_fine; ++j_v) {
                const double fine_supp_min_v =
                    (j_v == 0) ? fine_level.KnotsV[0] : fine_level.KnotsV[j_v - 1];
                const double fine_supp_max_v =
                    fine_level.KnotsV[std::min(j_v + fine_level.DegreeV, fine_level.KnotsV.size() - 1)];

                for (SizeType j_u = 0; j_u < num_cps_u_fine; ++j_u) {
                    const double fine_supp_min_u =
                        (j_u == 0) ? fine_level.KnotsU[0] : fine_level.KnotsU[j_u - 1];
                    const double fine_supp_max_u =
                        fine_level.KnotsU[std::min(j_u + fine_level.DegreeU, fine_level.KnotsU.size() - 1)];

                    bool support_in_omega = true;
                    for (SizeType k_u = 0; k_u + 1 < fine_level.KnotsU.size() && support_in_omega; ++k_u) {
                        if (fine_level.KnotsU[k_u + 1] - fine_level.KnotsU[k_u] < 1e-10) continue;
                        if (fine_level.KnotsU[k_u] < fine_supp_min_u - 1e-10) continue;
                        if (fine_level.KnotsU[k_u + 1] > fine_supp_max_u + 1e-10) continue;
                        for (SizeType k_v = 0; k_v + 1 < fine_level.KnotsV.size() && support_in_omega; ++k_v) {
                            if (fine_level.KnotsV[k_v + 1] - fine_level.KnotsV[k_v] < 1e-10) continue;
                            if (fine_level.KnotsV[k_v] < fine_supp_min_v - 1e-10) continue;
                            if (fine_level.KnotsV[k_v + 1] > fine_supp_max_v + 1e-10) continue;
                            if (!IsCellInsideRefinedRegion(
                                    fine_level.KnotsU[k_u], fine_level.KnotsU[k_u + 1],
                                    fine_level.KnotsV[k_v], fine_level.KnotsV[k_v + 1],
                                    l + 1))
                                support_in_omega = false;
                        }
                    }
                    if (support_in_omega)
                        mActiveFunctions[l + 1][j_v * num_cps_u_fine + j_u] = true;
                }
            }

            // Phase 2 (T^A_{l+1}): deactivate coarse parents
            for (SizeType i_v = 0; i_v < num_cps_v_coarse; ++i_v) {
                for (SizeType i_u = 0; i_u < num_cps_u_coarse; ++i_u) {
                    if (!mActiveFunctions[l][i_v * num_cps_u_coarse + i_u]) continue;

                    const double support_min_u =
                        (i_u == 0) ? coarse_level.KnotsU[0] : coarse_level.KnotsU[i_u - 1];
                    const double support_max_u =
                        coarse_level.KnotsU[std::min(i_u + coarse_level.DegreeU, coarse_level.KnotsU.size() - 1)];
                    const double support_min_v =
                        (i_v == 0) ? coarse_level.KnotsV[0] : coarse_level.KnotsV[i_v - 1];
                    const double support_max_v =
                        coarse_level.KnotsV[std::min(i_v + coarse_level.DegreeV, coarse_level.KnotsV.size() - 1)];

                    bool all_cells_covered = true;
                    for (SizeType k_u = 0; k_u + 1 < coarse_level.KnotsU.size() && all_cells_covered; ++k_u) {
                        if (coarse_level.KnotsU[k_u + 1] - coarse_level.KnotsU[k_u] < 1e-10) continue;
                        if (coarse_level.KnotsU[k_u] < support_min_u - 1e-10) continue;
                        if (coarse_level.KnotsU[k_u + 1] > support_max_u + 1e-10) continue;
                        for (SizeType k_v = 0; k_v + 1 < coarse_level.KnotsV.size() && all_cells_covered; ++k_v) {
                            if (coarse_level.KnotsV[k_v + 1] - coarse_level.KnotsV[k_v] < 1e-10) continue;
                            if (coarse_level.KnotsV[k_v] < support_min_v - 1e-10) continue;
                            if (coarse_level.KnotsV[k_v + 1] > support_max_v + 1e-10) continue;
                            if (!IsCellInsideRefinedRegion(
                                    coarse_level.KnotsU[k_u], coarse_level.KnotsU[k_u + 1],
                                    coarse_level.KnotsV[k_v], coarse_level.KnotsV[k_v + 1],
                                    l + 1))
                                all_cells_covered = false;
                        }
                    }
                    if (all_cells_covered)
                        mActiveFunctions[l][i_v * num_cps_u_coarse + i_u] = false;
                }
            }
        }
    }

    /// Returns true if (u, v) is strictly inside (open interval) any refinement domain for the given level.
    bool IsInsideDomain(double u, double v, SizeType Level) const
    {
        for (const auto& dom : mRefinementDomains) {
            if (dom.Level == Level &&
                u > dom.MinU && u < dom.MaxU &&
                v > dom.MinV && v < dom.MaxV)
                return true;
        }
        return false;
    }

    /// Returns the number of control points in u for a given level.
    SizeType NumberOfControlPointsU(SizeType Level) const
    {
        return mLevels[Level].KnotsU.size() - mLevels[Level].DegreeU + 1;
    }

    /// Returns the number of control points in v for a given level.
    SizeType NumberOfControlPointsV(SizeType Level) const
    {
        return mLevels[Level].KnotsV.size() - mLevels[Level].DegreeV + 1;
    }

    /// Returns the index offset into this->Points() where level Level's control points begin.
    SizeType ControlPointOffset(SizeType Level) const
    {
        SizeType offset = 0;
        for (SizeType l = 0; l < Level; ++l)
            offset += NumberOfControlPointsU(l) * NumberOfControlPointsV(l);
        return offset;
    }

    /// Computes the 1-D degree elevation matrix M (n_fine x n_coarse) and elevated knot vector.
    /// Elevates from degree p to p+1 using Bezier decomposition + pseudoinverse reconstruction.
    static std::pair<Vector, Matrix> ComputeDegreeElevationMatrix1D(
        const Vector& rCoarseKnots,
        const SizeType p)
    {
        const SizeType p1 = p + 1;

        // Extract unique breakpoints and multiplicities from Kratos-format coarse knots.
        std::vector<double> unique_bp;
        std::vector<SizeType> mults;
        for (SizeType k = 0; k < rCoarseKnots.size(); ++k) {
            if (k == 0 || rCoarseKnots[k] - rCoarseKnots[k - 1] > 1e-10) {
                unique_bp.push_back(rCoarseKnots[k]);
                mults.push_back(1);
            } else {
                mults.back()++;
            }
        }
        const SizeType n_spans  = unique_bp.size() - 1;
        const SizeType n_coarse = rCoarseKnots.size() - p + 1;

        // Bezier knot vector (Kratos format, degree p): each breakpoint p times.
        Vector bezier_knots(unique_bp.size() * p);
        for (SizeType k = 0, idx = 0; k < unique_bp.size(); ++k)
            for (SizeType j = 0; j < p; ++j)
                bezier_knots[idx++] = unique_bp[k];
        const SizeType n_bezier = bezier_knots.size() - p + 1;  // = n_spans * p + 1

        // Coarse -> Bezier insertion matrix (n_bezier × n_coarse).
        const Matrix M_bezier_decomp = ComputeRefinementMatrix1D(rCoarseKnots, bezier_knots, p);

        // Bezier elevation matrix E (n_elev_bezier x n_bezier).
        // For each segment s, p+1 input CPs -> p+2 output CPs via the elevation formula:
        //   out[j] = ((p+1-j)/(p+1)) * in[j] + (j/(p+1)) * in[j-1]
        const SizeType n_elev_bezier = n_spans * p1 + 1;
        Matrix E = ZeroMatrix(n_elev_bezier, n_bezier);
        for (SizeType s = 0; s < n_spans; ++s) {
            const SizeType out_base = s * p1;
            const SizeType in_base  = s * p;
            for (SizeType j = 0; j <= p1; ++j) {
                if (j <= p)
                    E(out_base + j, in_base + j) = double(p1 - j) / double(p1);
                if (j >= 1)
                    E(out_base + j, in_base + j - 1) = double(j) / double(p1);
            }
        }

        // Elevated Bezier knot vector (Kratos format, degree p+1): each breakpoint p+1 times.
        Vector elev_bezier_knots(unique_bp.size() * p1);
        for (SizeType k = 0, idx = 0; k < unique_bp.size(); ++k)
            for (SizeType j = 0; j < p1; ++j)
                elev_bezier_knots[idx++] = unique_bp[k];

        // Fine B-spline knot vector (Kratos format, degree p+1): each breakpoint mult+1 times.
        std::vector<double> fine_vec;
        for (SizeType k = 0; k < unique_bp.size(); ++k)
            for (SizeType j = 0; j < mults[k] + 1; ++j)
                fine_vec.push_back(unique_bp[k]);
        Vector fine_knots(fine_vec.size());
        for (SizeType k = 0; k < fine_vec.size(); ++k) fine_knots[k] = fine_vec[k];
        const SizeType n_fine = fine_knots.size() - p1 + 1;

        // Fine -> elevated Bezier insertion matrix M_ins (n_elev_bezier × n_fine).
        const Matrix M_ins = ComputeRefinementMatrix1D(fine_knots, elev_bezier_knots, p1);

        // Pseudoinverse M_pseudo_inv = (M_ins^T M_ins)^{-1} M_ins^T  (n_fine × n_elev_bezier).
        Matrix MtM = ZeroMatrix(n_fine, n_fine);
        noalias(MtM) = prod(trans(M_ins), M_ins);
        Matrix MtM_inv(n_fine, n_fine);
        double det = 0.0;
        MathUtils<double>::InvertMatrix(MtM, MtM_inv, det);
        Matrix M_pseudo_inv = ZeroMatrix(n_fine, n_elev_bezier);
        noalias(M_pseudo_inv) = prod(MtM_inv, trans(M_ins));

        // Full elevation matrix M = M_pseudo_inv * E * M_bezier_decomp  (n_fine × n_coarse).
        Matrix E_M_bezier_decomp = ZeroMatrix(n_elev_bezier, n_coarse);
        noalias(E_M_bezier_decomp) = prod(E, M_bezier_decomp);
        Matrix M = ZeroMatrix(n_fine, n_coarse);
        noalias(M) = prod(M_pseudo_inv, E_M_bezier_decomp);

        return {fine_knots, M};
    }

    /// Private implementation for p-refinement: elevates last level by 1 in both U and V.
    template<typename TNodeFactory>
    void AddLevelByPRefinementImpl(TNodeFactory CreateNode, IndexType NextNodeId = 0)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByPRefinement: no base level defined." << std::endl;
        KRATOS_ERROR_IF(mIsEliminated)
            << "THBSurfaceGeometry::AddLevelByPRefinement: cannot add levels after EliminateInactiveFunctions." << std::endl;

        const SizeType last_index      = mLevels.size() - 1;
        const THBLevel& previous_level = mLevels[last_index];
        const SizeType p_u = previous_level.DegreeU;
        const SizeType p_v = previous_level.DegreeV;

        const auto [fine_knots_u, M_U] = ComputeDegreeElevationMatrix1D(previous_level.KnotsU, p_u);
        const auto [fine_knots_v, M_V] = ComputeDegreeElevationMatrix1D(previous_level.KnotsV, p_v);

        AppendRefinedLevel(M_U, M_V, p_u + 1, p_v + 1, fine_knots_u, fine_knots_v, CreateNode, NextNodeId);
    }

    /// Private implementation for k-refinement: degree elevation + knot bisection in one step.
    template<typename TNodeFactory>
    void AddLevelKRefinementImpl(TNodeFactory CreateNode, IndexType NextNodeId = 0)
    {
        KRATOS_ERROR_IF(mLevels.empty())
            << "THBSurfaceGeometry::AddLevelByKRefinement: no base level defined." << std::endl;
        KRATOS_ERROR_IF(mIsEliminated)
            << "THBSurfaceGeometry::AddLevelByKRefinement: cannot add levels after EliminateInactiveFunctions." << std::endl;

        const SizeType last_index      = mLevels.size() - 1;
        const THBLevel& previous_level = mLevels[last_index];
        const SizeType p_u = previous_level.DegreeU;
        const SizeType p_v = previous_level.DegreeV;

        // Step 1: degree-elevation matrices for U and V directions.
        const auto [elevated_knots_u, M_p_u] = ComputeDegreeElevationMatrix1D(previous_level.KnotsU, p_u);
        const auto [elevated_knots_v, M_p_v] = ComputeDegreeElevationMatrix1D(previous_level.KnotsV, p_v);
        const SizeType num_cps_u_coarse   = previous_level.KnotsU.size() - p_u + 1;
        const SizeType num_cps_v_coarse   = previous_level.KnotsV.size() - p_v + 1;

        // Step 2: bisect the elevated knot vectors.
        const Vector bisected_knots_u = BisectKnots(elevated_knots_u);
        const Vector bisected_knots_v = BisectKnots(elevated_knots_v);

        // Step 3: h-refinement matrices from elevated to bisected, at elevated degrees.
        const Matrix M_h_u = ComputeRefinementMatrix1D(elevated_knots_u, bisected_knots_u, p_u + 1);
        const Matrix M_h_v = ComputeRefinementMatrix1D(elevated_knots_v, bisected_knots_v, p_v + 1);
        const SizeType num_cps_u_fine = M_h_u.size1();
        const SizeType num_cps_v_fine = M_h_v.size1();

        // Step 4: combined k-refinement matrices M_k_u = M_h_u * M_p_u, M_k_v = M_h_v * M_p_v.
        Matrix M_k_u = ZeroMatrix(num_cps_u_fine, num_cps_u_coarse);
        noalias(M_k_u) = prod(M_h_u, M_p_u);
        Matrix M_k_v = ZeroMatrix(num_cps_v_fine, num_cps_v_coarse);
        noalias(M_k_v) = prod(M_h_v, M_p_v);

        AppendRefinedLevel(M_k_u, M_k_v, p_u + 1, p_v + 1, bisected_knots_u, bisected_knots_v, CreateNode, NextNodeId);
    }

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    THBSurfaceGeometry() : BaseType(PointsArrayType()) {}

    ///@}

}; // class THBSurfaceGeometry

} // namespace Kratos
