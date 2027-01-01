//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
// author:     Riccardo Rossi

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <sstream>
#include <unordered_map>
#include <vector>

// External includes
#include <Eigen/Dense>
#include <Eigen/SVD>

// Project includes
#include "includes/kratos_flags.h"
#include "includes/model_part.h"
#include "includes/default_interface.h"
#include "includes/variables.h"
#include "input_output/logger.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

namespace Internal {

/**
 * @brief BDCSVD configured to compute only the full right unitary V.
 * @details Eigen < 5.0 selects the unitaries to compute through a runtime constructor
 *          argument, while Eigen >= 5.0 moved them back to an 'Options' template
 *          parameter (the runtime overloads are deprecated there). This alias and
 *          factory keep the call sites below portable across both APIs.
 */
#if EIGEN_VERSION_AT_LEAST(5, 0, 0)
using VOnlyBDCSVD = Eigen::BDCSVD<Eigen::MatrixXd, Eigen::ComputeFullV>;
inline VOnlyBDCSVD CreateVOnlyBDCSVD(const Eigen::MatrixXd& rMatrix) { return VOnlyBDCSVD(rMatrix); }
#else
using VOnlyBDCSVD = Eigen::BDCSVD<Eigen::MatrixXd>;
inline VOnlyBDCSVD CreateVOnlyBDCSVD(const Eigen::MatrixXd& rMatrix) { return VOnlyBDCSVD(rMatrix, Eigen::ComputeFullV); }
#endif

} // namespace Internal

///@name Kratos Classes
///@{

/**
 * @class RigidBodyModePinningKernel
 * @ingroup KratosCore
 * @brief Engine of the rigid body mode pinning using element-topology body identification,
 *        local per-body (A * Z_c * Q_c) SVD deflation, coupled-cluster remainder SVD, and
 *        coordinate-deterministic DOF pinning.
 * @details Key determinism guarantees across separate process invocations & thread counts:
 *          1. [COMPILE-TIME DOF SLOT + GAP-CLUSTERED COORDINATE ORDER]
 *             Kratos VariableData::Key() hashes and parallel EquationId / Node::Id() numbers
 *             can vary across runs. Every structural DOF is instead ordered canonically by
 *             1D gap-clustered initial coordinates (X0, Y0, Z0) + compile-time DOF slot
 *             (UX=0, UY=1, UZ=2, RX=3, RY=4, RZ=5) + Node::Id().
 *          2. [CANONICAL ROW & COLUMN TRAVERSAL IN STAGE 1]
 *             Compressed residual blocks W_c = A * (Z_c * Q_c) are assembled in canonical
 *             row order with a numerical noise floor (1e-13 * RefDiag) instead of `row_sq > 0.0`,
 *             so 1e-16 parallel cancellation noise on zero modes never flips `has_coupled_neighbor`
 *             or permutes the rows of W_c fed into BDCSVD.
 *          3. [BASIS-INVARIANT DETERMINISTIC PINNING]
 *             GreedyPinGlobalModes ranks DOFs by their orthogonal-projector leverage scores
 *             ||Z_eff.row(i)||_2^2 (where Z_eff = R * U with R = diag(Z_1, ..., Z_C),
 *             invariant to arbitrary O(r) rotations inside BDCSVD's zero subspace) and breaks
 *             ties within `pivot_tie_rel_tol = 1e-4` using the canonical coordinate +
 *             DOF-slot order.
 */
template<class TSparseMatrixType, class TSystemVectorType>
class RigidBodyModePinningKernel
{
public:
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param ResidualTolerance Relative RESIDUAL tolerance ||A z|| / (scale ||z||) used to accept modes
     */
    explicit RigidBodyModePinningKernel(const double ResidualTolerance = 1.0e-8)
        : mResidualTolerance(ResidualTolerance)
    {
    }

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Builds the rigid body mode matrix Z (n x M), coordinate-based canonical DOF order,
     *        element-topology components, and per-body Dirichlet-reduced candidate bases Q_c.
     */
    void BuildRigidBodyModes(
        TSparseMatrixType& rSystemMatrix,
        const ModelPart::DofsArrayType& rDofSet,
        ModelPart& rModelPart)
    {
        const int domain_size = rModelPart.GetProcessInfo()[DOMAIN_SIZE];
        KRATOS_ERROR_IF_NOT(domain_size == 2 || domain_size == 3)
            << "RigidBodyModePinningSolver: DOMAIN_SIZE must be 2 or 3 (found " << domain_size << ")" << std::endl;

        mNumRigidBodyModes = (domain_size == 2) ? 3 : 6;
        const std::size_t M = mNumRigidBodyModes;
        const std::size_t n = std::min(rSystemMatrix.size1(), rDofSet.size());

        mRigidBodyModes.resize(n, M, false);
        mRigidBodyModes.clear();
        mDofNodeId.resize(n, false);
        std::fill(mDofNodeId.data().begin(), mDofNodeId.data().begin() + n, npos);
        mDofSlot.resize(n, false);
        std::fill(mDofSlot.begin(), mDofSlot.end(), invalid_slot);
        mDofX0.resize(n, false);
        std::fill(mDofX0.begin(), mDofX0.end(), 0.0);
        mDofY0.resize(n, false);
        std::fill(mDofY0.begin(), mDofY0.end(), 0.0);
        mDofZ0.resize(n, false);
        std::fill(mDofZ0.begin(), mDofZ0.end(), 0.0);
        mIsDofFixed.resize(n, false);
        std::fill(mIsDofFixed.begin(), mIsDofFixed.end(), 0);
        mIsStructuralDof.resize(n, false);
        std::fill(mIsStructuralDof.begin(), mIsStructuralDof.end(), 0);
        mFixedModeRows.clear();

        // Compute deformed geometry centroid (for rotational mode conditioning) and
        // undeformed bounding box diagonal (for gap-clustered coordinate ordering).
        // Sort node IDs first so the centroid sum itself is independent of container order.
        const auto& r_nodes = rModelPart.Nodes();
        std::vector<const Node*> sorted_nodes;
        sorted_nodes.reserve(rModelPart.NumberOfNodes());
        for (const auto& r_node : r_nodes) {
            sorted_nodes.push_back(&r_node);
        }
        std::sort(sorted_nodes.begin(), sorted_nodes.end(),
            [](const Node* a, const Node* b) {
                if (a->X0() != b->X0()) return a->X0() < b->X0();
                if (a->Y0() != b->Y0()) return a->Y0() < b->Y0();
                if (a->Z0() != b->Z0()) return a->Z0() < b->Z0();
                return a->Id() < b->Id();
            });

        double cx = 0.0, cy = 0.0, cz = 0.0;
        double min_x0 = 0.0, max_x0 = 0.0;
        double min_y0 = 0.0, max_y0 = 0.0;
        double min_z0 = 0.0, max_z0 = 0.0;

        if (!sorted_nodes.empty()) {
            min_x0 = max_x0 = sorted_nodes[0]->X0();
            min_y0 = max_y0 = sorted_nodes[0]->Y0();
            min_z0 = max_z0 = sorted_nodes[0]->Z0();
            for (const Node* p_node : sorted_nodes) {
                cx += p_node->X();
                cy += p_node->Y();
                cz += p_node->Z();
                min_x0 = std::min(min_x0, p_node->X0()); max_x0 = std::max(max_x0, p_node->X0());
                min_y0 = std::min(min_y0, p_node->Y0()); max_y0 = std::max(max_y0, p_node->Y0());
                min_z0 = std::min(min_z0, p_node->Z0()); max_z0 = std::max(max_z0, p_node->Z0());
            }
            const double inv_n = 1.0 / static_cast<double>(sorted_nodes.size());
            cx *= inv_n;
            cy *= inv_n;
            cz *= inv_n;
        }
        const double dx0 = max_x0 - min_x0;
        const double dy0 = max_y0 - min_y0;
        const double dz0 = max_z0 - min_z0;
        const double bbox_diag = std::sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
        const double coord_tol = 1.0e-9 * std::max(bbox_diag, 1.0);

        std::array<double, 6> z_row;

        for (const auto& r_dof : rDofSet) {
            const auto it_node = r_nodes.find(r_dof.Id());
            if (it_node == r_nodes.end()) {
                continue;
            }
            const auto& r_node = *it_node;
            const double x = r_node.X() - cx;
            const double y = r_node.Y() - cy;
            const double z = r_node.Z() - cz;

            const VariableData& r_variable = r_dof.GetVariable();
            std::uint8_t slot = invalid_slot;
            const bool is_structural = FillRigidBodyModeArray(r_variable, M, x, y, z, z_row, slot);

            const std::size_t eq_id = r_dof.EquationId();
            const bool is_fixed = r_dof.IsFixed();

            if (eq_id < n) {
                mDofNodeId[eq_id] = r_node.Id();
                mDofX0[eq_id] = r_node.X0();
                mDofY0[eq_id] = r_node.Y0();
                mDofZ0[eq_id] = r_node.Z0();
                mIsDofFixed[eq_id] = is_fixed ? 1 : 0;

                if (is_structural) {
                    mDofSlot[eq_id] = slot;
                    mIsStructuralDof[eq_id] = 1;
                }

                // Only populate Z on FREE structural DOFs so active Dirichlet diagonals in
                // BlockBuilderAndSolver never pollute G_c or A*z.
                if (is_structural && !is_fixed) {
                    for (std::size_t a = 0; a < M; ++a) {
                        mRigidBodyModes(eq_id, a) = z_row[a];
                    }
                }
            }

            if (is_fixed && is_structural) {
                bool non_zero = false;
                for (std::size_t a = 0; a < M; ++a) {
                    non_zero = non_zero || (z_row[a] != 0.0);
                }
                if (non_zero) {
                    mFixedModeRows.push_back(FixedModeRow{
                        r_node.Id(), r_node.X0(), r_node.Y0(), r_node.Z0(), slot, z_row
                    });
                }
            }
        }

        // Sort fixed rows canonically by undeformed coordinates + compile-time slot (never Variable::Key()!)
        SortFixedModeRowsCanonically(coord_tol);

        // Build coordinate-first canonical ordering for both structural DOFs and all DOFs
        BuildCanonicalDofOrder(n, coord_tol);

        // Partition bodies from element connectivity and precompute per-body candidate subspaces
        BuildElementTopologyComponents(n, rModelPart, coord_tol);
        if (mUseElementTopology && mHasElementComponents) {
            mNumComponents = mElementNumComponents;
            mDofComponent = mElementDofComponent;
            BuildCandidateSubspaces(mElementNodeToComponent);
        } else {
            mCandidateSubspacesReady = false;
        }
    }

    /**
     * @brief Pins the unconstrained rigid body modes in place, modifying rA, rX, and rB.
     */
    void PinRigidBodyModes(
        TSparseMatrixType& rA,
        TSystemVectorType& rX,
        TSystemVectorType& rB,
        const int EchoLevel)
    {
        KRATOS_ERROR_IF(mRigidBodyModes.size1() != rA.size1() || mNumRigidBodyModes == 0)
            << "RigidBodyModePinningSolver: the additional data must be provided "
               "(ProvideAdditionalData / PrepareAdditionalData) before InitializeSolutionStep "
               "(node data missing; modes " << mRigidBodyModes.size1() << "x" << mNumRigidBodyModes
            << ", matrix " << rA.size1() << ")" << std::endl;

        const bool using_elem_topo = mUseElementTopology && mHasElementComponents;

        if (using_elem_topo && !mCandidateSubspacesReady) {
            mNumComponents = mElementNumComponents;
            mDofComponent = mElementDofComponent;
            BuildCandidateSubspaces(mElementNodeToComponent);
        } else if (!using_elem_topo) {
            BuildMatrixGraphFallbackComponents(rA);
        }

        double ref_diag = 0.0;
        double max_diag = 0.0;
        ComputeDiagonalScales(rA, ref_diag, max_diag);

        RecomputeModes(rA, ref_diag);

        ApplyPinning(rA, rX, rB, mPinned, mNumPinned, ref_diag, max_diag);

        KRATOS_INFO_IF("RigidBodyModePinningKernel", EchoLevel > 0)
            << "Pinned " << mNumPinned << " dofs across " << mNumComponents
            << " structural components (" << (using_elem_topo ? "element-topology" : "graph-fallback")
            << ") | candidates = " << mNumCandidates
            << ", local modes = " << mNumLocalAccepted
            << ", coupled tested = " << mNumTested
            << ", accepted modes = " << mUnconstrainedModes.cols()
            << ", rejected = " << mNumRejectedModes
            << ", relative residual = " << mLastModeResidual
            << std::endl;

        if (EchoLevel > 1) {
            static constexpr std::array<const char*, 6> slot_names = {
                "DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z",
                "ROTATION_X", "ROTATION_Y", "ROTATION_Z"
            };
            std::stringstream buffer;
            for (const std::size_t p : mCanonicalStructuralDofs) {
                if (mPinned[p]) {
                    const std::uint8_t s = mDofSlot[p];
                    buffer << "  dof " << p << " (node " << mDofNodeId[p]
                           << ", " << (s < 6 ? slot_names[s] : "UNKNOWN")
                           << ", X0 = [" << mDofX0[p] << ", " << mDofY0[p] << ", " << mDofZ0[p] << "])\n";
                }
            }
            KRATOS_INFO("RigidBodyModePinningKernel")
                << "Pinned dofs:\n" << buffer.str() << std::endl;
        }
    }

    /**
     * @brief Projects all global unconstrained rigid body modes Z_eff = R * U out of rX.
     */
    void FilterRigidBodyContent(TSystemVectorType& rX) const
    {
        const std::size_t n = rX.size();
        const std::size_t M = mNumRigidBodyModes;

        if (mUnconstrainedModes.cols() == 0 || mRigidBodyModes.size1() != n || mDofComponent.size() != n) {
            return;
        }

        // Pass 1: y = R^T * x (accumulated in coordinate-canonical DOF order)
        Eigen::VectorXd r_tx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(mNumComponents * M));
        for (const std::size_t i : mCanonicalStructuralDofs) {
            const double x_i = rX[i];
            if (x_i != 0.0 && !mIsDofFixed[i]) {
                const auto base = static_cast<Eigen::Index>(mDofComponent[i] * M);
                for (std::size_t b = 0; b < M; ++b) {
                    r_tx(base + static_cast<Eigen::Index>(b)) += x_i * mRigidBodyModes(i, b);
                }
            }
        }

        const Eigen::VectorXd gamma = mUnconstrainedModes.transpose() * r_tx;
        const Eigen::VectorXd combo = mUnconstrainedModes * gamma;

        // Pass 2: x <- x - R * combo
        IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
            if (mIsDofFixed[i]) return;
            const auto base = static_cast<Eigen::Index>(mDofComponent[i] * M);
            double s = 0.0;
            for (std::size_t b = 0; b < M; ++b) {
                s += mRigidBodyModes(i, b) * combo(base + static_cast<Eigen::Index>(b));
            }
            rX[i] -= s;
        });
    }

    /**
     * @brief Discards all system-dependent cached data, keeping the configuration.
     */
    void Clear()
    {
        mNumRigidBodyModes = 0;
        mRigidBodyModes.resize(0, 0, false);
        mDofNodeId.resize(0, false);
        mDofSlot.resize(0, false);
        mDofX0.resize(0, false);
        mDofY0.resize(0, false);
        mDofZ0.resize(0, false);
        mCanonicalStructuralDofs.clear();
        mCanonicalAllDofs.clear();
        mIsDofFixed.resize(0, false);
        mIsStructuralDof.resize(0, false);
        mFixedModeRows.clear();

        mHasElementComponents = false;
        mElementNumComponents = 0;
        mElementDofComponent.resize(0, false);
        mElementNodeToComponent.clear();

        mCandidateSubspacesReady = false;
        mComponentQ.clear();
        mWhitenedModes.resize(0, 0);

        mNumComponents = 0;
        mDofComponent.resize(0, false);
        mUnconstrainedModes.resize(0, 0);
        mPinned.resize(0, false);
        mNumPinned = 0;

        mLastModeResidual = 0.0;
        mNumCandidates = 0;
        mNumLocalAccepted = 0;
        mNumTested = 0;
        mNumRejectedModes = 0;
    }

    ///@}
    ///@name Access
    ///@{

    void SetResidualTolerance(double NewResidualTolerance) { mResidualTolerance = NewResidualTolerance; }
    double GetResidualTolerance() const { return mResidualTolerance; }

    void SetUseElementTopology(bool UseElementTopology)
    {
        if (mUseElementTopology != UseElementTopology) {
            mUseElementTopology = UseElementTopology;
            mCandidateSubspacesReady = false;
        }
    }
    bool GetUseElementTopology() const { return mUseElementTopology; }

    void SetMaxSvdCandidates(std::size_t MaxSvdCandidates) { mMaxSvdCandidates = MaxSvdCandidates; }
    std::size_t GetMaxSvdCandidates() const { return mMaxSvdCandidates; }

    bool HasUnconstrainedModes() const { return mUnconstrainedModes.cols() > 0; }

    std::size_t GetNumberOfComponents() const { return mNumComponents; }
    std::size_t GetNumberOfUnconstrainedModes() const { return static_cast<std::size_t>(mUnconstrainedModes.cols()); }
    std::size_t GetNumberOfPinnedDofs() const { return mNumPinned; }
    std::size_t GetNumberOfRejectedModes() const { return mNumRejectedModes; }
    double GetLastModeResidual() const { return mLastModeResidual; }

    ///@}

private:
    ///@name Private Static Helpers
    ///@{

    static constexpr std::size_t npos = std::numeric_limits<std::size_t>::max();
    static constexpr std::uint8_t invalid_slot = 255;
    static constexpr double pin_diagonal_ratio = 1.0e-3;
    static constexpr std::size_t max_workspace_bytes = 256ULL * 1024ULL * 1024ULL;

    struct FixedModeRow
    {
        std::size_t node_id;
        double x0;
        double y0;
        double z0;
        std::uint8_t slot;
        std::array<double, 6> values;
    };

    static std::size_t Find(DenseVector<std::size_t>& rParent, std::size_t i)
    {
        while (rParent[i] != i) {
            rParent[i] = rParent[rParent[i]];
            i = rParent[i];
        }
        return i;
    }

    static void Unite(DenseVector<std::size_t>& rParent, const std::size_t I, const std::size_t J)
    {
        const std::size_t ri = Find(rParent, I);
        const std::size_t rj = Find(rParent, J);
        if (ri != rj) {
            rParent[std::max(ri, rj)] = std::min(ri, rj);
        }
    }

    /**
     * @brief Assigns BOTH the rigid body row AND a compile-time DOF slot (0..5) so
     *        tie-breaking never relies on runtime-hashed VariableData::Key() values!
     */
    static bool FillRigidBodyModeArray(
        const VariableData& rVariable,
        const std::size_t M,
        const double X,
        const double Y,
        const double Z,
        std::array<double, 6>& rRow,
        std::uint8_t& rSlot)
    {
        rRow.fill(0.0);
        rSlot = invalid_slot;
        if (M == 3) {
            if (rVariable == DISPLACEMENT_X) {
                rRow[0] = 1.0; rRow[2] = -Y; rSlot = 0; return true;
            } else if (rVariable == DISPLACEMENT_Y) {
                rRow[1] = 1.0; rRow[2] = X;  rSlot = 1; return true;
            } else if (rVariable == ROTATION_Z) {
                rRow[2] = 1.0;               rSlot = 5; return true;
            }
        } else {
            if (rVariable == DISPLACEMENT_X) {
                rRow[0] = 1.0; rRow[4] = Z;  rRow[5] = -Y; rSlot = 0; return true;
            } else if (rVariable == DISPLACEMENT_Y) {
                rRow[1] = 1.0; rRow[3] = -Z; rRow[5] = X;  rSlot = 1; return true;
            } else if (rVariable == DISPLACEMENT_Z) {
                rRow[2] = 1.0; rRow[3] = Y;  rRow[4] = -X; rSlot = 2; return true;
            } else if (rVariable == ROTATION_X) {
                rRow[3] = 1.0;                             rSlot = 3; return true;
            } else if (rVariable == ROTATION_Y) {
                rRow[4] = 1.0;                             rSlot = 4; return true;
            } else if (rVariable == ROTATION_Z) {
                rRow[5] = 1.0;                             rSlot = 5; return true;
            }
        }
        return false;
    }

    /**
     * @brief 1D gap-clustering rank assignment without rounding-grid boundary cliffs:
     *        any two coordinates separated by <= Tol receive the EXACT same integer rank,
     *        and any two coordinates separated by > Tol receive strictly ordered ranks.
     */
    static void ComputeCoordinateClusterRanks(
        const DenseVector<double>& rCoords,
        const double Tol,
        std::vector<std::size_t>& rRanks)
    {
        const std::size_t n = rCoords.size();
        rRanks.assign(n, 0);
        if (n == 0) return;

        std::vector<std::size_t> order(n);
        std::iota(order.begin(), order.end(), std::size_t(0));
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return rCoords[a] < rCoords[b];
        });

        std::size_t current_rank = 0;
        rRanks[order[0]] = 0;
        for (std::size_t k = 1; k < n; ++k) {
            if (rCoords[order[k]] - rCoords[order[k - 1]] > Tol) {
                ++current_rank;
            }
            rRanks[order[k]] = current_rank;
        }
    }

    ///@}
    ///@name Private Operations
    ///@{

    void SortFixedModeRowsCanonically(const double CoordTol)
    {
        if (mFixedModeRows.size() <= 1) return;

        const std::size_t m = mFixedModeRows.size();
        DenseVector<double> fx(m), fy(m), fz(m);
        for (std::size_t i = 0; i < m; ++i) {
            fx[i] = mFixedModeRows[i].x0;
            fy[i] = mFixedModeRows[i].y0;
            fz[i] = mFixedModeRows[i].z0;
        }
        std::vector<std::size_t> rx, ry, rz;
        ComputeCoordinateClusterRanks(fx, CoordTol, rx);
        ComputeCoordinateClusterRanks(fy, CoordTol, ry);
        ComputeCoordinateClusterRanks(fz, CoordTol, rz);

        std::vector<std::size_t> perm(m);
        std::iota(perm.begin(), perm.end(), std::size_t(0));
        std::sort(perm.begin(), perm.end(), [&](std::size_t a, std::size_t b) {
            if (rx[a] != rx[b]) return rx[a] < rx[b];
            if (ry[a] != ry[b]) return ry[a] < ry[b];
            if (rz[a] != rz[b]) return rz[a] < rz[b];
            if (mFixedModeRows[a].slot != mFixedModeRows[b].slot) {
                return mFixedModeRows[a].slot < mFixedModeRows[b].slot;
            }
            return mFixedModeRows[a].node_id < mFixedModeRows[b].node_id;
        });

        std::vector<FixedModeRow> sorted(m);
        for (std::size_t i = 0; i < m; ++i) {
            sorted[i] = mFixedModeRows[perm[i]];
        }
        mFixedModeRows.swap(sorted);
    }

    /**
     * @brief Builds coordinate-canonical DOF lists sorted by:
     *        (ClusterRank(X0), ClusterRank(Y0), ClusterRank(Z0), DofSlot(0..5), NodeId, EqId).
     * @details Completely invariant to VariableData::Key(), parallel EquationId assignment,
     *          and dynamic Node::Id() numbering across separate runs.
     */
    void BuildCanonicalDofOrder(const std::size_t N, const double CoordTol)
    {
        std::vector<std::size_t> rx, ry, rz;
        ComputeCoordinateClusterRanks(mDofX0, CoordTol, rx);
        ComputeCoordinateClusterRanks(mDofY0, CoordTol, ry);
        ComputeCoordinateClusterRanks(mDofZ0, CoordTol, rz);

        auto canonical_less = [&](const std::size_t a, const std::size_t b) {
            if (mIsStructuralDof[a] != mIsStructuralDof[b]) {
                return mIsStructuralDof[a] > mIsStructuralDof[b];
            }
            if (rx[a] != rx[b]) return rx[a] < rx[b];
            if (ry[a] != ry[b]) return ry[a] < ry[b];
            if (rz[a] != rz[b]) return rz[a] < rz[b];
            if (mDofSlot[a] != mDofSlot[b]) return mDofSlot[a] < mDofSlot[b];
            if (mDofNodeId[a] != mDofNodeId[b]) return mDofNodeId[a] < mDofNodeId[b];
            return a < b;
        };

        mCanonicalAllDofs.resize(N);
        std::iota(mCanonicalAllDofs.begin(), mCanonicalAllDofs.end(), std::size_t(0));
        std::sort(mCanonicalAllDofs.begin(), mCanonicalAllDofs.end(), canonical_less);

        mCanonicalStructuralDofs.clear();
        mCanonicalStructuralDofs.reserve(N);
        for (const std::size_t i : mCanonicalAllDofs) {
            if (mIsStructuralDof[i]) {
                mCanonicalStructuralDofs.push_back(i);
            }
        }
    }

    /**
     * @brief Partitions bodies strictly from active rModelPart.Elements(), assigning
     *        component IDs [0 .. C-1] in coordinate-canonical node order.
     */
    void BuildElementTopologyComponents(const std::size_t N, ModelPart& rModelPart, const double CoordTol)
    {
        mHasElementComponents = false;
        mElementNodeToComponent.clear();

        if (rModelPart.NumberOfElements() == 0 || rModelPart.NumberOfNodes() == 0) {
            return;
        }

        const std::size_t num_nodes = rModelPart.NumberOfNodes();
        std::vector<const Node*> nodes_vec;
        nodes_vec.reserve(num_nodes);
        DenseVector<double> nx(num_nodes), ny(num_nodes), nz(num_nodes);
        std::size_t idx_fill = 0;
        for (const auto& r_node : rModelPart.Nodes()) {
            nodes_vec.push_back(&r_node);
            nx[idx_fill] = r_node.X0();
            ny[idx_fill] = r_node.Y0();
            nz[idx_fill] = r_node.Z0();
            ++idx_fill;
        }

        std::vector<std::size_t> rx, ry, rz;
        ComputeCoordinateClusterRanks(nx, CoordTol, rx);
        ComputeCoordinateClusterRanks(ny, CoordTol, ry);
        ComputeCoordinateClusterRanks(nz, CoordTol, rz);

        std::vector<std::size_t> node_order(num_nodes);
        std::iota(node_order.begin(), node_order.end(), std::size_t(0));
        std::sort(node_order.begin(), node_order.end(), [&](std::size_t a, std::size_t b) {
            if (rx[a] != rx[b]) return rx[a] < rx[b];
            if (ry[a] != ry[b]) return ry[a] < ry[b];
            if (rz[a] != rz[b]) return rz[a] < rz[b];
            return nodes_vec[a]->Id() < nodes_vec[b]->Id();
        });

        std::vector<std::size_t> idx_to_node_id(num_nodes);
        std::unordered_map<std::size_t, std::size_t> node_id_to_idx;
        node_id_to_idx.reserve(num_nodes);
        for (std::size_t p = 0; p < num_nodes; ++p) {
            const std::size_t nid = nodes_vec[node_order[p]]->Id();
            idx_to_node_id[p] = nid;
            node_id_to_idx.emplace(nid, p);
        }

        DenseVector<std::size_t> node_parent(num_nodes);
        std::iota(node_parent.begin(), node_parent.end(), std::size_t(0));

        std::size_t united_elements = 0;
        for (const auto& r_elem : rModelPart.Elements()) {
            if (r_elem.IsDefined(ACTIVE) && !r_elem.Is(ACTIVE)) {
                continue;
            }
            const auto& r_geom = r_elem.GetGeometry();
            std::size_t first_p = npos;
            for (std::size_t k = 0; k < r_geom.size(); ++k) {
                auto it = node_id_to_idx.find(r_geom[k].Id());
                if (it != node_id_to_idx.end()) {
                    if (first_p == npos) {
                        first_p = it->second;
                    } else {
                        Unite(node_parent, first_p, it->second);
                    }
                }
            }
            if (first_p != npos) {
                ++united_elements;
            }
        }

        if (united_elements == 0) {
            return;
        }

        DenseVector<std::size_t> root_to_comp(num_nodes);
        std::fill(root_to_comp.begin(), root_to_comp.end(), npos);
        mElementDofComponent.resize(N, false);
        std::fill(mElementDofComponent.begin(), mElementDofComponent.end(), std::size_t(0));
        std::size_t num_comps = 0;

        for (const std::size_t i : mCanonicalStructuralDofs) {
            if (mDofNodeId[i] == npos) continue;
            auto it = node_id_to_idx.find(mDofNodeId[i]);
            if (it == node_id_to_idx.end()) continue;

            const std::size_t root = Find(node_parent, it->second);
            if (root_to_comp[root] == npos) {
                root_to_comp[root] = num_comps++;
            }
            mElementDofComponent[i] = root_to_comp[root];
        }

        if (num_comps == 0) {
            return;
        }

        mElementNodeToComponent.reserve(num_nodes);
        for (std::size_t p = 0; p < num_nodes; ++p) {
            const std::size_t root = Find(node_parent, p);
            if (root_to_comp[root] != npos) {
                mElementNodeToComponent.emplace(idx_to_node_id[p], root_to_comp[root]);
            }
        }

        mElementNumComponents = num_comps;
        mHasElementComponents = true;
    }

    /**
     * @brief Minimal matrix-graph connected-components fallback used ONLY when rModelPart
     *        has zero Elements (e.g. standalone matrix unit tests without a mesh).
     */
    void BuildMatrixGraphFallbackComponents(const TSparseMatrixType& rA)
    {
        const std::size_t n = rA.size1();
        const auto& r_row_ptr = rA.index1_data();
        const auto& r_col_idx = rA.index2_data();
        const auto& r_vals = rA.value_data();

        DenseVector<std::size_t> parent(n);
        std::iota(parent.begin(), parent.end(), std::size_t(0));

        std::unordered_map<std::size_t, std::size_t> node_first_dof;
        node_first_dof.reserve(n / 3 + 1);
        for (const std::size_t i : mCanonicalStructuralDofs) {
            if (mDofNodeId[i] != npos) {
                auto [it, inserted] = node_first_dof.emplace(mDofNodeId[i], i);
                if (!inserted) {
                    Unite(parent, it->second, i);
                }
            }
        }

        for (std::size_t i = 0; i < n; ++i) {
            if (!mIsStructuralDof[i]) continue;
            for (std::size_t k = r_row_ptr[i]; k < static_cast<std::size_t>(r_row_ptr[i + 1]); ++k) {
                if (r_vals[k] != 0.0) {
                    const std::size_t j = r_col_idx[k];
                    if (j < n && mIsStructuralDof[j]) {
                        Unite(parent, i, j);
                    }
                }
            }
        }

        DenseVector<std::size_t> root_to_comp = CreateFilled<DenseVector<std::size_t>>(n, npos);
        mDofComponent.resize(n, false);
        std::fill(mDofComponent.begin(), mDofComponent.end(), std::size_t(0));
        std::size_t num_comps = 0;
        std::unordered_map<std::size_t, std::size_t> node_to_comp;
        node_to_comp.reserve(n / 3 + 1);

        for (const std::size_t i : mCanonicalStructuralDofs) {
            const std::size_t root = Find(parent, i);
            if (root_to_comp[root] == npos) {
                root_to_comp[root] = num_comps++;
            }
            mDofComponent[i] = root_to_comp[root];
            if (mDofNodeId[i] != npos && (!mIsDofFixed[i] || node_to_comp.find(mDofNodeId[i]) == node_to_comp.end())) {
                node_to_comp[mDofNodeId[i]] = mDofComponent[i];
            }
        }
        if (num_comps == 0) num_comps = 1;

        mNumComponents = num_comps;
        BuildCandidateSubspaces(node_to_comp);
    }

    /**
     * @brief Precomputes each body's G_c-orthonormal, Dirichlet-reduced candidate basis Q_c
     *        (size M x k_c, k_c <= M) and materializes the whitened nodal rows (Z_c * Q_c).
     */
    void BuildCandidateSubspaces(const std::unordered_map<std::size_t, std::size_t>& rNodeToComponent)
    {
        const std::size_t n = mRigidBodyModes.size1();
        const auto M = static_cast<Eigen::Index>(mNumRigidBodyModes);
        const auto C = static_cast<Eigen::Index>(mNumComponents);

        Eigen::MatrixXd g_blocks = Eigen::MatrixXd::Zero(C * M, M);
        Eigen::Matrix<double, 6, 1> zi_buf;

        for (const std::size_t i : mCanonicalStructuralDofs) {
            if (mIsDofFixed[i]) continue;
            const auto base_i = static_cast<Eigen::Index>(mDofComponent[i]) * M;
            bool nonzero = false;
            for (Eigen::Index a = 0; a < M; ++a) {
                zi_buf(a) = mRigidBodyModes(i, static_cast<std::size_t>(a));
                nonzero = nonzero || (zi_buf(a) != 0.0);
            }
            if (nonzero) {
                const auto zi = zi_buf.head(M);
                g_blocks.block(base_i, 0, M, M).noalias() += zi * zi.transpose();
            }
        }

        std::vector<std::vector<std::array<double, 6>>> fixed_rows(static_cast<std::size_t>(C));
        for (const auto& r_fixed : mFixedModeRows) {
            auto it = rNodeToComponent.find(r_fixed.node_id);
            if (it != rNodeToComponent.end() && it->second < static_cast<std::size_t>(C)) {
                fixed_rows[it->second].push_back(r_fixed.values);
            }
        }

        mComponentQ.assign(static_cast<std::size_t>(C), Eigen::MatrixXd(M, 0));

        const std::size_t num_candidates =
            IndexPartition<std::size_t>(static_cast<std::size_t>(C)).for_each<SumReduction<std::size_t>>(
            [&](std::size_t c) {
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> g_solver;
                const Eigen::MatrixXd g_c = g_blocks.block(static_cast<Eigen::Index>(c) * M, 0, M, M);
                g_solver.compute(g_c);
                const auto& evals = g_solver.eigenvalues();
                const auto& evecs = g_solver.eigenvectors();
                const double max_ev = (evals.size() > 0) ? evals.maxCoeff() : 0.0;
                if (max_ev <= 0.0) return std::size_t{0};

                const double g_tol = 1.0e-12 * max_ev;
                Eigen::Index r_c = 0;
                for (Eigen::Index k = 0; k < M; ++k) {
                    if (evals(k) > g_tol) ++r_c;
                }
                if (r_c == 0) return std::size_t{0};

                Eigen::MatrixXd q_c0(M, r_c);
                Eigen::Index col = 0;
                for (Eigen::Index k = 0; k < M; ++k) {
                    if (evals(k) > g_tol) {
                        q_c0.col(col++) = evecs.col(k) / std::sqrt(evals(k));
                    }
                }

                Eigen::MatrixXd q_c = q_c0;

                const auto& r_fixed = fixed_rows[c];
                if (!r_fixed.empty()) {
                    Eigen::MatrixXd f_mat(static_cast<Eigen::Index>(r_fixed.size()), M);
                    for (std::size_t a = 0; a < r_fixed.size(); ++a) {
                        for (Eigen::Index b = 0; b < M; ++b) {
                            f_mat(static_cast<Eigen::Index>(a), b) = r_fixed[a][static_cast<std::size_t>(b)];
                        }
                    }
                    const Eigen::MatrixXd c_mat = f_mat * q_c0;

                    Internal::VOnlyBDCSVD c_svd = Internal::CreateVOnlyBDCSVD(c_mat);
                    const auto& sv = c_svd.singularValues();
                    const double s_max = (sv.size() > 0) ? sv(0) : 0.0;

                    Eigen::Index k_c = r_c;
                    if (s_max > 0.0) {
                        const double c_tol = 1.0e-10 * s_max;
                        Eigen::Index rank = 0;
                        for (Eigen::Index a = 0; a < sv.size(); ++a) {
                            if (sv(a) > c_tol) ++rank;
                        }
                        k_c = r_c - rank;
                    }
                    if (k_c == 0) return std::size_t{0};
                    q_c = q_c0 * c_svd.matrixV().rightCols(k_c);
                }

                const std::size_t n_cols = static_cast<std::size_t>(q_c.cols());
                mComponentQ[c] = std::move(q_c);
                return n_cols;
            });
        mNumCandidates = num_candidates;

        mWhitenedModes.setZero(static_cast<Eigen::Index>(n), M);
        IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
            if (mIsDofFixed[i] || !mIsStructuralDof[i]) return;
            const std::size_t c = mDofComponent[i];
            const auto& q_c = mComponentQ[c];
            const Eigen::Index k_c = q_c.cols();
            if (k_c == 0) return;

            for (Eigen::Index a = 0; a < k_c; ++a) {
                double s = 0.0;
                for (Eigen::Index b = 0; b < M; ++b) {
                    s += mRigidBodyModes(i, static_cast<std::size_t>(b)) * q_c(b, a);
                }
                mWhitenedModes(static_cast<Eigen::Index>(i), a) = s;
            }
        });

        mCandidateSubspacesReady = true;
    }

    /**
     * @brief Computes the median positive free structural diagonal (immune to contact
     *        penalty spikes) and the maximum absolute diagonal.
     */
    void ComputeDiagonalScales(
        const TSparseMatrixType& rA,
        double& rRefDiag,
        double& rMaxDiag) const
    {
        const std::size_t n = rA.size1();
        const auto& r_row_ptr = rA.index1_data();
        const auto& r_col_idx = rA.index2_data();
        const auto& r_vals = rA.value_data();

        DenseVector<double> free_struct_diags(n);
        std::fill(free_struct_diags.begin(), free_struct_diags.end(), 0.0);

        const double max_diag = IndexPartition<std::size_t>(n).for_each<MaxReduction<double>>(
            [&](std::size_t i) {
                for (std::size_t k = r_row_ptr[i]; k < static_cast<std::size_t>(r_row_ptr[i + 1]); ++k) {
                    if (static_cast<std::size_t>(r_col_idx[k]) == i) {
                        const double d = std::abs(r_vals[k]);
                        if (!mIsDofFixed[i] && mIsStructuralDof[i] && d > 0.0) {
                            free_struct_diags[i] = d;
                        }
                        return d;
                    }
                }
                return 0.0;
            });
        rMaxDiag = std::max(0.0, max_diag);

        std::vector<double> compacted;
        compacted.reserve(mCanonicalStructuralDofs.size());
        for (const std::size_t i : mCanonicalStructuralDofs) {
            if (free_struct_diags[i] != 0.0) {
                compacted.push_back(free_struct_diags[i]);
            }
        }

        if (!compacted.empty()) {
            const std::size_t mid = compacted.size() / 2;
            std::nth_element(compacted.begin(), compacted.begin() + mid, compacted.end());
            rRefDiag = compacted[mid];
        } else {
            rRefDiag = rMaxDiag;
        }
    }

    void RecomputeModes(const TSparseMatrixType& rA, const double RefDiag)
    {
        const std::size_t n = rA.size1();

        SelectModesLocalAndCoupled(rA, RefDiag);

        mPinned.resize(n, false);
        std::fill(mPinned.data().begin(), mPinned.data().begin() + n, 0);
        mNumPinned = 0;
        if (mUnconstrainedModes.cols() > 0) {
            GreedyPinGlobalModes();
        }
    }

    std::size_t EffectiveColumnCap(const std::size_t N) const
    {
        const std::size_t by_memory = max_workspace_bytes / (8ULL * std::max<std::size_t>(N, 1));
        return std::max<std::size_t>(1, std::min(mMaxSvdCandidates, by_memory));
    }

    /**
     * @brief Two-stage nullspace certification with canonical row traversal and a noise
     *        floor (`zero_row_tol2`) so 1e-16 roundoff on zero modes never triggers false
     *        inter-body coupling or permutes rows fed into BDCSVD.
     */
    void SelectModesLocalAndCoupled(const TSparseMatrixType& rA, const double RefDiag)
    {
        const std::size_t n = rA.size1();
        const std::size_t C = mNumComponents;
        const auto M = static_cast<Eigen::Index>(mNumRigidBodyModes);
        const Eigen::Index total_dim = static_cast<Eigen::Index>(C) * M;

        mNumLocalAccepted = 0;
        mNumTested = 0;
        mNumRejectedModes = 0;
        mLastModeResidual = 0.0;

        if (mNumCandidates == 0 || C == 0) {
            mUnconstrainedModes.resize(total_dim, 0);
            return;
        }

        const auto& r_row_ptr = rA.index1_data();
        const auto& r_col_idx = rA.index2_data();
        const auto& r_vals = rA.value_data();

        const double scale = std::max(RefDiag, std::numeric_limits<double>::epsilon());
        const double threshold = mResidualTolerance * scale;
        const double entry_floor = 1.0e-15 * scale;
        const double zero_row_tol2 = (1.0e-13 * scale) * (1.0e-13 * scale);

        // -------------------------------------------------------------------------
        // Stage 1: Traverse rows in coordinate-canonical order (mCanonicalAllDofs)
        //          so W_c has identical row order regardless of EquationId numbering!
        // -------------------------------------------------------------------------
        std::vector<std::vector<std::size_t>> comp_rows(C);
        std::vector<std::vector<double>> comp_w_flat(C);

        DenseVector<std::size_t> shared_row_parent(C);
        std::iota(shared_row_parent.begin(), shared_row_parent.end(), std::size_t(0));
        DenseVector<char> has_coupled_neighbor(C);
        std::fill(has_coupled_neighbor.begin(), has_coupled_neighbor.end(), 0);

        std::vector<std::size_t> touched_comps;
        std::vector<std::size_t> nonzero_comps;
        touched_comps.reserve(8);
        nonzero_comps.reserve(8);
        DenseVector<char> comp_in_row(C);
        std::fill(comp_in_row.begin(), comp_in_row.end(), 0);
        DenseVector<std::array<double, 6>> comp_row_acc(C);

        for (std::size_t canon_pos = 0; canon_pos < mCanonicalAllDofs.size(); ++canon_pos) {
            const std::size_t i = mCanonicalAllDofs[canon_pos];
            if (i >= n || mIsDofFixed[i]) continue;

            touched_comps.clear();
            for (std::size_t k = r_row_ptr[i]; k < static_cast<std::size_t>(r_row_ptr[i + 1]); ++k) {
                const double val = r_vals[k];
                if (std::abs(val) <= entry_floor) continue;
                const std::size_t j = r_col_idx[k];
                if (j >= n || mIsDofFixed[j] || !mIsStructuralDof[j]) continue;

                const std::size_t cj = mDofComponent[j];
                const Eigen::Index kc = mComponentQ[cj].cols();
                if (kc == 0) continue;

                if (!comp_in_row[cj]) {
                    comp_in_row[cj] = 1;
                    comp_row_acc[cj].fill(0.0);
                    touched_comps.push_back(cj);
                }
                auto& acc = comp_row_acc[cj];
                for (Eigen::Index a = 0; a < kc; ++a) {
                    acc[static_cast<std::size_t>(a)] += val * mWhitenedModes(static_cast<Eigen::Index>(j), a);
                }
            }

            nonzero_comps.clear();
            for (const std::size_t cj : touched_comps) {
                comp_in_row[cj] = 0;
                const Eigen::Index kc = mComponentQ[cj].cols();
                const auto& acc = comp_row_acc[cj];

                double row_sq = 0.0;
                for (Eigen::Index a = 0; a < kc; ++a) {
                    const double v = acc[static_cast<std::size_t>(a)];
                    row_sq += v * v;
                }
                // Filter out 1e-16 cancellation noise so zero modes don't randomly couple bodies!
                if (row_sq > zero_row_tol2) {
                    comp_rows[cj].push_back(canon_pos);
                    for (Eigen::Index a = 0; a < kc; ++a) {
                        comp_w_flat[cj].push_back(acc[static_cast<std::size_t>(a)]);
                    }
                    nonzero_comps.push_back(cj);
                }
            }

            if (nonzero_comps.size() > 1) {
                const std::size_t hub = nonzero_comps[0];
                has_coupled_neighbor[hub] = 1;
                for (std::size_t a = 1; a < nonzero_comps.size(); ++a) {
                    const std::size_t cj = nonzero_comps[a];
                    has_coupled_neighbor[cj] = 1;
                    Unite(shared_row_parent, hub, cj);
                }
            }
        }

        // -------------------------------------------------------------------------
        // Stage 2: Local per-body SVD (W_c) to certify and deflate local zero modes
        // -------------------------------------------------------------------------
        std::vector<Eigen::VectorXd> accepted_cols;
        accepted_cols.reserve(mNumCandidates);
        double worst_accepted_sv = 0.0;

        std::vector<Eigen::MatrixXd> rem_q(C);
        std::vector<Eigen::MatrixXd> rem_w(C);
        std::vector<Eigen::VectorXd> rem_sv(C);

        for (std::size_t c = 0; c < C; ++c) {
            const Eigen::Index kc = mComponentQ[c].cols();
            if (kc == 0) continue;

            const auto mc = static_cast<Eigen::Index>(comp_rows[c].size());
            const Eigen::Index base_c = static_cast<Eigen::Index>(c) * M;

            if (mc == 0) {
                for (Eigen::Index a = 0; a < kc; ++a) {
                    Eigen::VectorXd col = Eigen::VectorXd::Zero(total_dim);
                    col.segment(base_c, M) = mComponentQ[c].col(a);
                    accepted_cols.push_back(std::move(col));
                    ++mNumLocalAccepted;
                }
                continue;
            }

            Eigen::MatrixXd w_c(mc, kc);
            const auto& flat = comp_w_flat[c];
            for (Eigen::Index r_idx = 0; r_idx < mc; ++r_idx) {
                for (Eigen::Index a = 0; a < kc; ++a) {
                    w_c(r_idx, a) = flat[static_cast<std::size_t>(r_idx * kc + a)];
                }
            }
            std::vector<double>().swap(comp_w_flat[c]);

            Internal::VOnlyBDCSVD svd_c = Internal::CreateVOnlyBDCSVD(w_c);
            const auto& sv = svd_c.singularValues();
            const auto& V = svd_c.matrixV();

            const double loc_thresh = has_coupled_neighbor[c] ? (0.1 * threshold) : threshold;

            Eigen::Index rank_loc = 0;
            for (Eigen::Index a = 0; a < sv.size(); ++a) {
                if (sv(a) > loc_thresh) ++rank_loc;
            }
            const Eigen::Index r_loc = kc - rank_loc;

            if (r_loc > 0) {
                const Eigen::MatrixXd q_acc = mComponentQ[c] * V.rightCols(r_loc);
                for (Eigen::Index a = 0; a < r_loc; ++a) {
                    Eigen::VectorXd col = Eigen::VectorXd::Zero(total_dim);
                    col.segment(base_c, M) = q_acc.col(a);
                    accepted_cols.push_back(std::move(col));
                }
                mNumLocalAccepted += static_cast<std::size_t>(r_loc);
                if (rank_loc < sv.size()) {
                    worst_accepted_sv = std::max(worst_accepted_sv, sv(rank_loc));
                }
            }

            if (!has_coupled_neighbor[c]) {
                mNumRejectedModes += static_cast<std::size_t>(rank_loc);
            } else if (rank_loc > 0) {
                const auto v_rem = V.leftCols(rank_loc);
                rem_q[c].noalias() = mComponentQ[c] * v_rem;
                rem_w[c].noalias() = w_c * v_rem;
                rem_sv[c] = sv.head(rank_loc);
            }
        }

        // -------------------------------------------------------------------------
        // Stage 3: Group non-empty remainder bodies into deterministic contact clusters
        // -------------------------------------------------------------------------
        std::vector<std::vector<std::size_t>> clusters(C);
        bool any_cluster = false;
        for (std::size_t c = 0; c < C; ++c) {
            if (rem_q[c].cols() > 0) {
                clusters[Find(shared_row_parent, c)].push_back(c);
                any_cluster = true;
            }
        }

        DenseVector<Eigen::Index> canon_pos_to_cluster_row;
        if (any_cluster) {
            canon_pos_to_cluster_row.resize(mCanonicalAllDofs.size(), false);
            std::fill(canon_pos_to_cluster_row.begin(), canon_pos_to_cluster_row.end(), Eigen::Index(-1));
        }

        std::vector<std::size_t> cluster_rows;
        for (std::size_t root = 0; root < C; ++root) {
            const auto& bodies = clusters[root];
            if (bodies.empty()) continue;

            if (bodies.size() == 1) {
                const std::size_t c = bodies[0];
                const Eigen::Index base_c = static_cast<Eigen::Index>(c) * M;
                const Eigen::Index p_c = rem_q[c].cols();
                for (Eigen::Index a = 0; a < p_c; ++a) {
                    if (rem_sv[c](a) <= threshold) {
                        Eigen::VectorXd col = Eigen::VectorXd::Zero(total_dim);
                        col.segment(base_c, M) = rem_q[c].col(a);
                        accepted_cols.push_back(std::move(col));
                        worst_accepted_sv = std::max(worst_accepted_sv, rem_sv[c](a));
                        ++mNumLocalAccepted;
                    } else {
                        ++mNumRejectedModes;
                    }
                }
                continue;
            }

            cluster_rows.clear();
            Eigen::Index p_cl = 0;
            for (const std::size_t c : bodies) {
                p_cl += rem_q[c].cols();
                cluster_rows.insert(cluster_rows.end(), comp_rows[c].begin(), comp_rows[c].end());
            }
            mNumTested += static_cast<std::size_t>(p_cl);

            // Note: cluster_rows holds `canon_pos` indices, so sorting orders rows by physical coordinates!
            std::sort(cluster_rows.begin(), cluster_rows.end());
            cluster_rows.erase(std::unique(cluster_rows.begin(), cluster_rows.end()), cluster_rows.end());

            const auto m_cl = static_cast<Eigen::Index>(cluster_rows.size());
            for (Eigen::Index idx = 0; idx < m_cl; ++idx) {
                canon_pos_to_cluster_row[cluster_rows[static_cast<std::size_t>(idx)]] = idx;
            }

            const Eigen::Index cap = static_cast<Eigen::Index>(EffectiveColumnCap(static_cast<std::size_t>(std::max<Eigen::Index>(m_cl, 1))));
            const Eigen::Index p_use = std::min(p_cl, cap);

            struct RemainderColumn {
                double sv;
                std::size_t body;
                Eigen::Index col;
            };
            std::vector<RemainderColumn> rem_cols;
            rem_cols.reserve(static_cast<std::size_t>(p_cl));
            for (const std::size_t c : bodies) {
                for (Eigen::Index a = 0; a < rem_q[c].cols(); ++a) {
                    rem_cols.push_back(RemainderColumn{rem_sv[c](a), c, a});
                }
            }

            if (p_cl > p_use) {
                std::partial_sort(rem_cols.begin(), rem_cols.begin() + p_use, rem_cols.end(),
                    [](const RemainderColumn& x, const RemainderColumn& y) {
                        if (x.sv != y.sv) return x.sv < y.sv;
                        if (x.body != y.body) return x.body < y.body;
                        return x.col < y.col;
                    });
                rem_cols.resize(static_cast<std::size_t>(p_use));
                mNumRejectedModes += static_cast<std::size_t>(p_cl - p_use);
            }

            Eigen::MatrixXd w_eval = Eigen::MatrixXd::Zero(m_cl, p_use);
            for (Eigen::Index j = 0; j < p_use; ++j) {
                const RemainderColumn& r = rem_cols[static_cast<std::size_t>(j)];
                const auto& rows_c = comp_rows[r.body];
                const auto& w_c_rem = rem_w[r.body];
                for (std::size_t i = 0; i < rows_c.size(); ++i) {
                    w_eval(canon_pos_to_cluster_row[rows_c[i]], j) = w_c_rem(static_cast<Eigen::Index>(i), r.col);
                }
            }

            for (const std::size_t row_pos : cluster_rows) {
                canon_pos_to_cluster_row[row_pos] = Eigen::Index(-1);
            }

            Internal::VOnlyBDCSVD svd_cl = Internal::CreateVOnlyBDCSVD(w_eval);
            const auto& sv = svd_cl.singularValues();

            Eigen::Index rank_cl = 0;
            for (Eigen::Index a = 0; a < sv.size(); ++a) {
                if (sv(a) > threshold) ++rank_cl;
            }
            const Eigen::Index r_cl = p_use - rank_cl;
            mNumRejectedModes += static_cast<std::size_t>(rank_cl);

            if (r_cl > 0) {
                if (rank_cl < sv.size()) {
                    worst_accepted_sv = std::max(worst_accepted_sv, sv(rank_cl));
                }
                const Eigen::MatrixXd v_acc = svd_cl.matrixV().rightCols(r_cl);
                for (Eigen::Index a = 0; a < r_cl; ++a) {
                    Eigen::VectorXd col = Eigen::VectorXd::Zero(total_dim);
                    for (Eigen::Index j = 0; j < p_use; ++j) {
                        const RemainderColumn& r = rem_cols[static_cast<std::size_t>(j)];
                        col.segment(static_cast<Eigen::Index>(r.body) * M, M).noalias()
                            += v_acc(j, a) * rem_q[r.body].col(r.col);
                    }
                    accepted_cols.push_back(std::move(col));
                }
            }
        }

        mUnconstrainedModes.resize(total_dim, static_cast<Eigen::Index>(accepted_cols.size()));
        IndexPartition<std::size_t>(accepted_cols.size()).for_each([&](std::size_t a) {
            mUnconstrainedModes.col(static_cast<Eigen::Index>(a)) = accepted_cols[a];
        });
        mLastModeResidual = (accepted_cols.empty()) ? 0.0 : (worst_accepted_sv / scale);
    }

    /**
     * @brief Materializes the dense N x p candidate mode matrix Modes = R * T.
     */
    void BuildGlobalModesMatrix(
        const DenseVector<std::size_t>& rDofComponent,
        const Eigen::MatrixXd& rT,
        Eigen::MatrixXd& rModes) const
    {
        const std::size_t n = mRigidBodyModes.size1();
        const std::size_t M = mNumRigidBodyModes;
        const Eigen::Index p = rT.cols();

        rModes.setZero(static_cast<Eigen::Index>(n), p);
        IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
            if (mIsDofFixed[i] || !mIsStructuralDof[i]) return;
            const auto base = static_cast<Eigen::Index>(rDofComponent[i] * M);
            for (std::size_t b = 0; b < M; ++b) {
                const double z_ib = mRigidBodyModes(i, b);
                if (z_ib != 0.0) {
                    rModes.row(static_cast<Eigen::Index>(i)).noalias() += z_ib * rT.row(base + static_cast<Eigen::Index>(b));
                }
            }
        });
    }

    /**
     * @brief Coordinate-deterministic greedy pivoted Gram-Schmidt on Z_eff = R * U.
     * @details Ranks DOFs by their basis-invariant orthogonal-projector leverage scores
     *          ||Z_eff.row(i)||_2^2 and breaks ties within `pivot_tie_rel_tol = 1e-4`
     *          by choosing the first DOF in `mCanonicalStructuralDofs`, i.e., lowest
     *          gap-clustered (X0, Y0, Z0) coordinate and lowest compile-time DOF slot (UX..RZ).
     */
    void GreedyPinGlobalModes()
    {
        const std::size_t n = mRigidBodyModes.size1();
        const Eigen::Index r = mUnconstrainedModes.cols();
        const double rank_rel_tol = 1.0e-8;
        const double pivot_tie_rel_tol = 1.0e-4;

        Eigen::MatrixXd z_eff;
        BuildGlobalModesMatrix(mDofComponent, mUnconstrainedModes, z_eff);

        Eigen::VectorXd row_norm2 = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(n));
        IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
            if (!mIsDofFixed[i] && mIsStructuralDof[i]) {
                double s2 = 0.0;
                for (Eigen::Index a = 0; a < r; ++a) {
                    const double v = z_eff(static_cast<Eigen::Index>(i), a);
                    s2 += v * v;
                }
                row_norm2(static_cast<Eigen::Index>(i)) = s2;
            }
        });

        double max_norm2_0 = 0.0;

        for (Eigen::Index step = 0; step < r; ++step) {
            double best = -1.0;
            for (const std::size_t i : mCanonicalStructuralDofs) {
                if (!mPinned[i] && !mIsDofFixed[i]) {
                    const double val = row_norm2(static_cast<Eigen::Index>(i));
                    if (val > best) {
                        best = val;
                    }
                }
            }
            if (best <= 0.0) break;
            if (step == 0) max_norm2_0 = best;
            if (best <= (rank_rel_tol * rank_rel_tol) * max_norm2_0) break;

            // Any DOF within 0.01% of maximum leverage is equally well-conditioned;
            // pick the first one in coordinate-canonical (X0, Y0, Z0, slot) order!
            const double tie_threshold = (1.0 - pivot_tie_rel_tol) * best;
            std::size_t best_dof = npos;
            for (const std::size_t i : mCanonicalStructuralDofs) {
                if (!mPinned[i] && !mIsDofFixed[i] &&
                    row_norm2(static_cast<Eigen::Index>(i)) >= tie_threshold)
                {
                    best_dof = i;
                    break;
                }
            }
            if (best_dof == npos) break;

            mPinned[best_dof] = 1;
            ++mNumPinned;

            const double selected_norm = std::sqrt(row_norm2(static_cast<Eigen::Index>(best_dof)));
            const Eigen::RowVectorXd q = z_eff.row(static_cast<Eigen::Index>(best_dof)) / selected_norm;

            IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
                if (mPinned[i] || mIsDofFixed[i] || !mIsStructuralDof[i]) {
                    row_norm2(static_cast<Eigen::Index>(i)) = 0.0;
                    return;
                }
                const auto idx = static_cast<Eigen::Index>(i);
                for (int pass = 0; pass < 2; ++pass) {
                    double dot = 0.0;
                    for (Eigen::Index a = 0; a < r; ++a) {
                        dot += z_eff(idx, a) * q(a);
                    }
                    for (Eigen::Index a = 0; a < r; ++a) {
                        z_eff(idx, a) -= dot * q(a);
                    }
                }
                double s2 = 0.0;
                for (Eigen::Index a = 0; a < r; ++a) {
                    const double v = z_eff(idx, a);
                    s2 += v * v;
                }
                row_norm2(idx) = s2;
            });
        }

        KRATOS_WARNING_IF("RigidBodyModePinningKernel", mNumPinned != static_cast<std::size_t>(r))
            << "Selected " << mNumPinned << " pinned dofs but " << r
            << " unconstrained modes were detected: the pinned system may remain singular."
            << std::endl;
    }

    /**
     * @brief Applies pinning in place without altering the sparsity pattern.
     */
    void ApplyPinning(
        TSparseMatrixType& rA,
        TSystemVectorType& rX,
        TSystemVectorType& rB,
        const DenseVector<char>& rPinned,
        const std::size_t NumPinned,
        const double RefDiag,
        const double MaxDiag) const
    {
        if (NumPinned == 0) return;

        const auto& r_row_ptr = rA.index1_data();
        const auto& r_col_idx = rA.index2_data();
        auto&& r_vals = rA.value_data();

        const double pin_fallback = (RefDiag > 0.0) ? RefDiag : ((MaxDiag > 0.0) ? MaxDiag : 1.0);
        const double min_healthy_diag = pin_diagonal_ratio * pin_fallback;

        const std::size_t n = rA.size1();
        DenseVector<char> missing_diag(n);
        std::fill(missing_diag.begin(), missing_diag.end(), 0);

        IndexPartition<std::size_t>(n).for_each([&](std::size_t i) {
            const bool pin_row = (rPinned[i] != 0);
            bool diag_found = false;

            for (std::size_t k = r_row_ptr[i]; k < static_cast<std::size_t>(r_row_ptr[i + 1]); ++k) {
                const std::size_t j = r_col_idx[k];
                if (j == i) {
                    if (pin_row) {
                        diag_found = true;
                        const double d = r_vals[k];
                        r_vals[k] = (d > min_healthy_diag) ? d : pin_fallback;
                    }
                } else if (pin_row || (j < rPinned.size() && rPinned[j])) {
                    r_vals[k] = 0.0;
                }
            }

            missing_diag[i] = (pin_row && !diag_found) ? 1 : 0;
        });

        for (std::size_t i = 0; i < n; ++i) {
            KRATOS_WARNING_IF("RigidBodyModePinningKernel", missing_diag[i] != 0)
                << "Pinned dof " << i << " has no diagonal entry in the sparsity pattern; "
                   "the constraint cannot be enforced. Ensure the builder allocates the diagonal."
                << std::endl;
        }

        IndexPartition<std::size_t>(rPinned.size()).for_each([&](std::size_t p) {
            if (rPinned[p]) {
                rB[p] = 0.0;
                rX[p] = 0.0;
            }
        });
    }

    ///@}
    ///@name Member Variables
    ///@{

    double mResidualTolerance;                /// Relative RESIDUAL tolerance ||A z||/(scale ||z||)
    bool mUseElementTopology = true;          /// Partition bodies via rModelPart.Elements()
    std::size_t mMaxSvdCandidates = 256;      /// Workspace cap on coupled cluster SVD columns

    std::size_t mNumRigidBodyModes = 0;       /// 3 in 2D, 6 in 3D
    Matrix mRigidBodyModes;                   /// Z (n x M)
    DenseVector<std::size_t> mDofNodeId;      /// Kratos Node ID of each DOF (npos if unknown)
    DenseVector<std::uint8_t> mDofSlot;       /// Compile-time DOF slot (0=UX..5=RZ, 255=other)
    DenseVector<double> mDofX0;               /// Undeformed X0 coordinate of each DOF's node
    DenseVector<double> mDofY0;               /// Undeformed Y0 coordinate of each DOF's node
    DenseVector<double> mDofZ0;               /// Undeformed Z0 coordinate of each DOF's node
    std::vector<std::size_t> mCanonicalStructuralDofs; /// Structural EqIds ordered by (X0, Y0, Z0, slot, NodeId)
    std::vector<std::size_t> mCanonicalAllDofs;        /// All EqIds ordered canonically
    DenseVector<char> mIsDofFixed;            /// 1 if DOF is Dirichlet-fixed in rA
    DenseVector<char> mIsStructuralDof;       /// 1 if DOF is DISPLACEMENT or ROTATION
    std::vector<FixedModeRow> mFixedModeRows; /// Canonically sorted Z-rows of fixed structural DOFs

    // Precomputed element-topology & per-body whitened candidate subspaces
    bool mHasElementComponents = false;
    std::size_t mElementNumComponents = 0;
    DenseVector<std::size_t> mElementDofComponent;
    std::unordered_map<std::size_t, std::size_t> mElementNodeToComponent;

    bool mCandidateSubspacesReady = false;
    std::vector<Eigen::MatrixXd> mComponentQ; /// Per-body (M x k_c) Dirichlet-reduced whitened basis
    Eigen::MatrixXd mWhitenedModes;           /// Precomputed (n x M) rows of Z_c * Q_c

    // State stored for FilterRigidBodyContent
    std::size_t mNumComponents = 0;
    DenseVector<std::size_t> mDofComponent;
    Eigen::MatrixXd mUnconstrainedModes;      /// (C*M x r) G_R-orthonormal nullspace basis U
    DenseVector<char> mPinned;
    std::size_t mNumPinned = 0;

    // Diagnostics
    double mLastModeResidual = 0.0;
    std::size_t mNumCandidates = 0;
    std::size_t mNumLocalAccepted = 0;
    std::size_t mNumTested = 0;
    std::size_t mNumRejectedModes = 0;

    ///@}
}; // Class RigidBodyModePinningKernel

///@}
}  // namespace Kratos
