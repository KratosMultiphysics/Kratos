r'''
CFDUtils: elemental kernels of the fluid (P1, one Gauss point), from FluidDynamicsApplication/cfd_utils.py

No global state: xp, the float size and the compiled GPU kernels are attributes of the object.
Only the kernels used by the FluidSolver are kept.
'''
import math

import numpy as np

# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_definition import Device


# CUDA sources (DTYPE, N_NODE, N_DIM, N_COMP and GRAD_STRIDE are replaced before compiling)
MASS_MATRIX_SOURCE = r"""
extern "C" __global__ void apply_mass_matrix(const DTYPE* __restrict__ x, DTYPE* __restrict__ y, const DTYPE* __restrict__ M, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int e = idx / N_COMP;
    if (e >= n_elem) return;
    const int l = idx - e * N_COMP;
    #pragma unroll
    for (int i = 0; i < N_NODE; ++i) {
        DTYPE value = 0;
        #pragma unroll
        for (int j = 0; j < N_NODE; ++j) value += M[i * N_NODE + j] * x[(e * N_NODE + j) * N_COMP + l];
        y[(e * N_NODE + i) * N_COMP + l] = value;
    }
}
"""

MOMENTUM_STABILIZATION_SOURCE = r"""
extern "C" __global__ void momentum_stabilization(const DTYPE* __restrict__ DN, const DTYPE* __restrict__ a, const DTYPE* __restrict__ conv,
                                                  const DTYPE* __restrict__ pi, const DTYPE* __restrict__ M, DTYPE* __restrict__ out, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int l = idx % N_DIM;
    const int i = (idx / N_DIM) % N_NODE;
    const int e = idx / (N_DIM * N_NODE);
    if (e >= n_elem) return;
    DTYPE value = 0;
    #pragma unroll
    for (int k = 0; k < N_DIM; ++k) {
        DTYPE s = 0;
        #pragma unroll
        for (int j = 0; j < N_NODE; ++j) {
            DTYPE t = 0;
            #pragma unroll
            for (int m = 0; m < N_NODE; ++m) t += M[j * N_NODE + m] * (conv[(e * N_NODE + m) * N_DIM + l] - pi[(e * N_NODE + m) * N_DIM + l]);
            s += a[(e * N_NODE + j) * N_DIM + k] * t;
        }
        value += DN[(e * N_NODE + i) * N_DIM + k] * s;
    }
    out[(e * N_NODE + i) * N_DIM + l] = value;
}
"""

ELEMENTAL_GRADIENT_SOURCE = r"""
extern "C" __global__ void elemental_gradient(const DTYPE* __restrict__ DN, const DTYPE* __restrict__ field, DTYPE* __restrict__ out, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int k = idx % N_DIM;
    const int rest = idx / N_DIM;
    const int c = rest % N_COMP;
    const int e = rest / N_COMP;
    if (e >= n_elem) return;
    DTYPE value = 0;
    #pragma unroll
    for (int i = 0; i < N_NODE; ++i) value += field[(e * N_NODE + i) * N_COMP + c] * DN[(e * N_NODE + i) * N_DIM + k];
    out[(e * N_COMP + c) * N_DIM + k] = value;
}
"""

CONVECTIVE_OPERATOR_SOURCE = r"""
extern "C" __global__ void convective_operator(const DTYPE* __restrict__ a, const DTYPE* __restrict__ grad, DTYPE* __restrict__ out, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = idx % N_COMP;
    const int rest = idx / N_COMP;
    const int i = rest % N_NODE;
    const int e = rest / N_NODE;
    if (e >= n_elem) return;
    DTYPE value = 0;
    #pragma unroll
    for (int m = 0; m < N_DIM; ++m) value += a[(e * N_NODE + i) * N_DIM + m] * grad[(e * GRAD_STRIDE + j) * N_DIM + m];
    out[(e * N_NODE + i) * N_COMP + j] = value;
}
"""

PRESSURE_PROJECTION_SOURCE = r"""
extern "C" __global__ void pressure_projection(const DTYPE* __restrict__ DN, const DTYPE* __restrict__ Pi, const DTYPE* __restrict__ N, DTYPE* __restrict__ out, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int I = idx % N_NODE;
    const int e = idx / N_NODE;
    if (e >= n_elem) return;
    DTYPE value = 0;
    #pragma unroll
    for (int k = 0; k < N_DIM; ++k) {
        DTYPE t = 0;
        #pragma unroll
        for (int J = 0; J < N_NODE; ++J) t += N[J] * Pi[(e * N_NODE + J) * N_DIM + k];
        value += DN[(e * N_NODE + I) * N_DIM + k] * t;
    }
    out[e * N_NODE + I] = value;
}
"""

ELEMENTAL_MEAN_SOURCE = r"""
extern "C" __global__ void elemental_mean(const DTYPE* __restrict__ x, DTYPE* __restrict__ out, DTYPE inv_n_node, int n_elem)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int k = idx % N_DIM;
    const int e = idx / N_DIM;
    if (e >= n_elem) return;
    DTYPE value = 0;
    #pragma unroll
    for (int i = 0; i < N_NODE; ++i) value += x[(e * N_NODE + i) * N_DIM + k];
    out[e * N_DIM + k] = value * inv_n_node;
}
"""


class CFDUtils():

    def __init__(self, utilities, n_el, n_in_el, dim):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.utilities              = utilities
        self.xp                     = utilities.xp
        self.use_gpu                = utilities.device == Device.GPU
        self.elemental_mass_matrix  = self._ComputeElementalMassMatrix(dim)
        self.kernels                = {}

        # Two scratch buffers (CPU paths), as the BufferPool of the CFD
        self.scratch                = (utilities.AllocateFloatArray(n_el * max(n_in_el * dim, dim * dim)),
                                       utilities.AllocateFloatArray(n_el * dim * dim))

    #------------------------ Elemental operators ------------------------#
    def ComputeElementalGradient(self, DN, field, out):
        # Vector field: out[e,c,k] = sum_i field[e,i,c] DN[e,i,k]
        if self.use_gpu:
            n_el, n_node, n_dim = DN.shape
            n_comp              = field.shape[2]
            self._LaunchKernel("elemental_gradient", ELEMENTAL_GRADIENT_SOURCE, n_el * n_comp * n_dim,
                               {"N_NODE": n_node, "N_DIM": n_dim, "N_COMP": n_comp}, (DN, field, out, np.int32(n_el)))
        else:
            self.xp.matmul(field.swapaxes(1, 2), DN, out=out)
        return out

    def ComputeElementalConvectiveOperator(self, a_elemental, grad_u, out):
        # Vector field: out[e,i,j] = sum_m a[e,i,m] grad[e,j,m]
        if self.use_gpu:
            n_el, n_node, n_dim = a_elemental.shape
            n_comp              = grad_u.shape[1]
            self._LaunchKernel("convective_operator", CONVECTIVE_OPERATOR_SOURCE, n_el * n_node * n_comp,
                               {"N_NODE": n_node, "N_DIM": n_dim, "N_COMP": n_comp, "GRAD_STRIDE": n_dim}, (a_elemental, grad_u, out, np.int32(n_el)))
        else:
            self.xp.matmul(a_elemental, grad_u.swapaxes(1, 2), out=out)
        return out

    def ComputeConvectiveContribution(self, elem_conv, out):
        # (w, a.grad u) without the volume: out[e,i,l] = sum_j M_e[i,j] elem_conv[e,j,l]
        if self.use_gpu:
            n_el, n_node, n_comp = elem_conv.shape
            self._LaunchKernel("apply_mass_matrix", MASS_MATRIX_SOURCE, n_el * n_comp,
                               {"N_NODE": n_node, "N_COMP": n_comp}, (elem_conv, out, self.elemental_mass_matrix, np.int32(n_el)))
        else:
            self.xp.matmul(self.elemental_mass_matrix, elem_conv, out=out)
        return out

    def ComputeMomentumStabilization(self, DN, a_elemental, conv_elemental, pi_elemental, out):
        # (a.grad w, a.grad u - Pi) without the volume: out[e,i,l] = sum_{j,m,k} DN[e,i,k] a[e,j,k] M[j,m] (conv - pi)[e,m,l]
        n_el, n_node, n_dim = conv_elemental.shape
        if self.use_gpu:
            self._LaunchKernel("momentum_stabilization", MOMENTUM_STABILIZATION_SOURCE, n_el * n_node * n_dim,
                               {"N_NODE": n_node, "N_DIM": n_dim}, (DN, a_elemental, conv_elemental, pi_elemental, self.elemental_mass_matrix, out, np.int32(n_el)))
        else:
            beta    = conv_elemental - pi_elemental
            t_eik   = self._GetScratch(0, (n_el, n_node, n_dim))
            t_edd   = self._GetScratch(1, (n_el, n_dim, n_dim))
            self.xp.matmul(self.elemental_mass_matrix[None, :, :], beta, out=t_eik)
            self.xp.matmul(a_elemental.swapaxes(1, 2), t_eik, out=t_edd)
            self.xp.matmul(DN, t_edd, out=out)
        return out

    def ComputePressureStabilizationProjectionTerm(self, N, DN, Pi_press_el, out):
        # (grad q, Pi_p) without the volume: out[e,I] = sum_{J,k} DN[e,I,k] N[J] Pi[e,J,k]
        n_el, n_node, n_dim = DN.shape
        if self.use_gpu:
            self._LaunchKernel("pressure_projection", PRESSURE_PROJECTION_SOURCE, n_el * n_node,
                               {"N_NODE": n_node, "N_DIM": n_dim}, (DN, Pi_press_el, N, out, np.int32(n_el)))
        else:
            t_ed    = self._GetScratch(1, (n_el, n_dim))
            t_eik   = self._GetScratch(0, (n_el, n_node, n_dim))
            self.xp.matmul(Pi_press_el.swapaxes(1, 2), N, out=t_ed)
            self.xp.multiply(DN, t_ed[:, None, :], out=t_eik)
            self.xp.sum(t_eik, axis=2, out=out)
        return out

    def ComputeElementalMean(self, v_elemental, out):
        # out[e,k] = (1/n_node) sum_i v_elemental[e,i,k]
        n_el, n_node, n_dim = v_elemental.shape
        if self.use_gpu:
            self._LaunchKernel("elemental_mean", ELEMENTAL_MEAN_SOURCE, n_el * n_dim,
                               {"N_NODE": n_node, "N_DIM": n_dim}, (v_elemental, out, v_elemental.dtype.type(1.0 / n_node), np.int32(n_el)))
        else:
            self.xp.sum(v_elemental, axis=1, out=out)
            out /= n_node
        return out

    def ComputeLaplacianMatrix(self, DN, out):
        # out[e,i,j] = sum_m DN[e,i,m] DN[e,j,m]
        self.xp.matmul(DN, DN.swapaxes(1, 2), out=out)
        return out

    def AssembleVector(self, conn, vals, out):
        self.xp.add.at(out, conn, vals)

    #------------------------ Pressure system ------------------------#
    def ComputeDirichletMatrixIndices(self, fixed_values, matrix):
        # Positions in matrix.data of the fixed rows and columns, and of the diagonal of the fixed rows
        xp                  = self.xp
        n                   = matrix.shape[0]
        is_fixed            = xp.zeros(n, dtype=bool)
        is_fixed[fixed_values] = True
        row_start_flags     = xp.zeros(matrix.data.size, dtype=bool)
        row_start_flags[matrix.indptr[:-1]] = True
        row_map             = xp.cumsum(row_start_flags) - 1
        mask_row            = is_fixed[row_map]
        mask_col            = is_fixed[matrix.indices]
        csr_data_indices    = xp.nonzero(mask_row | mask_col)[0].astype(np.int32)
        csr_diag_indices    = xp.nonzero((row_map == matrix.indices) & mask_row)[0].astype(np.int32)
        return csr_data_indices, csr_diag_indices

    def ApplyHomogeneousDirichlet(self, fixed_values, csr_data_indices, csr_diag_indices, matrix, rhs, diag_value):
        # Symmetric: zero rows and columns of the fixed values, then their diagonal and rhs = 0
        self.xp.put(matrix.data, csr_data_indices, 0.0)
        self.xp.put(matrix.data, csr_diag_indices, diag_value)
        self.xp.put(rhs, fixed_values, 0.0)

    def ConstructPreconditioner(self, matrix):
        # AMG on the GPU (graph based: built once, values updated every step). No preconditioner on the CPU
        if self.use_gpu:
            from KratosMultiphysics.FluidDynamicsApplication.cupy_amg_linear_solver import GraphBasedSA_AMG
            return GraphBasedSA_AMG(matrix, max_coarse=300)
        return None

    def SolveRobustConjugateGradient(self, A, b, x0=None, *, rtol=1e-5, atol=0.0, maxiter=None, M=None,
                                     recompute_residual_every=50, residual_gap_tol=0.1, replace_residual=True,
                                     restart_on_residual_replacement=True, use_mixed_reductions=True):
        # CG with periodic true-residual checks (robust_cg of the CFD). Returns x and an info dict
        xp      = self.xp
        matvec  = A.matvec if hasattr(A, "matvec") else (lambda v: A @ v)
        psolve  = (lambda r: r) if M is None else (M.matvec if hasattr(M, "matvec") else (lambda r: M @ r))
        if use_mixed_reductions:
            dot  = lambda a, c: xp.sum(a * c, dtype=xp.float64)
            norm = lambda a: xp.sqrt(xp.sum(a * a, dtype=xp.float64))
        else:
            dot  = lambda a, c: xp.vdot(a, c)
            norm = lambda a: xp.linalg.norm(a)

        b       = xp.asarray(b)
        x       = xp.zeros_like(b) if x0 is None else xp.asarray(x0).copy()
        n       = b.shape[0]
        maxiter = n * 10 if maxiter is None else maxiter
        if n == 0:
            return xp.empty_like(b), {"converged": True, "iterations": 0, "reason": "empty system", "residual_norm": 0.0}

        b_norm_host = float(norm(b))
        if b_norm_host == 0.0:
            return xp.zeros_like(b), {"converged": True, "iterations": 0, "reason": "zero rhs", "residual_norm": 0.0}
        stop_atol   = max(float(atol), float(rtol) * b_norm_host)

        r           = b - matvec(x)
        resid_host  = float(norm(r))
        if resid_host <= stop_atol:
            return x, {"converged": True, "iterations": 0, "reason": "initial guess satisfies tolerance", "residual_norm": resid_host}

        iters, rho, restart_p, tiny = 0, 0, True, 1e-300
        reason, converged           = "maximum iterations reached", False
        while iters < maxiter:
            z       = psolve(r)
            rho1    = rho
            rho     = dot(r, z)
            if restart_p:
                p           = z.copy()
                restart_p   = False
            else:
                p *= rho / rho1
                p += z
            q       = matvec(p)
            denom   = dot(p, q)
            alpha   = rho / denom

            rho_host, denom_host, alpha_host = self.utilities.ToHostScalars(rho, denom, alpha)
            if not math.isfinite(rho_host):
                reason = "non-finite r^T M r"
                break
            if rho_host < 0.0:
                reason = "r^T M r < 0"
                break
            if not math.isfinite(denom_host) or denom_host <= 0.0:
                reason = "non-positive or nonfinite p^T A p"
                break
            if not math.isfinite(alpha_host):
                reason = "non-finite alpha"
                break

            x      += alpha * p
            r      -= alpha * q
            iters  += 1

            resid_host = float(norm(r))
            if not math.isfinite(resid_host):
                reason = "non-finite recursive residual"
                break

            need_exact_residual = resid_host <= stop_atol or (recompute_residual_every and iters % recompute_residual_every == 0)
            if need_exact_residual:
                r_exact             = b - matvec(x)
                resid_exact_host    = float(norm(r_exact))
                if not math.isfinite(resid_exact_host):
                    reason = "non-finite true residual"
                    break
                if resid_exact_host <= stop_atol:
                    resid_host  = resid_exact_host
                    converged   = True
                    reason      = "true residual satisfies tolerance"
                    break
                gap_host = float(norm(r_exact - r)) / max(resid_exact_host, tiny)
                if replace_residual and gap_host > residual_gap_tol:
                    r           = r_exact
                    resid_host  = resid_exact_host
                    if restart_on_residual_replacement:
                        restart_p   = True
                        rho         = 0
                        continue

        return x, {"converged": converged, "iterations": iters, "reason": reason, "residual_norm": resid_host, "tolerance": stop_atol}

    #------------------------ Internal ------------------------#
    def _ComputeElementalMassMatrix(self, dim):
        # Consistent mass of the reference simplex divided by its volume: (1 + delta_ij) / ((d+1)(d+2))
        n_in_el = dim + 1
        return self.utilities.ToDevice((np.ones((n_in_el, n_in_el)) + np.eye(n_in_el)) / (n_in_el * (n_in_el + 1)))

    def _LaunchKernel(self, name, source, n_threads, sizes, arguments):
        dtype_name  = "float" if arguments[0].dtype.itemsize == 4 else "double"
        key         = (name, dtype_name) + tuple(sorted(sizes.items()))
        if key not in self.kernels:
            code = source.replace("DTYPE", dtype_name)
            for placeholder, value in sizes.items():
                code = code.replace(placeholder, str(value))
            self.kernels[key] = self.xp.RawKernel(code, name)
        self._RequireContiguous(*[argument for argument in arguments if hasattr(argument, "flags")])
        self.kernels[key](((n_threads + 255) // 256,), (256,), arguments)

    def _RequireContiguous(self, *arrays):
        # The fused kernels use flat indices: a strided view would give wrong results
        for array in arrays:
            if not array.flags.c_contiguous:
                raise ValueError(f"Fused GPU kernels require C-contiguous arrays, got shape {array.shape} with strides {array.strides}.")

    def _GetScratch(self, index, shape):
        return self.scratch[index][:math.prod(shape)].reshape(shape)

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.utilities              = None    # ComputationalUtilities
        self.xp                     = None    # module: numpy or cupy
        self.use_gpu                = None    # bool: CuPy fused kernels
        self.elemental_mass_matrix  = None    # device (n_in_el, n_in_el): consistent mass / element volume
        self.kernels                = None    # dict: compiled GPU kernels, by name, float size and sizes
        self.scratch                = None    # tuple of two flat device arrays (CPU paths)
