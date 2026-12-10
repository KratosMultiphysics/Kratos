from typing import Optional
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla
from scipy.spatial.distance import cdist
from scipy.stats import norm
from scipy.stats import qmc

import KratosMultiphysics as Kratos


def ExtractEntityCentroidsAndWeights(
    container: 'Kratos.ElementsArray | Kratos.ConditionsArray | Kratos.NodesArray'
) -> 'tuple[np.ndarray, np.ndarray]':
    """Extract 3D coordinates and integration weights from a Kratos container."""
    if len(container) == 0:
        raise RuntimeError("Cannot extract centroids from an empty container.")

    if isinstance(container, Kratos.NodesArray):
        pos_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(
            container, Kratos.Configuration.Initial
        )
        pos_ta.CollectData()
        centroids = np.array(pos_ta.data, dtype=np.float64)
        weights = np.ones(len(container), dtype=np.float64)
        return centroids, weights

    if isinstance(container, (Kratos.ElementsArray, Kratos.ConditionsArray)):
        centroids = np.empty((len(container), 3), dtype=np.float64)
        for i, entity in enumerate(container):
            center = entity.GetGeometry().Center()
            centroids[i, 0] = center.X
            centroids[i, 1] = center.Y
            centroids[i, 2] = center.Z

        domain_size_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(
            container, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize
        )
        domain_size_ta.CollectData()
        weights = np.array(domain_size_ta.data, dtype=np.float64)
        if np.any(weights <= 0.0):
            raise RuntimeError("All entity domain sizes must be strictly positive.")
        return centroids, weights

    raise RuntimeError(f"Unsupported container type: {type(container).__name__}.")


def ComputeElementCovarianceMatrix(
    centroids: np.ndarray,
    sigma_gamma: float = 0.25,
    correlation_lengths: 'list[float] | np.ndarray' = (0.03, 0.03, 0.03),
    kernel: str = "gaussian",
    nugget: float = 1e-6
) -> np.ndarray:
    """Compute the N_e x N_e spatial covariance matrix over entity centroids."""
    if sigma_gamma <= 0.0:
        raise RuntimeError(f"\"sigma_gamma\" must be positive [ sigma_gamma = {sigma_gamma} ].")
    if nugget < 0.0:
        raise RuntimeError(f"\"nugget\" must be non-negative [ nugget = {nugget} ].")

    corr_lengths = np.asarray(correlation_lengths, dtype=np.float64).ravel()
    if corr_lengths.size != 3:
        raise RuntimeError(f"\"correlation_lengths\" must have size 3 (got {corr_lengths.size}).")
    if centroids.ndim != 2 or centroids.shape[1] != 3:
        raise RuntimeError(f"\"centroids\" must have shape (N, 3) (got {centroids.shape}).")

    if np.any(corr_lengths <= 0.0):
        raise RuntimeError(f"All \"correlation_lengths\" must be positive [ correlation_lengths = {corr_lengths} ].")

    scaled_coords = centroids / corr_lengths[None, :]
    dist_sq = cdist(scaled_coords, scaled_coords, metric="sqeuclidean")
    variance = sigma_gamma ** 2

    if kernel == "gaussian":
        c_ee = variance * np.exp(-0.5 * dist_sq)
    elif kernel == "matern32":
        d_scaled = np.sqrt(dist_sq)
        sqrt3_d = np.sqrt(3.0) * d_scaled
        c_ee = variance * (1.0 + sqrt3_d) * np.exp(-sqrt3_d)
    else:
        raise RuntimeError(f"Unsupported kernel = \"{kernel}\". Supported kernels: \"gaussian\", \"matern32\".")

    if nugget > 0.0:
        np.fill_diagonal(c_ee, c_ee.diagonal() + nugget * variance)

    return c_ee


def ComputeTruncatedKLExpansion(
    covariance_matrix: np.ndarray,
    weights: np.ndarray,
    truncation_method: str = "variance_ratio",
    target_variance_ratio: float = 0.95,
    number_of_modes: int = 6,
    max_modes: int = 20
) -> 'dict[str, np.ndarray | float | int]':
    """Solve weighted KL eigenproblem and truncate spatial modes."""
    n_entities = covariance_matrix.shape[0]
    if covariance_matrix.shape != (n_entities, n_entities):
        raise RuntimeError("Covariance matrix must be square.")
    if weights.shape != (n_entities,):
        raise RuntimeError("Weights shape mismatch with covariance matrix.")

    w_sqrt = np.sqrt(weights)
    c_sym = w_sqrt[:, None] * covariance_matrix * w_sqrt[None, :]
    total_variance = float(np.trace(c_sym))
    if total_variance <= 0.0:
        raise RuntimeError("Total field variance must be positive.")

    if truncation_method == "number_of_modes":
        if number_of_modes < 1:
            raise RuntimeError(f"\"number_of_modes\" must be >= 1 [ number_of_modes = {number_of_modes} ].")
        k_solve = min(number_of_modes, n_entities)
    elif truncation_method == "variance_ratio":
        if not (0.0 < target_variance_ratio <= 1.0):
            raise RuntimeError(
                f"\"target_variance_ratio\" must be in (0, 1] [ target_variance_ratio = {target_variance_ratio} ]."
            )
        k_solve = n_entities if max_modes <= 0 else min(max_modes, n_entities)
    else:
        raise RuntimeError(
            f"Unsupported truncation_method = \"{truncation_method}\". Supported: \"variance_ratio\", \"number_of_modes\"."
        )

    # Use eigsh when k_solve is strictly smaller than matrix size on non-trivial meshes.
    if k_solve < n_entities - 1 and n_entities > 4:
        eigvals, eigvecs = spla.eigsh(c_sym, k=k_solve, which="LA")
    else:
        all_eigvals, all_eigvecs = sla.eigh(c_sym)
        eigvals = all_eigvals[-k_solve:]
        eigvecs = all_eigvecs[:, -k_solve:]

    # Sort descending.
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    # Deterministic sign convention on eigenvectors.
    for r in range(eigvecs.shape[1]):
        max_idx = int(np.argmax(np.abs(eigvecs[:, r])))
        if eigvecs[max_idx, r] < 0.0:
            eigvecs[:, r] *= -1.0

    cum_ratios = np.cumsum(eigvals) / total_variance

    if truncation_method == "number_of_modes":
        m_keep = k_solve
    else:
        reached = np.where(cum_ratios >= target_variance_ratio)[0]
        m_keep = int(reached[0]) + 1 if reached.size > 0 else k_solve

    eigenvalues = eigvals[:m_keep]
    kl_modes = eigvecs[:, :m_keep] / w_sqrt[:, None]
    captured_ratio = float(cum_ratios[m_keep - 1])

    return {
        "number_of_modes": int(m_keep),
        "eigenvalues": eigenvalues,
        "kl_modes": kl_modes,
        "total_variance": total_variance,
        "captured_variance_ratio": captured_ratio,
        "cumulative_variance_ratios": cum_ratios[:m_keep]
    }


def SampleStandardNormalRealizations(
    number_of_modes: int,
    number_of_samples: int,
    sampling_method: str = "sobol",
    include_nominal_baseline: bool = True,
    seed: int = 42
) -> 'tuple[np.ndarray, np.ndarray]':
    """Draw standard normal KL coefficient vectors xi^(s) in R^m."""
    if number_of_modes < 1:
        raise RuntimeError(f"\"number_of_modes\" must be >= 1 [ number_of_modes = {number_of_modes} ].")
    if number_of_samples < 0:
        raise RuntimeError(f"\"number_of_samples\" must be >= 0 [ number_of_samples = {number_of_samples} ].")
    if number_of_samples == 0 and not include_nominal_baseline:
        raise RuntimeError("At least one sample is required when \"include_nominal_baseline\" is false.")

    if number_of_samples > 0:
        if sampling_method == "sobol":
            sampler = qmc.Sobol(d=number_of_modes, scramble=True, seed=seed)
            if (number_of_samples & (number_of_samples - 1)) == 0:
                u = sampler.random_base2(m=int(np.log2(number_of_samples)))
            else:
                u = sampler.random(n=number_of_samples)
            xi_stochastic = norm.ppf(np.clip(u, 1e-12, 1.0 - 1e-12))
        elif sampling_method == "lhs":
            sampler = qmc.LatinHypercube(d=number_of_modes, seed=seed)
            u = sampler.random(n=number_of_samples)
            xi_stochastic = norm.ppf(np.clip(u, 1e-12, 1.0 - 1e-12))
        elif sampling_method == "monte_carlo":
            rng = np.random.default_rng(seed)
            xi_stochastic = rng.standard_normal(size=(number_of_samples, number_of_modes))
        else:
            raise RuntimeError(
                f"Unsupported sampling_method = \"{sampling_method}\". Supported: \"sobol\", \"lhs\", \"monte_carlo\"."
            )
    else:
        xi_stochastic = np.empty((0, number_of_modes), dtype=np.float64)

    if include_nominal_baseline:
        xi_baseline = np.zeros((1, number_of_modes), dtype=np.float64)
        xi_samples = np.vstack([xi_baseline, xi_stochastic])
    else:
        xi_samples = xi_stochastic

    total_samples = xi_samples.shape[0]
    scenario_weights = np.full(total_samples, 1.0 / total_samples, dtype=np.float64)
    return xi_samples, scenario_weights


def EvaluateLognormalPropertySamples(
    nominal_values: np.ndarray,
    eigenvalues: np.ndarray,
    kl_modes: np.ndarray,
    xi_samples: np.ndarray,
    property_bounds: 'Optional[tuple[float, float]]' = None
) -> np.ndarray:
    """Evaluate log-normal property realizations E^(s) = E_0 * exp(Psi * Lambda^(1/2) * xi^(s))."""
    scaled_modes = kl_modes * np.sqrt(eigenvalues)[None, :]
    gamma_fields = xi_samples @ scaled_modes.T
    property_samples = nominal_values[None, :] * np.exp(gamma_fields)

    if property_bounds is not None:
        low, high = property_bounds
        if low > high:
            raise RuntimeError(f"\"property_bounds\" must satisfy min <= max [ bounds = {property_bounds} ].")
        property_samples = np.clip(property_samples, low, high)

    return property_samples


def EvaluateSAAConvergence(
    scenario_values: np.ndarray,
    scenario_gradients: 'Optional[np.ndarray]' = None,
    scenario_weights: 'Optional[np.ndarray]' = None
) -> 'dict[str, float]':
    """Compute SAA mean, standard error, 95% CI bound, and split-half gradient cosine similarity."""
    values = np.asarray(scenario_values, dtype=np.float64).ravel()
    n_samples = values.size
    if n_samples == 0:
        raise RuntimeError("Cannot evaluate SAA statistics on empty scenario values.")

    if scenario_weights is None:
        weights = np.full(n_samples, 1.0 / n_samples, dtype=np.float64)
    else:
        weights = np.asarray(scenario_weights, dtype=np.float64).ravel()
        if weights.size != n_samples:
            raise RuntimeError("Scenario weights size mismatch with scenario values.")
        weight_sum = float(np.sum(weights))
        if weight_sum <= 0.0:
            raise RuntimeError("Sum of scenario weights must be positive.")
        weights = weights / weight_sum

    saa_mean = float(np.dot(weights, values))
    worst_value = float(np.max(values))

    if n_samples >= 2:
        saa_std = float(np.std(values, ddof=1))
        ci95_half_width = float(1.96 * saa_std / np.sqrt(n_samples))
        prev_weights = weights[:-1] / float(np.sum(weights[:-1]))
        prev_mean = float(np.dot(prev_weights, values[:-1]))
        running_rel_change = float(abs(saa_mean - prev_mean) / max(abs(saa_mean), 1e-16))
    else:
        saa_std = 0.0
        ci95_half_width = 0.0
        running_rel_change = 0.0

    grad_cosine = 1.0
    if scenario_gradients is not None and n_samples >= 2:
        grads = np.asarray(scenario_gradients, dtype=np.float64)
        full_grad = np.sum(grads * weights[:, None], axis=0)
        half = max(1, n_samples // 2)
        half_weights = weights[:half] / float(np.sum(weights[:half]))
        half_grad = np.sum(grads[:half] * half_weights[:, None], axis=0)
        norm_prod = float(np.linalg.norm(full_grad) * np.linalg.norm(half_grad))
        if norm_prod > 1e-30:
            grad_cosine = float(np.dot(half_grad, full_grad) / norm_prod)

    return {
        "saa_mean": saa_mean,
        "saa_std": saa_std,
        "saa_ci95_half_width": ci95_half_width,
        "worst_scenario_value": worst_value,
        "running_mean_rel_change": running_rel_change,
        "grad_split_half_cosine": grad_cosine
    }
