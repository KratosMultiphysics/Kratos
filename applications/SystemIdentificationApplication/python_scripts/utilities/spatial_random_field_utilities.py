import numpy as np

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

    centroids = np.empty(shape=(len(container), 3), dtype=np.float64)
    weights = np.empty(len(container), dtype=np.float64)
    if isinstance(container, Kratos.NodesArray):
        # now collect data to the numpy centroids array
        Kratos.TensorAdaptors.NodePositionTensorAdaptor(
            Kratos.TensorAdaptors.DoubleTensorAdaptor(
                container,
                Kratos.DoubleNDData(
                    centroids,
                    copy=False),
                copy=False),
            Kratos.Configuration.Initial,
            copy=False
        ).CollectData()

        weights[:] = 1.0

        return centroids, weights

    elif isinstance(container, (Kratos.ElementsArray, Kratos.ConditionsArray)):
        # now collect data to the numpy centroids array
        Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(
            Kratos.TensorAdaptors.DoubleTensorAdaptor(
                container,
                Kratos.DoubleNDData(
                    centroids,
                    copy=False),
                copy=False),
            Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Centroid,
            copy=False
        ).CollectData()

        Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(
            Kratos.TensorAdaptors.DoubleTensorAdaptor(
                container,
                Kratos.DoubleNDData(
                    weights,
                    copy=False),
                copy=False),
            Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize,
            copy=False
        ).CollectData()

        if np.any(weights <= 0.0):
            raise RuntimeError("All entity domain sizes must be strictly positive.")
        return centroids, weights

    raise RuntimeError(f"Unsupported container type: {type(container).__name__}.")

def ComputeCentroidCovarianceMatrix(
            container: 'Kratos.ElementsArray | Kratos.ConditionsArray | Kratos.NodesArray',
            centroids: np.ndarray,
            correlation_lengths: 'list[float] | np.ndarray' = (0.03, 0.03, 0.03),
            kernel: str = "gaussian"
        ) -> np.ndarray:

    """Compute the N_e x N_e spatial covariance matrix over entity centroids."""
    corr_lengths = np.asarray(correlation_lengths, dtype=np.float64).ravel()

    if corr_lengths.size != 3:
        raise RuntimeError(f"\"correlation_lengths\" must have size 3 (got {corr_lengths.size}).")
    if centroids.ndim != 2 or centroids.shape[1] != 3:
        raise RuntimeError(f"\"centroids\" must have shape (N, 3) (got {centroids.shape}).")
    if np.any(corr_lengths <= 0.0):
        raise RuntimeError(f"All \"correlation_lengths\" must be positive [ correlation_lengths = {corr_lengths} ].")

    if isinstance(container, Kratos.ConditionsArray) or isinstance(container, Kratos.ElementsArray):
        characteristics_lengths = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(container, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Length)
        characteristics_lengths.CollectData()
        max_characteristic_length = np.max(characteristics_lengths.data)
        if np.any(correlation_lengths < max_characteristic_length):
            raise RuntimeError(f"The maximum characteristic length of entities is larger than the correlation length [ max characteristic length = {max_characteristic_length}, correlation length = {correlation_lengths} ].")

    scaled_coords = centroids / corr_lengths[None, :]
    dist_sq = cdist(scaled_coords, scaled_coords, metric="sqeuclidean")

    if kernel == "gaussian":
        c_ee = 0.5 * np.exp(-0.5 * dist_sq)
    else:
        raise RuntimeError(f"Unsupported kernel = \"{kernel}\". Supported kernels: \"gaussian\".")

    return c_ee

def ComputeTruncatedKLExpansion(
        covariance_matrix: np.ndarray,
        weights: np.ndarray,
        number_of_modes: int,
        epsilon: float = 1e-6
    ) -> 'tuple[np.ndarray, np.ndarray, float]':
    """Solve weighted KL eigenproblem and truncate spatial modes."""

    n_entities = covariance_matrix.shape[0]

    if covariance_matrix.shape != (n_entities, n_entities):
        raise RuntimeError("Covariance matrix must be square.")
    if weights.shape != (n_entities,):
        raise RuntimeError("Weights shape mismatch with covariance matrix.")

    w_sqrt = np.sqrt(weights)
    c_sym = w_sqrt[:, None] * (covariance_matrix + np.diag(np.full(n_entities, epsilon))) * w_sqrt[None, :]

    total_variance = float(np.trace(c_sym))
    if total_variance <= 0.0:
        raise RuntimeError("Total field variance must be positive.")

    if number_of_modes < 1:
        raise RuntimeError(f"\"number_of_modes\" must be >= 1 [ number_of_modes = {number_of_modes} ].")

    k_solve = min(number_of_modes, n_entities)

    # Use eigsh when k_solve is strictly smaller than matrix size on non-trivial meshes.
    eigvals, non_scaled_eigvecs = spla.eigsh(c_sym, k=k_solve, which="LA")
    eigvecs = non_scaled_eigvecs / w_sqrt[:, None]

    # Sort descending.
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    # Deterministic sign convention on eigenvectors.
    for r in range(eigvecs.shape[1]):
        max_idx = int(np.argmax(np.abs(eigvecs[:, r])))
        if eigvecs[max_idx, r] < 0.0:
            eigvecs[:, r] *= -1.0

    global_variance_coverage = np.sum(eigvals) / total_variance

    return eigvals, eigvecs, global_variance_coverage

def SampleStandardNormalRealizations(
        number_of_modes: int,
        number_of_samples: int,
        sampling_method: str = "sobol",
        seed: int = 42
    ) -> 'np.ndarray':
    """Draw standard normal KL coefficient vectors xi^(s) in R^m."""

    if number_of_modes < 1:
        raise RuntimeError(f"\"number_of_modes\" must be >= 1 [ number_of_modes = {number_of_modes} ].")
    if number_of_samples < 0:
        raise RuntimeError(f"\"number_of_samples\" must be >= 0 [ number_of_samples = {number_of_samples} ].")

    if number_of_samples > 0:
        if sampling_method == "sobol":
            sampler = qmc.Sobol(d=number_of_modes, scramble=True, seed=seed)
            if (number_of_samples & (number_of_samples - 1)) == 0:
                u = sampler.random_base2(m=int(np.log2(number_of_samples)))
            else:
                u = sampler.random(n=number_of_samples)
            xi_samples = norm.ppf(np.clip(u, 1e-12, 1.0 - 1e-12))
        elif sampling_method == "lhs":
            sampler = qmc.LatinHypercube(d=number_of_modes, seed=seed)
            u = sampler.random(n=number_of_samples)
            xi_samples = norm.ppf(np.clip(u, 1e-12, 1.0 - 1e-12))
        elif sampling_method == "monte_carlo":
            rng = np.random.default_rng(seed)
            xi_samples = rng.standard_normal(size=(number_of_samples, number_of_modes))
        else:
            raise RuntimeError(
                f"Unsupported sampling_method = \"{sampling_method}\". Supported: \"sobol\", \"lhs\", \"monte_carlo\"."
            )
    else:
        xi_samples = np.empty((0, number_of_modes), dtype=np.float64)

    return xi_samples

