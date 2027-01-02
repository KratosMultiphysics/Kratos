import abc
from typing import Optional
import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import ResolveMaskNames


class CrowdingRadiusMethod(abc.ABC):
    """Abstract interface for computing per-sensor spatial crowding radii."""

    @abc.abstractmethod
    def ComputeCrowdingRadius(
        self,
        sensor_model_part: Kratos.ModelPart,
        distance_matrix: KratosSI.DistanceMatrix,
        sensor_group_data: 'Optional[ComponentDataView]' = None
    ) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        """Compute a 1D nodal DoubleTensorAdaptor of per-sensor crowding radii."""
        pass

    @abc.abstractmethod
    def Check(self, crowding_factor: float) -> None:
        """Validate method configuration against the given crowding factor."""
        pass

    @abc.abstractmethod
    def __eq__(self, other: object) -> bool:
        """Return True if other represents the same crowding radius method configuration."""
        pass


def ComputeKthNearestNeighborDistances(distance_matrix: KratosSI.DistanceMatrix, k: int) -> np.ndarray:
    """Compute the k-th nearest-neighbor distance d_k(i) for each candidate."""
    n_items = distance_matrix.GetNumberOfItems()
    if n_items < 2:
        raise RuntimeError(f"At least 2 candidates are required to compute k-NN distances [ n_items = {n_items} ].")
    if k <= 0 or k >= n_items:
        raise RuntimeError(f"Neighbor rank k must satisfy 1 <= k < n_items [ k = {k}, n_items = {n_items} ].")

    upper = np.asarray(distance_matrix.GetDistances(), dtype=np.float64)
    dist_mat = np.zeros((n_items, n_items), dtype=np.float64)
    triu_i, triu_j = np.triu_indices(n_items, k=1)
    dist_mat[triu_i, triu_j] = upper
    dist_mat[triu_j, triu_i] = upper
    np.fill_diagonal(dist_mat, np.inf)
    return np.partition(dist_mat, k - 1, axis=1)[:, k - 1].copy()


class ManualCrowdingRadiusMethod(CrowdingRadiusMethod):
    """Assigns a uniform user-specified crowding radius to all sensors."""

    def __init__(self, parameters: Kratos.Parameters) -> None:
        default_settings = Kratos.Parameters("""{
            "type"  : "manual",
            "value" : 0.0
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        self.value = parameters["value"].GetDouble()
        if self.value < 0.0:
            raise RuntimeError(f"\"crowding_radius\" must be non-negative [ crowding_radius = {self.value} ].")

    def ComputeCrowdingRadius(
        self,
        sensor_model_part: Kratos.ModelPart,
        distance_matrix: KratosSI.DistanceMatrix,
        sensor_group_data: 'Optional[ComponentDataView]' = None
    ) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(
            sensor_model_part.Nodes,
            Kratos.DoubleNDData([sensor_model_part.NumberOfNodes()], self.value),
            copy=False
        )

    def Check(self, crowding_factor: float) -> None:
        if crowding_factor > 0.0 and self.value <= 0.0:
            raise RuntimeError(f"\"crowding_radius\" must be positive when \"crowding_factor\" > 0 [ crowding_radius = {self.value} ].")

    def __eq__(self, other: object) -> bool:
        return isinstance(other, ManualCrowdingRadiusMethod) and self.value == other.value


class KnnPackingCrowdingRadiusMethod(CrowdingRadiusMethod):
    """Computes k-NN packing crowding radii (per-sensor d_{k_pack}(i) or median)."""

    def __init__(self, parameters: Kratos.Parameters) -> None:
        default_settings = Kratos.Parameters("""{
            "type"                      : "knn_packing",
            "target_number_of_sensors"  : 1.0,
            "use_median"                : false
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        self.target_number_of_sensors = parameters["target_number_of_sensors"].GetDouble()
        self.use_median = parameters["use_median"].GetBool()
        if self.target_number_of_sensors <= 0.0:
            raise RuntimeError(f"\"target_number_of_sensors\" must be positive [ target_number_of_sensors = {self.target_number_of_sensors} ].")

    def ComputeCrowdingRadius(
        self,
        sensor_model_part: Kratos.ModelPart,
        distance_matrix: KratosSI.DistanceMatrix,
        sensor_group_data: 'Optional[ComponentDataView]' = None
    ) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        n_items = distance_matrix.GetNumberOfItems()
        if n_items < 2:
            raise RuntimeError(f"At least 2 candidates are required to estimate k-NN packing radius [ n_items = {n_items} ].")
        k_pack = max(1, min(n_items - 1, int(np.floor(n_items / self.target_number_of_sensors))))
        radii = ComputeKthNearestNeighborDistances(distance_matrix, k_pack)
        if self.use_median:
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(
                sensor_model_part.Nodes,
                Kratos.DoubleNDData([sensor_model_part.NumberOfNodes()], float(np.median(radii))),
                copy=False
            )
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(
            sensor_model_part.Nodes,
            Kratos.DoubleNDData(radii),
            copy=False
        )

    def Check(self, crowding_factor: float) -> None:
        if self.target_number_of_sensors <= 0.0:
            raise RuntimeError(f"\"target_number_of_sensors\" must be positive [ target_number_of_sensors = {self.target_number_of_sensors} ].")

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, KnnPackingCrowdingRadiusMethod)
            and self.target_number_of_sensors == other.target_number_of_sensors
            and self.use_median == other.use_median
        )


class KnnSpacingCrowdingRadiusMethod(CrowdingRadiusMethod):
    """Computes k-NN nearest-neighbor spacing crowding radii (per-sensor kappa*d_1(i) or median)."""

    def __init__(self, parameters: Kratos.Parameters) -> None:
        default_settings = Kratos.Parameters("""{
            "type"           : "knn_spacing",
            "spacing_factor" : 1.0,
            "use_median"     : false
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        self.spacing_factor = parameters["spacing_factor"].GetDouble()
        self.use_median = parameters["use_median"].GetBool()
        if self.spacing_factor <= 0.0:
            raise RuntimeError(f"\"spacing_factor\" must be positive [ spacing_factor = {self.spacing_factor} ].")

    def ComputeCrowdingRadius(
        self,
        sensor_model_part: Kratos.ModelPart,
        distance_matrix: KratosSI.DistanceMatrix,
        sensor_group_data: 'Optional[ComponentDataView]' = None
    ) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        radii = self.spacing_factor * ComputeKthNearestNeighborDistances(distance_matrix, 1)
        if self.use_median:
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(
                sensor_model_part.Nodes,
                Kratos.DoubleNDData([sensor_model_part.NumberOfNodes()], float(np.median(radii))),
                copy=False
            )
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(
            sensor_model_part.Nodes,
            Kratos.DoubleNDData(radii),
            copy=False
        )

    def Check(self, crowding_factor: float) -> None:
        if self.spacing_factor <= 0.0:
            raise RuntimeError(f"\"spacing_factor\" must be positive [ spacing_factor = {self.spacing_factor} ].")

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, KnnSpacingCrowdingRadiusMethod)
            and self.spacing_factor == other.spacing_factor
            and self.use_median == other.use_median
        )


class MaskSimilarityCrowdingRadiusMethod(CrowdingRadiusMethod):
    """Computes per-sensor radii from expected cosine similarity of masks within max_radius."""

    def __init__(self, parameters: Kratos.Parameters) -> None:
        default_settings = Kratos.Parameters("""{
            "type"                 : "mask_similarity",
            "min_radius"           : 0.0,
            "max_radius"           : 0.0,
            "similarity_threshold" : 0.9,
            "sensor_mask_names"    : []
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        self.min_radius = parameters["min_radius"].GetDouble()
        self.max_radius = parameters["max_radius"].GetDouble()
        self.similarity_threshold = parameters["similarity_threshold"].GetDouble()
        self.sensor_mask_names = parameters["sensor_mask_names"].GetStringArray()
        if self.min_radius < 0.0:
            raise RuntimeError(f"\"min_radius\" must be non-negative [ min_radius = {self.min_radius} ].")
        if self.max_radius < self.min_radius:
            raise RuntimeError(f"\"max_radius\" must be >= \"min_radius\" [ min_radius = {self.min_radius}, max_radius = {self.max_radius} ].")
        if self.similarity_threshold < -1.0 or self.similarity_threshold > 1.0:
            raise RuntimeError(f"\"similarity_threshold\" must be in [-1, 1] [ similarity_threshold = {self.similarity_threshold} ].")

    def ComputeCrowdingRadius(
        self,
        sensor_model_part: Kratos.ModelPart,
        distance_matrix: KratosSI.DistanceMatrix,
        sensor_group_data: 'Optional[ComponentDataView]' = None
    ) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        if sensor_group_data is None:
            raise RuntimeError("MaskSimilarityCrowdingRadiusMethod requires sensor_group_data to access sensor masks.")
        n_items = distance_matrix.GetNumberOfItems()
        if n_items != sensor_model_part.NumberOfNodes():
            raise RuntimeError(f"DistanceMatrix size ({n_items}) does not match sensor node count ({sensor_model_part.NumberOfNodes()}).")

        upper = np.asarray(distance_matrix.GetDistances(), dtype=np.float64)
        triu_i, triu_j = np.triu_indices(n_items, k=1)
        within = upper <= self.max_radius
        pair_i = triu_i[within]
        pair_j = triu_j[within]
        pair_d = upper[within]

        mask_names = ResolveMaskNames(sensor_group_data, self.sensor_mask_names)
        mask_statuses: 'list[KratosSI.SensorMaskStatus]' = []
        for mask_name in mask_names:
            ms = next((c for c in GetMaskStatusControllers(sensor_group_data, mask_name) if isinstance(c, KratosSI.SensorMaskStatus)), None)
            if ms is None:
                raise RuntimeError(f"SensorMaskStatus controller not found for sensor_mask_name = \"{mask_name}\".")
            if ms.GetMasks().Size1() == 0 or ms.GetMasks().Size2() == 0:
                ms.Update()
            if ms.GetMasks().Size2() != n_items:
                raise RuntimeError(f"Mask sensor count ({ms.GetMasks().Size2()}) does not match DistanceMatrix size ({n_items}).")
            mask_statuses.append(ms)

        radii = np.full(n_items, self.max_radius, dtype=np.float64)
        if pair_i.size > 0:
            pair_sim_sum = np.zeros(pair_i.size, dtype=np.float64)
            for ms in mask_statuses:
                masks = np.array(ms.GetMasks(), dtype=np.float64)
                norms = np.linalg.norm(masks, axis=0)
                normalized = np.divide(masks, norms, out=np.zeros_like(masks), where=norms > 0.0)
                if pair_i.size * 8 >= n_items * n_items:
                    sim_mat = normalized.T @ normalized
                    pair_sim_sum += sim_mat[pair_i, pair_j]
                else:
                    for chunk_start in range(0, pair_i.size, 4096):
                        chunk_end = min(chunk_start + 4096, pair_i.size)
                        pair_sim_sum[chunk_start:chunk_end] += np.sum(
                            normalized[:, pair_i[chunk_start:chunk_end]] * normalized[:, pair_j[chunk_start:chunk_end]],
                            axis=0
                        )

            expected_sim = pair_sim_sum / len(mask_statuses)
            below = expected_sim < self.similarity_threshold
            np.minimum.at(radii, pair_i[below], pair_d[below])
            np.minimum.at(radii, pair_j[below], pair_d[below])

        np.clip(radii, self.min_radius, self.max_radius, out=radii)
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(
            sensor_model_part.Nodes,
            Kratos.DoubleNDData(radii),
            copy=False
        )

    def Check(self, crowding_factor: float) -> None:
        if crowding_factor > 0.0 and self.max_radius <= 0.0:
            raise RuntimeError(f"\"max_radius\" must be positive when \"crowding_factor\" > 0 [ max_radius = {self.max_radius} ].")

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, MaskSimilarityCrowdingRadiusMethod)
            and self.min_radius == other.min_radius
            and self.max_radius == other.max_radius
            and self.similarity_threshold == other.similarity_threshold
            and self.sensor_mask_names == other.sensor_mask_names
        )


def CreateCrowdingRadiusMethod(parameters: Kratos.Parameters) -> CrowdingRadiusMethod:
    """Create a CrowdingRadiusMethod instance from Kratos crowding_radius_settings parameters."""
    method_dict = {
        "manual"          : ManualCrowdingRadiusMethod,
        "knn_packing"     : KnnPackingCrowdingRadiusMethod,
        "knn_spacing"     : KnnSpacingCrowdingRadiusMethod,
        "mask_similarity" : MaskSimilarityCrowdingRadiusMethod,
    }
    method_type = parameters["type"].GetString() if parameters.Has("type") else "manual"
    if method_type in method_dict:
        return method_dict[method_type](parameters)
    raise RuntimeError(f"Unsupported crowding_radius_settings type = \"{method_type}\". Supported: \"manual\", \"knn_packing\", \"knn_spacing\", \"mask_similarity\".")
