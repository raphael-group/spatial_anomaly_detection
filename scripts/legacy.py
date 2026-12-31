"""Original module API for callers with prebuilt trees. New code should use Sardine."""

from scipy.spatial import KDTree

from . import scoring
from .estimators import MELDEstimator


def create_spatialKDTrees(coordinate_set_1, coordinate_set_2):
    return [KDTree(xy) for group in (coordinate_set_1, coordinate_set_2) for xy in group]


def calculate_anomaly_score(
    coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
    num_replicates=1, neighborhood_size=20, knn=8, beta=15, *, estimator=None,
):
    return scoring._global(
        coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
        num_replicates, neighborhood_size,
        estimator=MELDEstimator(knn, beta) if estimator is None else estimator,
    )


def calculate_anomaly_score_localManifold(
    coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
    num_replicates=1, neighborhood_size=20, knn=8, beta=15, *, estimator=None,
):
    return scoring._local(
        coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
        num_replicates, neighborhood_size,
        estimator=MELDEstimator(knn, beta) if estimator is None else estimator,
    )


def calculate_anomaly_score_multi_condition(
    coordinates_by_condition, expression_by_condition, neighborhood_size=20,
    knn=8, beta=15, *, estimator=None, local=False,
):
    return scoring.multi_condition(
        coordinates_by_condition, expression_by_condition, neighborhood_size,
        estimator=MELDEstimator(knn, beta) if estimator is None else estimator, local=local,
    )
