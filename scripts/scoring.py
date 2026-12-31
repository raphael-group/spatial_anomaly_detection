"""Compare expression in aligned spatial neighborhoods across conditions."""

import numpy as np
from scipy.spatial import KDTree

from .density_estimators import DensityEstimator, focal_likelihoods


def _validate_inputs(coordinates_by_condition, expression_by_condition, neighborhood_size):
    coords = [np.asarray(xy) for xy in coordinates_by_condition]
    matrices = [np.asarray(x) for x in expression_by_condition]
    if len(coords) < 2 or len(coords) != len(matrices):
        raise ValueError("Provide paired coordinates and expression for at least two conditions.")
    if not isinstance(neighborhood_size, (int, np.integer)) or neighborhood_size < 1:
        raise ValueError("neighborhood_size must be a positive integer.")
    for i, (xy, matrix) in enumerate(zip(coords, matrices), start=1):
        if xy.ndim != 2 or xy.shape[1] != 2:
            raise ValueError(f"Condition {i} needs coordinates of shape (spots, 2).")
        if matrix.ndim != 2 or len(matrix) != len(xy):
            raise ValueError(f"Condition {i} needs one expression row per spot.")
        if matrix.shape[1] != matrices[0].shape[1]:
            raise ValueError("All conditions must have the same number of features.")
        if len(xy) < neighborhood_size:
            raise ValueError(f"Condition {i} has fewer than neighborhood_size spots.")

    return coords, matrices


def pairwise(coordinates, expression, neighborhood_size, num_replicates, query_coordinates,
             *, estimator, local):
    """Build one spatial index per replicate and score aligned queries."""
    if not isinstance(num_replicates, (int, np.integer)) or num_replicates < 1:
        raise ValueError("num_replicates must be a positive integer.")
    if isinstance(coordinates, np.ndarray) and coordinates.ndim == 2:
        coordinates = [coordinates] * (2 * num_replicates)
    coords, matrices = _validate_inputs(coordinates, expression, neighborhood_size)
    if len(coords) != 2 * num_replicates:
        raise ValueError("Provide 2 * num_replicates coordinate and expression arrays.")
    if query_coordinates is None:
        queries = np.vstack(coords[num_replicates:])
    else:
        queries = np.asarray(query_coordinates)
        if queries.ndim != 2 or queries.shape[1] != 2:
            raise ValueError("query_coordinates must have shape (queries, 2).")
    trees = [KDTree(xy) for xy in coords]
    score = _local if local else _global
    return score(queries, trees, matrices, num_replicates, neighborhood_size, estimator=estimator)


def _windows(coordinates, trees, matrices, num_replicates, neighborhood_size):
    """Yield reference and perturbed row indices into the stacked expression matrix."""
    # KDTree indices start at zero in each replicate. Translate them to joint rows.
    offsets = np.cumsum([0] + [matrix.shape[0] for matrix in matrices[:-1]])
    if any(tree.n < neighborhood_size for tree in trees):
        raise ValueError("Each replicate needs at least neighborhood_size spots.")
    for x, y in coordinates:
        rows = []
        for i in range(2 * num_replicates):
            _, indices = trees[i].query((x, y), k=neighborhood_size)
            rows.append(offsets[i] + np.atleast_1d(indices))
        yield np.concatenate(rows[:num_replicates]), np.concatenate(rows[num_replicates:])


def _global(
    coordinates,
    spatial_KDTrees,
    gene_feature_replicate_matrices,
    num_replicates=1,
    neighborhood_size=20,
    *,
    estimator: DensityEstimator,
):
    """Fit one shared model and average perturbed likelihoods per query."""
    expression = np.vstack(gene_feature_replicate_matrices)
    estimator.fit(expression)

    scores = []
    windows = _windows(coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
                       num_replicates, neighborhood_size)
    for reference, perturbed in windows:
        labels = np.zeros(len(expression), dtype=int)
        labels[reference] = 1
        labels[perturbed] = 2

        scores.append(np.mean(focal_likelihoods(estimator, labels, perturbed, 2)))
    return scores


def multi_condition(
    coordinates_by_condition,
    expression_by_condition,
    neighborhood_size=20,
    *,
    estimator: DensityEstimator,
    local=False,
):
    """Return (means, medians) of each spot's own-condition likelihood.

    Supply one aligned (spots, 2) array and one (spots, features) array per
    condition, in matching order. Pool replicates within each condition first.
    Both output lists follow input condition order, then spot order within
    each condition. Conditions may have different numbers of spots.

    Fit once on all profiles or refit per spatial window when local=True.
    At each spot, normalize densities across all conditions, then
    summarize the focal condition's likelihood over its own spatial neighbors.
    """
    coords, matrices = _validate_inputs(
        coordinates_by_condition, expression_by_condition, neighborhood_size
    )
    trees = [KDTree(xy) for xy in coords]
    offsets = np.cumsum([0] + [len(xy) for xy in coords[:-1]])
    condition_ids = list(range(1, len(coords) + 1))
    expression = np.vstack(matrices)
    if not local:
        estimator.fit(expression)

    means, medians = [], []
    for focal_id, points in enumerate(coords, start=1):
        for point in points:
            windows = []
            for tree, offset in zip(trees, offsets):
                _, indices = tree.query(point, k=neighborhood_size)
                rows = offset + np.atleast_1d(indices)
                windows.append(rows)

            if local:
                estimator.fit(expression[np.concatenate(windows)])
                labels = np.repeat(condition_ids, neighborhood_size)
                start = (focal_id - 1) * neighborhood_size
                focal_rows = np.arange(start, start + neighborhood_size)
            else:
                labels = np.zeros(len(expression), dtype=int)
                for condition_id, rows in zip(condition_ids, windows):
                    labels[rows] = condition_id
                focal_rows = windows[focal_id - 1]

            values = focal_likelihoods(estimator, labels, focal_rows, focal_id)
            means.append(np.mean(values))
            medians.append(np.median(values))
    return means, medians


def _local(
    coordinates,
    spatial_KDTrees,
    gene_feature_replicate_matrices,
    num_replicates=1,
    neighborhood_size=20,
    *,
    estimator: DensityEstimator,
):
    """Alternative to calculate_anomaly_score that refits the estimator per window.

    Arguments and output order are identical to the shared-graph version.
    """
    expression = np.vstack(gene_feature_replicate_matrices)
    per_condition = num_replicates * neighborhood_size
    labels = np.repeat([1, 2], per_condition)
    perturbed_rows = np.arange(per_condition, 2 * per_condition)

    scores = []
    windows = _windows(coordinates, spatial_KDTrees, gene_feature_replicate_matrices,
                       num_replicates, neighborhood_size)
    for reference, perturbed in windows:
        rows = np.concatenate([reference, perturbed])
        estimator.fit(expression[rows])
        scores.append(np.mean(focal_likelihoods(estimator, labels, perturbed_rows, 2)))
    return scores

