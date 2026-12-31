"""Pointwise density backends for Sardine."""

from typing import Protocol

import numpy as np

from .estimators.meld import MELDEstimator


class DensityEstimator(Protocol):
    """Implement these two methods on any object passed as estimator=."""

    def fit(self, expression: np.ndarray):
        """Prepare a spots-by-features matrix, replacing any previous fit."""
        ...

    def densities(self, labels: np.ndarray, rows: np.ndarray) -> np.ndarray:
        """Return densities at rows, with columns for labels 1 through C.

        labels has one entry per fitted spot. Zero means outside the current
        window. Use only positive labels as condition samples. Return shape
        (len(rows), C) in the requested row order, on a common linear scale.
        """
        ...


def focal_likelihoods(estimator: DensityEstimator, labels, rows, focal_id):
    """Normalize across conditions at each requested spot before aggregation."""
    densities = np.asarray(estimator.densities(labels, rows))
    expected = (len(rows), int(labels.max()))
    if densities.shape != expected:
        raise ValueError(f"Expected pointwise densities of shape {expected}, got {densities.shape}.")

    if isinstance(estimator, MELDEstimator):
        # Preserve MELD's L1 convention, including tiny signed filter residuals.
        from meld.utils import normalize_densities

        return normalize_densities(densities)[:, focal_id - 1]

    densities = densities.astype(float, copy=False)
    if not np.isfinite(densities).all() or (densities < 0).any():
        raise ValueError("Pointwise densities must be finite and nonnegative.")
    scale = densities.max(axis=1)
    if (scale == 0).any():
        raise ValueError("At least one density must be positive at each requested spot.")
    # Rescale first so very large finite densities cannot overflow the sum.
    scaled = densities / scale[:, None]
    return scaled[:, focal_id - 1] / scaled.sum(axis=1)
