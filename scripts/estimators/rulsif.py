import numpy as np
from scipy.linalg import solve
from scipy.spatial.distance import cdist


class RuLSIF:
    """Binary relative least-squares ratio fit at alpha=1/2, with RBF bases."""

    def __init__(self, ridge=0.01, bandwidth_factor=1.0):
        if ridge <= 0 or bandwidth_factor <= 0:
            raise ValueError("ridge and bandwidth_factor must be positive")
        self.ridge = ridge
        self.bandwidth_factor = bandwidth_factor

    def fit(self, expression):
        self.expression = expression

    def densities(self, labels, rows):
        if labels.max() != 2:
            raise ValueError("This RuLSIF implementation requires two conditions")
        active = np.flatnonzero(labels)
        x = self.expression[active]
        d2 = cdist(x, x, "sqeuclidean")
        positive = d2[d2 > 0]
        if not positive.size:
            return np.full((len(rows), 2), 0.5)
        sigma2 = np.median(positive) * self.bandwidth_factor**2
        # All window profiles serve as centers. Each class has mixture weight 1/2.
        phi = np.exp(-d2 / (2 * sigma2))
        ref = phi[labels[active] == 1]
        target = phi[labels[active] == 2]
        H = 0.5 * (ref.T @ ref / len(ref) + target.T @ target / len(target))
        theta = solve(H + self.ridge * np.eye(len(active)), target.mean(axis=0), assume_a="pos")
        # The relative density ratio is twice the equal-prior posterior.
        if np.all(labels[rows] > 0):
            query = phi[np.searchsorted(active, rows)]
        else:
            query = np.exp(-cdist(self.expression[rows], x, "sqeuclidean") / (2 * sigma2))
        p = np.clip(query @ theta / 2, 0, 1)
        return np.column_stack((1 - p, p))
