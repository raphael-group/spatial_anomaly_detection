import numpy as np
from scipy.spatial.distance import cdist


class MultiscaleKNN:
    """Mean class proportions across scales, including self and splitting ties."""

    def __init__(self, scales=(5, 10, 20)):
        if not scales or any(k < 1 for k in scales):
            raise ValueError("Provide positive neighborhood sizes")
        self.scales = scales

    def fit(self, expression):
        self.expression = expression

    def densities(self, labels, rows):
        active = np.flatnonzero(labels)
        if max(self.scales) > len(active):
            raise ValueError("Largest k exceeds the number of spots in the window")
        distances = cdist(self.expression[rows], self.expression[active], "sqeuclidean")
        classes = labels[active, None] == np.arange(1, labels.max() + 1)
        ordered = np.sort(distances, axis=1)
        total = np.zeros((len(rows), classes.shape[1]))
        for k in self.scales:
            cutoff = ordered[:, k - 1, None]
            inside = distances < cutoff
            tied = distances == cutoff
            fraction = (k - inside.sum(axis=1)) / tied.sum(axis=1)
            weights = inside + tied * fraction[:, None]
            total += (weights @ classes) / k
        return total / len(self.scales)
