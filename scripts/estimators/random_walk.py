import numpy as np
from scipy import sparse
from sklearn.neighbors import kneighbors_graph


class RandomWalk:
    """Lazy diffusion on a symmetric, unweighted expression kNN graph."""

    def __init__(self, k=8, steps=8):
        if k < 1 or steps < 1:
            raise ValueError("k and steps must be positive")
        self.k = k
        self.steps = steps

    def fit(self, expression):
        graph = kneighbors_graph(expression, self.k, include_self=False)
        graph = graph.maximum(graph.T)
        degree = np.asarray(graph.sum(axis=1)).ravel()
        transition = sparse.diags(1 / degree) @ graph
        self.propagate = ((transition.T + sparse.eye(len(expression))) * 0.5).tocsr()

    def densities(self, labels, rows):
        mass = (labels[:, None] == np.arange(1, labels.max() + 1)).astype(float)
        mass /= mass.sum(axis=0)
        for _ in range(self.steps):
            mass = self.propagate @ mass
        return mass[rows]
