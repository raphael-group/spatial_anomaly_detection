import unittest

import numpy as np

from .estimators import MultiscaleKNN, RandomWalk, RuLSIF


class TrialTests(unittest.TestCase):
    def test_walk_mass_and_direction(self):
        model = RandomWalk(k=1, steps=1)
        model.fit(np.array([[0.], [1.], [3.]]))
        values = model.densities(np.array([1, 2, 0]), np.arange(3))
        np.testing.assert_allclose(values, [[.5, .25], [.5, .5], [0, .25]])

    def test_knn_tie_and_background(self):
        model = MultiscaleKNN((1, 2))
        model.fit(np.array([[0.], [1.], [-1.], [0.]]))
        values = model.densities(np.array([1, 2, 1, 0]), np.array([0]))
        np.testing.assert_allclose(values, [[.875, .125]])

    def test_ratio_direction_and_null(self):
        model = RuLSIF()
        labels = np.array([1, 1, 2, 2, 0])
        rows = np.array([3, 0])
        model.fit(np.array([[0.], [0.], [10.], [10.], [1.]]))
        values = model.densities(labels, rows)
        self.assertGreater(values[0, 1], .8)
        self.assertLess(values[1, 1], .2)
        np.testing.assert_allclose(values.sum(axis=1), 1)
        model.fit(np.ones((5, 2)))
        np.testing.assert_allclose(model.densities(labels, rows), .5)
