"""Exercise the estimator contract without importing MELD."""

import unittest
from unittest.mock import Mock

import numpy as np

from scripts import legacy as Sardine


class RecordingEstimator:
    def __init__(self):
        self.fits = []
        self.calls = []

    def fit(self, expression):
        self.fits.append(expression)

    def densities(self, labels, rows):
        self.calls.append((labels.copy(), rows.copy()))
        # Different totals distinguish averaging likelihoods from pooling densities.
        return np.array([[1, 3, 6], [2, 2, 1]])[:, :labels.max()]


class TestEstimator(unittest.TestCase):
    def setUp(self):
        self.xy = np.array([[0, 0], [1, 0], [2, 0]])
        self.trees = Sardine.create_spatialKDTrees([self.xy], [self.xy])
        self.expr = [np.arange(3)[:, None] + i * 3 for i in range(3)]
        self.model = RecordingEstimator()

    def test_shared(self):
        scores = Sardine.calculate_anomaly_score(
            self.xy[[0, 2]], self.trees, self.expr[:2], neighborhood_size=2,
            estimator=self.model,
        )
        self.assertEqual(len(self.model.fits), 1)
        np.testing.assert_array_equal(self.model.fits[0].ravel(), np.arange(6))
        labels, rows = self.model.calls[1]
        np.testing.assert_array_equal(labels, [0, 1, 1, 0, 2, 2])
        np.testing.assert_array_equal(rows, [5, 4])
        np.testing.assert_allclose(scores, [0.625, 0.625])

    def test_local(self):
        scores = Sardine.calculate_anomaly_score_localManifold(
            self.xy[[0, 2]], self.trees, self.expr[:2], neighborhood_size=2,
            estimator=self.model,
        )
        self.assertEqual(len(self.model.fits), 2)
        np.testing.assert_array_equal(self.model.fits[1].ravel(), [2, 1, 5, 4])
        labels, rows = self.model.calls[1]
        np.testing.assert_array_equal(labels, [1, 1, 2, 2])
        np.testing.assert_array_equal(rows, [2, 3])
        np.testing.assert_allclose(scores, [0.625, 0.625])

    def test_joint(self):
        means, medians = Sardine.calculate_anomaly_score_multi_condition(
            [self.xy] * 3, self.expr, neighborhood_size=2, estimator=self.model,
        )
        self.assertEqual(len(self.model.fits), 1)
        for result in (means, medians):
            np.testing.assert_allclose(result, np.repeat([0.25, 0.35, 0.4], 3))

    def test_bad_densities(self):
        model = Mock()
        for output in ([[1]], [[0, 0]], [[1, -1]], [[np.nan, 1]], [[1, np.inf]]):
            with self.subTest(output=output), self.assertRaises(ValueError):
                model.densities.return_value = output
                Sardine.calculate_anomaly_score(
                    self.xy[:1], self.trees, self.expr[:2], neighborhood_size=1,
                    estimator=model,
                )
