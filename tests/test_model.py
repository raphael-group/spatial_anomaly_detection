"""Check estimator selection against the original function interface."""

import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse.linalg import eigsh

from scripts import Sardine, legacy
from scripts.estimators import MultiscaleKNN, RandomWalk, RuLSIF


def fixed_start(matrix, *args, **kwargs):
    kwargs["v0"] = np.random.default_rng(90).normal(size=matrix.shape[0])
    return eigsh(matrix, *args, **kwargs)


class TestModel(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        self.xy = [rng.normal(size=(n, 2)) for n in (12, 15, 13)]
        self.expr = [rng.normal(size=(len(x), 5)) for x in self.xy]
        self.trees = legacy.create_spatialKDTrees(self.xy[:1], self.xy[1:2])

    @patch("scipy.sparse.linalg.eigsh", new=fixed_start)
    def test_pairwise(self):
        inputs = (self.xy[1][[0, 5, 3, 5]], self.trees, self.expr[:2])
        shared = legacy.calculate_anomaly_score
        local = legacy.calculate_anomaly_score_localManifold
        cases = [
            (Sardine(), shared, {}),
            (Sardine("global_meld", knn=3, beta=10), shared, dict(knn=3, beta=10)),
            (Sardine("local_meld", knn=3, beta=10), local, dict(knn=3, beta=10)),
            (Sardine("random_walk", k=4, steps=3), shared, dict(estimator=RandomWalk(4, 3))),
            (Sardine("multiscale_knn", scales=[2, 4]), shared,
             dict(estimator=MultiscaleKNN([2, 4]))),
            (Sardine("rulsif", ridge=0.02), shared, dict(estimator=RuLSIF(0.02))),
        ]
        for model, original, params in cases:
            with self.subTest(estimator=model.estimator):
                expected = original(*inputs, neighborhood_size=5, **params)
                actual = model.calculate_anomaly_score(
                    self.xy[:2], self.expr[:2], neighborhood_size=5, query_coordinates=inputs[0]
                )
                np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)

    @patch("scipy.sparse.linalg.eigsh", new=fixed_start)
    def test_joint_meld(self):
        expected = legacy.calculate_anomaly_score_multi_condition(
            self.xy, self.expr, neighborhood_size=5, knn=3
        )
        actual = Sardine(knn=3).calculate_anomaly_score_multi_condition(
            self.xy, self.expr, neighborhood_size=5
        )
        np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)

        model = Sardine("local_meld", knn=3)
        means, medians = model.calculate_anomaly_score_multi_condition(
            self.xy[:2], self.expr[:2], neighborhood_size=5
        )
        pairwise = model.calculate_anomaly_score(
            self.xy[:2], self.expr[:2], neighborhood_size=5
        )
        np.testing.assert_allclose(means[len(self.xy[0]):], pairwise, atol=1e-10, rtol=0)
        self.assertEqual(len(medians), len(means))

    def test_shared_coordinates_and_default_queries(self):
        model = Sardine("random_walk", k=3)
        xy = self.xy[0]
        expr = [self.expr[0], self.expr[1][:len(xy)]]
        expected = legacy.calculate_anomaly_score(
            xy, legacy.create_spatialKDTrees([xy], [xy]), expr,
            neighborhood_size=4, estimator=RandomWalk(k=3),
        )
        np.testing.assert_allclose(model.calculate_anomaly_score(xy, expr, 4), expected)
        np.testing.assert_allclose(model.calculate_anomaly_score([xy, xy], expr, 4), expected)

    def test_spatial_inputs(self):
        model = Sardine()
        with self.assertRaisesRegex(ValueError, "one expression row"):
            model.calculate_anomaly_score(self.xy[:2], self.expr[1:], 4)
        with self.assertRaisesRegex(ValueError, "num_replicates"):
            model.calculate_anomaly_score(self.xy, self.expr, 4)
        with self.assertRaisesRegex(ValueError, "query_coordinates"):
            model.calculate_anomaly_score(self.xy[:2], self.expr[:2], 4, query_coordinates=[1])
        for method in (model.calculate_anomaly_score, model.calculate_anomaly_score_multi_condition):
            for key in ("knn", "beta", "spatial_KDTrees"):
                with self.assertRaises(TypeError):
                    method(self.xy[:2], self.expr[:2], **{key: 2})

    def test_invalid_options(self):
        with self.assertRaisesRegex(ValueError, "global_meld.*local_meld"):
            Sardine("unknown")
        with self.assertRaisesRegex(ValueError, "beta.*random_walk.*k, steps"):
            Sardine("random_walk", beta=10)
        for name in ("global_meld", "local_meld", "multiscale_knn", "rulsif"):
            with self.assertRaisesRegex(ValueError, "steps"):
                Sardine(name, steps=3)
        with self.assertRaisesRegex(ValueError, "two conditions"):
            Sardine("rulsif").calculate_anomaly_score_multi_condition(self.xy, self.expr, 5)

    def test_custom_estimator(self):
        class Constant:
            def __init__(self, weight):
                self.weight = weight

            def fit(self, expression):
                pass

            def densities(self, labels, rows):
                return np.tile([1, self.weight], (len(rows), 1))

        with patch.dict(Sardine._estimators):
            Sardine.register_estimator("constant", Constant)
            with self.assertRaisesRegex(ValueError, "weight"):
                Sardine("constant")
            with self.assertRaises(ValueError):
                Sardine.register_estimator("global_meld", Constant)
            model = Sardine("constant", weight=3)
            scores = model.calculate_anomaly_score(self.xy[:2], self.expr[:2], 5)
            np.testing.assert_allclose(scores, 0.75)
