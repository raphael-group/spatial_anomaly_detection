"""Regression scores captured from the original Sardine.py with MELD 1.0.2."""

import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse.linalg import eigsh

from scripts import Sardine


def fixed_start(matrix, *args, **kwargs):
    # PyGSP estimates the largest eigenvalue from a random starting vector.
    # Fix only that vector during testing and keep the actual SciPy solver.
    kwargs["v0"] = np.random.default_rng(90).normal(size=matrix.shape[0])
    return eigsh(matrix, *args, **kwargs)


class TestSardine(unittest.TestCase):
    @patch("scipy.sparse.linalg.eigsh", new=fixed_start)
    def test_original_scores(self):
        rng = np.random.default_rng(42)
        # Each case gives replicate count, options, shared and local graph scores.
        cases = [
            (1, {},
             [0.508832924545, 0.508419007964, 0.517734614691],
             [0.505599203372, 0.502989424320, 0.505131244389]),
            (2, dict(neighborhood_size=7, knn=4, beta=10),
             [0.645325266338, 0.640426188190, 0.683237339309],
             [0.533794461245, 0.514792068559, 0.573161580550]),
            (2, dict(neighborhood_size=1, knn=2, beta=10),
             [0.999689680551, 0.940668047597, 0.833420727261],
             [0.500025062514, 0.510474280149, 0.501159813435]),
        ]
        for reps, options, shared, local in cases:
            sizes = [29, 34, 31, 39][:2 * reps]
            coords = [rng.normal(size=(n, 2)) for n in sizes]
            matrices = [rng.normal(size=(n, 6)) for n in sizes]
            queries = coords[-1][[4, 0, 2, 4]]
            window = options.get("neighborhood_size", 20)
            params = {k: v for k, v in options.items() if k != "neighborhood_size"}
            for name, expected in [("global_meld", shared), ("local_meld", local)]:
                with self.subTest(method=name, options=options):
                    actual = Sardine(name, **params).calculate_anomaly_score(
                        coords, matrices, num_replicates=reps, neighborhood_size=window,
                        query_coordinates=queries,
                    )
                    self.assertIsInstance(actual, list)
                    np.testing.assert_allclose(actual, expected + expected[:1], atol=1e-8, rtol=0)

    def test_oversized_window(self):
        xy = np.zeros((3, 2))
        with self.assertRaisesRegex(ValueError, "neighborhood_size"):
            Sardine("local_meld").calculate_anomaly_score(xy, [xy, xy])

    @patch("scipy.sparse.linalg.eigsh", new=fixed_start)
    def test_joint_scores_match_binary_for_second_condition(self):
        rng = np.random.default_rng(12)
        xy = [rng.normal(size=(n, 2)) for n in (12, 15)]
        expr = [rng.normal(size=(len(points), 5)) for points in xy]
        means, medians = Sardine(knn=4).calculate_anomaly_score_multi_condition(
            xy, expr, neighborhood_size=3
        )
        self.assertEqual(len(means), 27)
        self.assertEqual(len(medians), 27)
        binary = Sardine(knn=4).calculate_anomaly_score(
            xy, expr, neighborhood_size=3
        )
        np.testing.assert_allclose(means[12:], binary)

    def test_three_conditions(self):
        rng = np.random.default_rng(20)
        xy = [rng.normal(size=(n, 2)) for n in (9, 10, 11)]
        expr = [rng.normal(size=(len(points), 5)) for points in xy]
        means, medians = Sardine(knn=4).calculate_anomaly_score_multi_condition(
            xy, expr, neighborhood_size=1
        )
        self.assertEqual(len(means), 30)
        np.testing.assert_array_equal(means, medians)
        self.assertTrue(all(0 <= score <= 1 for score in means))
        with self.assertRaisesRegex(ValueError, "one expression row"):
            Sardine(knn=4).calculate_anomaly_score_multi_condition(
                xy, expr[::-1], neighborhood_size=1
            )
