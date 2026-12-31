"""Public interface for choosing a density estimator and scoring spatial data."""

from inspect import Parameter, signature

from . import scoring
from .estimators import MELDEstimator, MultiscaleKNN, RandomWalk, RuLSIF


class Sardine:
    """Choose an estimator once. Pass spatial settings when scoring.

    Sardine() fits one global MELD graph. Sardine("local_meld") fits a
    separate graph per window. Additional keywords configure the estimator.
    """

    _estimators = {
        "global_meld": MELDEstimator,
        "local_meld": MELDEstimator,
        "random_walk": RandomWalk,
        "multiscale_knn": MultiscaleKNN,
        "rulsif": RuLSIF,
    }

    @classmethod
    def register_estimator(cls, name, estimator_class):
        """Register a class with explicit constructor parameters, fit and densities."""
        if not isinstance(name, str) or not name.strip() or name in cls._estimators:
            raise ValueError("Choose a nonempty, unused estimator name.")
        if not isinstance(estimator_class, type) or not all(
            callable(getattr(estimator_class, method, None)) for method in ("fit", "densities")
        ):
            raise TypeError("An estimator class must implement fit and densities.")
        cls._estimators[name] = estimator_class

    def __init__(self, estimator="global_meld", **params):
        if not isinstance(estimator, str) or estimator not in self._estimators:
            choices = ", ".join(self._estimators)
            raise ValueError(f"Unknown estimator {estimator!r}. Choose from {choices}.")
        factory = self._estimators[estimator]
        constructor = signature(factory)
        valid = [key for key, arg in constructor.parameters.items()
                 if arg.kind in (Parameter.POSITIONAL_OR_KEYWORD, Parameter.KEYWORD_ONLY)]
        for key in params:
            if key not in valid:
                raise ValueError(
                    f"Unknown parameter {key!r} for estimator {estimator!r}. "
                    f"Valid parameters: {', '.join(valid) or 'none'}."
                )
        try:
            constructor.bind(**params)
        except TypeError as error:
            raise ValueError(f"Invalid parameters for {estimator!r}: {error}") from error
        self.estimator = estimator
        self._model = factory(**params)

    def calculate_anomaly_score(
        self, coordinates, expression, neighborhood_size=20, *,
        num_replicates=1, query_coordinates=None,
    ):
        """Score perturbed spots or explicit query coordinates in input order.

        Supply matching lists of coordinate and expression arrays, reference
        replicates first, perturbed replicates second. A single (spots, 2)
        NumPy array is also accepted when every slice shares coordinates.
        """
        return scoring.pairwise(
            coordinates, expression, neighborhood_size, num_replicates, query_coordinates,
            estimator=self._model, local=self.estimator == "local_meld",
        )

    def calculate_anomaly_score_multi_condition(
        self, coordinates_by_condition, expression_by_condition, neighborhood_size=20,
    ):
        """Return own-condition means and medians in condition and spot order."""
        return scoring.multi_condition(
            coordinates_by_condition, expression_by_condition, neighborhood_size,
            estimator=self._model, local=self.estimator == "local_meld",
        )
