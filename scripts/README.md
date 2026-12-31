# Python API

```python
from scripts import Sardine

model = Sardine("global_meld", knn=8, beta=10)
scores = model.calculate_anomaly_score(
    coordinates=[reference_xy, perturbed_xy],
    expression=[reference_expr, perturbed_expr],
    neighborhood_size=30,
)
```

Align slices first. Match coordinate rows `(spots, 2)` to expression rows `(spots, genes)` and keep gene order consistent. If both slices share coordinates, pass one NumPy array.

Sardine builds spatial trees internally and returns one score per perturbed spot. Higher scores indicate stronger evidence for the perturbed condition. Use `query_coordinates` to score other locations.

## Choosing an estimator

Set estimator parameters when creating the model. Defaults are shown below.

| Estimator | Parameters |
| --- | --- |
| `global_meld` (default, one shared graph) | `knn=8, beta=15` |
| `local_meld` (one graph per window) | `knn=8, beta=15` |
| `random_walk` | `k=8, steps=8` |
| `multiscale_knn` | `scales=(5, 10, 20)` |
| `rulsif` (two conditions only) | `ridge=0.01, bandwidth_factor=1.0` |

## Replicates and conditions

- **Paired replicates** — Set `num_replicates` per condition. List all reference replicates first in both inputs. The default window includes 20 spots per replicate.
- **Multiple conditions** — Pool replicates within each condition. `model.calculate_anomaly_score_multi_condition(coordinates, expression)` returns means and medians of each spot’s own-condition likelihood in condition and spot order.

## Custom density estimators

Implement [fit and densities](density_estimators.py), then call `Sardine.register_estimator("custom", MyEstimator)`. Declare constructor parameters explicitly. See [built-in estimators](estimators/).

Older scripts with prebuilt trees can use `from scripts import legacy as Sardine`.
