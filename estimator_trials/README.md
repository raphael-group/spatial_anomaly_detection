# Estimator benchmarks

Compare four estimators on the [archived simulations](../data/README.md) with 30 spatial neighbors per condition. Run from the repository root.

```sh
python -m unittest estimator_trials.test_estimators
python -m estimator_trials.run
python -m estimator_trials.summarize
```

The runner overwrites score CSVs in `outputs/`. Use `--dataset scurve` for one dataset or `--method alternatives` to skip MELD. The summary requires all 16 files.

[Score maps](outputs/maps.png) · [Metrics](outputs/metrics.csv)

**Interpretation** — The checkerboard masks are reconstructed. Matching two masks to published MELD results may favor MELD. The spatial spiral has no verified mask. For known ground truth, use the [synthetic comparison](../notebooks/synthetic_comparison.ipynb).
