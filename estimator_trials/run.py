"""Run from the repository root with python -m estimator_trials.run."""
from pathlib import Path
import argparse
import time

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from scripts import Sardine

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
DATASETS = ["checkerboard_simple_mvn", "scurve", "checkerboard_spiral", "spiral_shape_mvn"]


def load(name):
    prefix = ROOT.parent / "data" / name
    spatial_spiral = name == "spiral_shape_mvn"
    meta = pd.read_csv(str(prefix) + ("_synthetic_meta_df.csv" if spatial_spiral else "_meta.csv"))
    expr = np.loadtxt(str(prefix) + ("_synthetic_expresion.csv" if spatial_spiral else "_expr.csv"), delimiter=",")
    masks = [meta.label == group for group in ("cond_1", "cond_2")]
    xy = [meta.loc[m, ["x", "y"]].to_numpy() for m in masks]
    np.testing.assert_array_equal(*xy)
    spots = meta.loc[masks[1], ["barcode", "x", "y"]].copy()
    return spots, (xy, [expr[m] for m in masks])


def run(name, method, model):
    spots, inputs = load(name)
    np.random.seed(42)
    start = time.perf_counter()
    with threadpool_limits(limits=1):
        scores = model.calculate_anomaly_score(*inputs, neighborhood_size=30)
    elapsed = time.perf_counter() - start
    assert len(scores) == len(spots) and np.isfinite(scores).all()
    spots["score"] = scores
    OUT.mkdir(exist_ok=True)
    spots.to_csv(OUT / f"{name}_{method}.csv", index=False)
    print(name, method, round(elapsed, 2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=["meld", "alternatives", "all"], default="all")
    parser.add_argument("--dataset", choices=DATASETS)
    args = parser.parse_args()
    methods = {}
    if args.method != "alternatives":
        methods["meld"] = Sardine("global_meld", knn=8, beta=10)
    if args.method != "meld":
        methods.update(walk=Sardine("random_walk"), knn=Sardine("multiscale_knn"),
                       rulsif=Sardine("rulsif"))
    for dataset in ([args.dataset] if args.dataset else DATASETS):
        for method, model in methods.items():
            run(dataset, method, model)
