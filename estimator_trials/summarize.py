"""Summarize completed runs. Masks are reconstructions, not supplied labels."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from .run import DATASETS, OUT

# Tile number is 3 * floor(x / 11) + floor(y / 11).
TILES = {
    "checkerboard_simple_mvn": [0, 2, 4, 6, 8],
    "scurve": [2, 3, 6, 7, 8],
    "checkerboard_spiral": [1, 6, 7, 8],
}
METHODS = {"meld": "MELD", "walk": "Random walk", "knn": "Multiscale kNN", "rulsif": "RuLSIF"}
NAMES = ["MVN\ncheckerboard", "S-curve\ncheckerboard", "Spiral manifold\ncheckerboard", "MVN\nspatial spiral"]


def summarize():
    fig, axes = plt.subplots(4, 4, figsize=(9.3, 9.6))
    fig.subplots_adjust(left=.18, right=.97, top=.89, bottom=.12, wspace=.08, hspace=.1)
    fig.text(.18, .965, "Sardine  /  Synthetic comparisons", fontsize=18, weight="bold")
    fig.text(.18, .936, "Same spatial windows · 30 spots per condition · shared color scale", fontsize=11)
    records = []
    for i, dataset in enumerate(DATASETS):
        for j, (method, title) in enumerate(METHODS.items()):
            df = pd.read_csv(OUT / f"{dataset}_{method}.csv")
            score = df.score.to_numpy()
            record = dict(dataset=dataset, method=method, spots=len(df), mask="unavailable",
                          minimum=score.min(), maximum=score.max())
            if dataset in TILES:
                mask = (3 * (df.x // 11) + df.y // 11).isin(TILES[dataset]).to_numpy()
                record.update(mask="reconstructed" if i == 0 else "inferred", 
                              auroc=roc_auc_score(mask, score),
                              mse=np.mean((score - (0.5 + 0.5 * mask))**2),
                              background=score[~mask].mean(), anomaly=score[mask].mean())
            records.append(record)
            ax = axes[i, j]
            grid = df.pivot(index="y", columns="x", values="score")
            assert np.isfinite(grid.values).all()
            im = ax.imshow(grid, origin="lower", interpolation="nearest", vmin=.35, vmax=1, cmap="viridis")
            ax.set(xticks=[], yticks=[], frame_on=False)
            if i == 0:
                ax.set_title(title, fontsize=12, weight="bold", pad=10)
            if j == 0:
                ax.set_ylabel(NAMES[i], rotation=0, ha="right", va="center", labelpad=12)
    fig.colorbar(im, cax=fig.add_axes([.29, .067, .57, .016]), orientation="horizontal",
                 ticks=[.35, .5, .6, .7, .8, .9, 1], label="Mean perturbed-condition likelihood")
    fig.savefig(OUT / "maps.png", dpi=160)
    plt.close(fig)
    metrics = pd.DataFrame(records)
    metrics.to_csv(OUT / "metrics.csv", index=False)
    print(metrics.round(4).to_string(index=False))


if __name__ == "__main__":
    summarize()
