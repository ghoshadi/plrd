#!/usr/bin/env python3
"""Plot each cleaned dataset next to one WGAN realization (rep 1 of the evaluations)."""

import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib  # version 3.8.2

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np  # version 1.26.4
import pandas as pd  # version 2.2.0
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[1]
EVAL = ROOT / "evaluations"
DATASETS = ["Lee", "senate", "LudMill", "Meyersson", "Mats_read", "Mats_math", "JL_read", "JL_math",
            "Oreopoulos", "Akhtari_4th_grade", "Akhtari_8th_grade", "Akhtari_teacher"]
BINARY = {"Akhtari_teacher"}
COLORS = ("#CC3311", "#009E73")


def wgan_rep_1(dataset):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "batch"
        subprocess.run([sys.executable, str(EVAL / "generate_wgan_batch.py"), dataset, "1", "1", str(out),
                        "--root", str(ROOT)], check=True)
        return pd.read_parquet(out / "df_1.parquet")


def regressogram(df, width=0.02):
    edges = np.arange(-1, 1 + width / 2, width)
    bins = np.clip(np.digitize(df["x"], edges) - 1, 0, len(edges) - 2)
    means = df.groupby(bins)["y"].mean()
    return edges[means.index] + width / 2, means.to_numpy()


def panel(ax, x, y, label, xlim, ylim, size):
    for side in (0, 1):
        keep = (x >= 0) == side
        ax.scatter(x[keep], y[keep], s=size, c=COLORS[side], alpha=0.8, linewidths=0)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel(label)
    ax.xaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 5, 10]))
    ax.tick_params(axis="y", labelrotation=90)


def padded_range(a, b, pad=0.04):
    lo, hi = min(np.min(a), np.min(b)), max(np.max(a), np.max(b))
    return lo - pad * (hi - lo), hi + pad * (hi - lo)


def main():
    out = Path(__file__).resolve().parent
    for dataset in DATASETS:
        real = pd.read_csv(ROOT.parent / "Datasets" / f"{dataset}.csv")[["x", "y"]]
        fake = wgan_rep_1(dataset)
        # binary outcomes are shown as bin means
        if dataset in BINARY:
            pts = [regressogram(real), regressogram(fake)]
        else:
            pts = [(d["x"].to_numpy(), d["y"].to_numpy()) for d in (real, fake)]
        # both panels share the axis limits
        xlim = padded_range(pts[0][0], pts[1][0])
        ylim = padded_range(pts[0][1], pts[1][1])
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        for ax, (x, y), label in zip(axes, pts, ("Original data", "Simulation realization")):
            panel(ax, x, y, label, xlim, ylim, size=16 if dataset in BINARY else 6)
        fig.tight_layout()
        fig.savefig(out / f"{dataset}_wgan_vs_real.pdf")
        plt.close(fig)
        print(f"{dataset}: wrote {dataset}_wgan_vs_real.pdf")


if __name__ == "__main__":
    main()
