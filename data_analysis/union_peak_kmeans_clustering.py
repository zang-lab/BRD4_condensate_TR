#!/usr/bin/env python3

"""Cluster union peaks with k-means and write PCA/heatmap outputs."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors as mcolors
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Cluster union peaks and generate PCA/heatmaps.")
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--k", type=int, default=7)
    parser.add_argument("--sep", default=",")
    parser.add_argument("--coord-cols", nargs=3, default=["chr", "start", "end"])
    parser.add_argument("--feature-cols", nargs="*", default=None)
    return parser.parse_args()


def zscore_cols(x: np.ndarray) -> np.ndarray:
    mu = np.nanmean(x, axis=0)
    sigma = np.nanstd(x, axis=0)
    sigma[sigma == 0] = 1.0
    return (x - mu) / sigma


def save_heatmap(matrix: np.ndarray, labels: np.ndarray, feature_names: list[str], output: Path, title: str) -> None:
    cmap = plt.cm.get_cmap("tab10", len(np.unique(labels)))
    cluster_colors = np.array([mcolors.to_rgba(cmap(label)) for label in labels]).reshape(len(labels), 1, 4)

    fig = plt.figure(figsize=(10, max(6, len(labels) * 0.01)))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 20], wspace=0.05)

    ax0 = fig.add_subplot(gs[0, 0])
    ax0.imshow(cluster_colors, aspect="auto", interpolation="nearest")
    ax0.set_xticks([])
    ax0.set_yticks([])
    ax0.set_title("cluster", fontsize=9)

    ax1 = fig.add_subplot(gs[0, 1])
    vmax = np.nanpercentile(np.abs(matrix), 99)
    im = ax1.imshow(matrix, aspect="auto", interpolation="nearest", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    ax1.set_xticks(np.arange(len(feature_names)))
    ax1.set_xticklabels(feature_names, rotation=60, ha="right", fontsize=8)
    ax1.set_yticks([])
    ax1.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.02)

    plt.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.matrix, sep=args.sep)
    feature_cols = args.feature_cols if args.feature_cols else [col for col in df.columns if col not in set(args.coord_cols)]
    numeric = df[feature_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    x = numeric.to_numpy(dtype=float)

    model = KMeans(n_clusters=args.k, n_init=50, random_state=42)
    clusters = model.fit_predict(x)
    embedding = PCA(n_components=2, random_state=42).fit_transform(x)

    assignments = df[args.coord_cols].copy()
    assignments["cluster"] = clusters
    assignments.to_csv(outdir / "cluster_assignments.tsv", sep="\t", index=False)

    # Sort rows by cluster and then by PCA1 so the heatmap has smooth blocks.
    order = np.lexsort((embedding[:, 0], clusters))
    ordered_x = x[order]
    ordered_clusters = clusters[order]

    save_heatmap(ordered_x, ordered_clusters, feature_cols, outdir / "heatmap_raw.png", "Union peak heatmap")
    save_heatmap(zscore_cols(ordered_x), ordered_clusters, feature_cols, outdir / "heatmap_zscore.png", "Union peak heatmap (z-score)")

    plt.figure(figsize=(6, 5))
    for cluster in sorted(np.unique(clusters)):
        idx = clusters == cluster
        plt.scatter(embedding[idx, 0], embedding[idx, 1], s=4, label=f"Cluster {cluster}", alpha=0.75)
    plt.xlabel("PCA1")
    plt.ylabel("PCA2")
    plt.title("K-means clustering of union peaks")
    plt.legend(markerscale=3, frameon=False)
    plt.tight_layout()
    plt.savefig(outdir / "PCA_clusters.png", dpi=300)


if __name__ == "__main__":
    main()
