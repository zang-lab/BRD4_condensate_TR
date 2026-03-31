#!/usr/bin/env python3

"""Plot a heatmap from a per-region TF/ChIP signal matrix."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot a TF/ChIP signal heatmap from a signal matrix.")
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sep", default=",")
    parser.add_argument("--sort-by-row-mean", action="store_true")
    parser.add_argument("--zscore", action="store_true")
    return parser.parse_args()


def zscore_rows(x: np.ndarray) -> np.ndarray:
    mu = np.nanmean(x, axis=1, keepdims=True)
    sigma = np.nanstd(x, axis=1, keepdims=True)
    sigma[sigma == 0] = 1.0
    return (x - mu) / sigma


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.matrix, sep=args.sep)
    signal = df.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)

    if args.sort_by_row_mean:
        signal = signal[np.argsort(np.mean(signal, axis=1))[::-1], :]
    if args.zscore:
        signal = zscore_rows(signal)

    vmax = np.nanpercentile(np.abs(signal), 99)

    plt.figure(figsize=(6, max(4, signal.shape[0] * 0.015)))
    plt.imshow(signal, aspect="auto", interpolation="nearest", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    plt.colorbar(label="Signal")
    plt.xlabel("Bins")
    plt.ylabel("Regions")
    plt.title("TF/ChIP heatmap")
    plt.tight_layout()

    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(outpath, dpi=300)


if __name__ == "__main__":
    main()
