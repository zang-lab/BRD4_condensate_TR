#!/usr/bin/env python3

"""Plot a mean composite signal profile from a matrix of aligned regions."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot a composite profile from a computeMatrix-style table.")
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sep", default="\t")
    parser.add_argument("--skip-cols", type=int, default=0)
    parser.add_argument("--label", default="Signal")
    parser.add_argument("--title", default="Composite profile")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.matrix, sep=args.sep, header=None)
    signal = df.iloc[:, args.skip_cols:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    # The composite profile is the mean signal across all aligned regions.
    mean_profile = np.nanmean(signal, axis=0)
    sem_profile = np.nanstd(signal, axis=0) / np.sqrt(max(signal.shape[0], 1))
    x = np.arange(signal.shape[1])

    plt.figure(figsize=(6, 4))
    plt.plot(x, mean_profile, color="#4C78A8", linewidth=2, label=args.label)
    plt.fill_between(x, mean_profile - sem_profile, mean_profile + sem_profile, color="#4C78A8", alpha=0.25)
    plt.axvline(signal.shape[1] / 2, linestyle="--", color="black", linewidth=1)
    plt.xlabel("Relative position")
    plt.ylabel("Mean signal")
    plt.title(args.title)
    plt.legend(frameon=False)
    plt.tight_layout()

    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(outpath, dpi=300)


if __name__ == "__main__":
    main()
