#!/usr/bin/env python3

"""Plot ranked BART transcriptional regulators."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot BART ranking results.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--label-column", default="TF")
    parser.add_argument("--score-column", default="irwin_hall_pvalue")
    parser.add_argument("--top-n", type=int, default=25)
    parser.add_argument("--highlight", nargs="*", default=[])
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    result = pd.read_csv(args.input, sep="\t")
    if args.label_column not in result.columns or args.score_column not in result.columns:
        raise ValueError(f"Input must contain {args.label_column!r} and {args.score_column!r}.")

    # BART reports smaller p-values for stronger factors, so plot rank against
    # -log10(p-value) for easy comparison across runs.
    result = result.sort_values(args.score_column, ascending=True).copy()
    result["rank"] = range(1, len(result) + 1)
    result["score_plot"] = -result[args.score_column].astype(float).map(lambda value: np.log10(max(value, 1e-300)))

    top = result.head(args.top_n).copy()
    highlight = {name.upper() for name in args.highlight}

    plt.figure(figsize=(6, 5))
    plt.scatter(top["rank"], top["score_plot"], s=18, color="#4C78A8")
    plt.xlabel("BART rank")
    plt.ylabel("-log10 Irwin-Hall p-value")
    plt.title("BART-enriched transcriptional regulators")

    for row in top.itertuples(index=False):
        label = str(getattr(row, args.label_column))
        if not highlight or label.upper() in highlight:
            plt.text(getattr(row, "rank"), getattr(row, "score_plot"), label, fontsize=8, ha="left", va="bottom")

    plt.tight_layout()
    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(outpath, dpi=300)


if __name__ == "__main__":
    main()
