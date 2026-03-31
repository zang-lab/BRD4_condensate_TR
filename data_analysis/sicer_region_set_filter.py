#!/usr/bin/env python3

"""Build pH-sensitive and pH-insensitive region sets from SICER results."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Filter SICER differential results into reusable region sets."
    )
    parser.add_argument("--brd4-diff", required=True, help="BRD4 SICER differential results TSV/CSV.")
    parser.add_argument("--h3k27ac-diff", required=True, help="H3K27ac SICER differential results TSV/CSV.")
    parser.add_argument("--brd4-fdr-col", default="FDR")
    parser.add_argument("--brd4-logfc-col", default="log2FC")
    parser.add_argument("--h3k27ac-fdr-col", default="FDR")
    parser.add_argument("--h3k27ac-logfc-col", default="log2FC")
    parser.add_argument("--fdr-threshold", type=float, default=0.01)
    parser.add_argument("--logfc-threshold", type=float, default=0.25)
    parser.add_argument("--chrom-col", default="chrom")
    parser.add_argument("--start-col", default="start")
    parser.add_argument("--end-col", default="end")
    parser.add_argument("--outdir", required=True)
    return parser.parse_args()


def load_table(path: str) -> pd.DataFrame:
    source = Path(path)
    if source.suffix.lower() == ".csv":
        return pd.read_csv(source)
    return pd.read_csv(source, sep="\t")


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    brd4 = load_table(args.brd4_diff)
    h3k27ac = load_table(args.h3k27ac_diff)

    key_cols = [args.chrom_col, args.start_col, args.end_col]
    merged = brd4.merge(
        h3k27ac[key_cols + [args.h3k27ac_fdr_col, args.h3k27ac_logfc_col]],
        on=key_cols,
        suffixes=("_brd4", "_h3k27ac"),
        how="inner",
    )

    # The manuscript logic uses BRD4 gain without matching H3K27ac gain
    # to define candidate condensate-associated pH-sensitive regions.
    brd4_sensitive = (
        (merged[args.brd4_fdr_col] < args.fdr_threshold)
        & (merged[args.brd4_logfc_col] > args.logfc_threshold)
    )
    h3k27ac_not_sensitive = merged[args.h3k27ac_fdr_col] >= args.fdr_threshold
    h3k27ac_not_up = merged[args.h3k27ac_logfc_col] <= args.logfc_threshold

    sensitive = merged[brd4_sensitive & h3k27ac_not_sensitive].copy()
    insensitive = merged[
        (merged[args.brd4_fdr_col] >= args.fdr_threshold)
        & (merged[args.h3k27ac_fdr_col] >= args.fdr_threshold)
    ].copy()
    brd4_only = merged[brd4_sensitive & h3k27ac_not_up].copy()

    outputs = {
        "pH_sensitive_regions.tsv": sensitive,
        "pH_insensitive_regions.tsv": insensitive,
        "BRD4_sensitive_without_H3K27ac_gain.tsv": brd4_only,
    }
    for name, frame in outputs.items():
        frame.to_csv(outdir / name, sep="\t", index=False)

    pd.DataFrame(
        {
            "set_name": list(outputs),
            "n_regions": [len(frame) for frame in outputs.values()],
        }
    ).to_csv(outdir / "summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
