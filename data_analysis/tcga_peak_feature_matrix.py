#!/usr/bin/env python3

"""Annotate TCGA ATAC peaks with SE and motif overlaps."""

from __future__ import annotations

import argparse
import glob
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create a TCGA ATAC peak-feature matrix from BED overlaps.")
    parser.add_argument("--peak-bed", required=True)
    parser.add_argument("--logrank-csv", required=True)
    parser.add_argument("--se-dir", required=True)
    parser.add_argument("--motif-dir", required=True)
    parser.add_argument("--tmarker-dir", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def intersect_binary(a_bed: str, b_bed: str) -> np.ndarray:
    proc = subprocess.run(
        ["bedtools", "intersect", "-a", a_bed, "-b", b_bed, "-c"],
        capture_output=True,
        text=True,
        check=True,
    )
    return np.array([1 if int(line.rstrip("\n").split("\t")[-1]) > 0 else 0 for line in proc.stdout.splitlines()], dtype=np.int8)


def clean_name(filename: str) -> str:
    if filename.endswith(".sorted.bed"):
        return filename[:-11]
    if filename.endswith(".bed"):
        return filename[:-4]
    return filename


def main() -> None:
    args = parse_args()

    base = pd.read_csv(
        args.peak_bed,
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3, 6],
        names=["chr", "start", "end", "peak_id", "cd8_immune_assoc_pvalue"],
    )
    logrank = pd.read_csv(args.logrank_csv).rename(columns={"peak": "peak_id"})
    df = base.merge(logrank, on="peak_id", how="left")

    with tempfile.TemporaryDirectory() as tmpdir:
        peak_path = Path(tmpdir) / "peaks.bed"
        with peak_path.open("w", encoding="utf-8") as handle:
            for row in df.itertuples(index=False):
                handle.write(f"{row.chr}\t{row.start}\t{row.end}\t{row.peak_id}\n")

        # Add one binary column per BED track so downstream enrichment tests
        # can work directly from a single matrix file.
        for folder in [args.se_dir, args.motif_dir, args.tmarker_dir]:
            for bed in sorted(glob.glob(os.path.join(folder, "*.bed"))):
                col = clean_name(os.path.basename(bed))
                values = intersect_binary(str(peak_path), bed)
                if col in df.columns:
                    df[col] = ((df[col].astype(int).to_numpy() + values.astype(int)) > 0).astype(int)
                else:
                    df[col] = values

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output, index=False)


if __name__ == "__main__":
    main()
