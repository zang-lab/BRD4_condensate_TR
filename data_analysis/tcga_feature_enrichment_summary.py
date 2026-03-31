#!/usr/bin/env python3

"""Summarize which TCGA peak features are enriched among survival-associated peaks."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import fisher_exact


SE_COLUMNS = [
    "HCT-116_SE",
    "HCT-116_SE.unique.noTB",
    "HCT-116_unique_SE_no_THP1",
    "HCT-116_unique_SE_ov_THP1",
    "T-cell_SE_unique_no_HCT-116",
    "THP-1_unique_SE_no_HCT-116_and_TB",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Summarize survival-associated TCGA peak features.")
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--immune-p-threshold", type=float, default=0.2)
    return parser.parse_args()


def label_from_col(col: str) -> str:
    match = re.match(r"^([A-Za-z0-9_]+?)_MA\d+\.\d+$", col)
    if match:
        return f"{match.group(1).replace('__', '/').upper()} motif"
    return col


def is_binary_feature(series: pd.Series) -> bool:
    values = set(series.dropna().unique().tolist())
    return values.issubset({0, 1})


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.matrix)
    required = {"logrank_p_two_sided", "direction_by_logrank", "cd8_immune_assoc_pvalue"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    df = df[df["cd8_immune_assoc_pvalue"] >= args.immune_p_threshold].copy()
    df["sig"] = df["logrank_p_two_sided"] < 0.05
    df["better"] = df["sig"] & df["direction_by_logrank"].astype(str).str.lower().eq("better")
    df["worse"] = df["sig"] & df["direction_by_logrank"].astype(str).str.lower().eq("worse")

    excluded = {
        "chr", "start", "end", "peak_id",
        "cd8_immune_assoc_pvalue", "logrank_p_two_sided", "direction_by_logrank",
        "p_more_open_better", "p_more_open_worse", "n_more_open", "n_less_open",
        "sig", "better", "worse",
    }
    feature_cols = [col for col in df.columns if col not in excluded and (col in SE_COLUMNS or is_binary_feature(df[col]))]

    rows = []
    all_total = len(df)
    all_worse = int(df["worse"].sum())

    for col in feature_cols:
        subset = df[df[col] == 1]
        n = len(subset)
        if n == 0:
            continue
        worse_n = int(subset["worse"].sum())
        pvalue = fisher_exact([[worse_n, n - worse_n], [all_worse, all_total - all_worse]], alternative="greater").pvalue
        rows.append(
            {
                "feature": col,
                "label": label_from_col(col),
                "total_peaks": n,
                "significant_worse_survival_peaks": worse_n,
                "percent_worse_survival": 100.0 * worse_n / n,
                "pvalue_vs_all": pvalue,
            }
        )

    result = pd.DataFrame(rows).sort_values("percent_worse_survival", ascending=False)
    result.to_csv(outdir / "feature_summary.tsv", sep="\t", index=False)

    top = result.head(20)
    plt.figure(figsize=(max(8, len(top) * 0.4), 5))
    bars = plt.bar(top["label"], top["percent_worse_survival"], color="#E45756", edgecolor="black", linewidth=0.4)
    plt.xticks(rotation=90)
    plt.ylabel("Percent of peaks with worse survival")
    plt.title("TCGA feature enrichment among worse-survival peaks")

    for bar, pvalue in zip(bars, top["pvalue_vs_all"]):
        if pvalue < 0.05:
            plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5, "*", ha="center", va="bottom", color="red")

    plt.tight_layout()
    plt.savefig(outdir / "feature_summary_barplot.png", dpi=300)


if __name__ == "__main__":
    main()
