#!/usr/bin/env python3

"""Run peak-wise Kaplan-Meier/log-rank tests for TCGA ATAC peaks."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run peak-wise TCGA ATAC survival analysis.")
    parser.add_argument("--atac-matrix", required=True)
    parser.add_argument("--clinical-json", required=True)
    parser.add_argument("--cutoff", type=float, default=0.5)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--mode",
        choices=["univariate", "multivariate"],
        default="univariate",
        help="Run the original peak-wise log-rank workflow or a multivariate Cox workflow.",
    )
    parser.add_argument(
        "--multivariate-peaks",
        nargs="+",
        default=None,
        help="Peak IDs to include in the multivariate Cox model.",
    )
    parser.add_argument(
        "--groups-output",
        default=None,
        help="Optional CSV path for per-case group assignments in multivariate mode.",
    )
    return parser.parse_args()


def build_survival_table(region_df: pd.DataFrame, region: str, cutoff: float) -> pd.DataFrame:
    df = pd.DataFrame(index=region_df.index)
    df["time"] = region_df[["days_to_death", "days_to_last_follow_up"]].fillna(0).astype(float).max(axis=1)
    df = df[df["time"] > 0].copy()

    n = len(df)
    k = max(int(n * cutoff), 0)
    high_idx = df.index[:k]
    low_idx = df.index[-k:] if k > 0 else df.index[0:0]
    df = df.loc[high_idx.union(low_idx)].copy()
    df.loc[high_idx, "group"] = "more_open"
    df.loc[low_idx, "group"] = "less_open"
    df["status"] = region_df.loc[df.index, "vital_status"].replace({"Dead": 1, "Alive": 0}).astype(int)
    df["score"] = region_df.loc[df.index, region]
    return df


def direction_from_medians(more_open: pd.Series, less_open: pd.Series) -> str:
    return "better" if np.median(more_open) > np.median(less_open) else "worse"


def build_multivariate_design(sig_df: pd.DataFrame, clinical_df: pd.DataFrame, peaks: list[str]) -> pd.DataFrame:
    missing = [peak for peak in peaks if peak not in sig_df.index]
    if missing:
        raise ValueError(f"Requested peaks not found in ATAC matrix: {missing}")

    design = clinical_df.copy()
    design["time"] = design[["days_to_death", "days_to_last_follow_up"]].fillna(0).astype(float).max(axis=1)
    design = design[design["time"] > 0].copy()
    design["status"] = design["vital_status"].replace({"Dead": 1, "Alive": 0}).astype(int)

    for peak in peaks:
        design[peak] = pd.to_numeric(sig_df.loc[peak, design.index], errors="coerce")

    design = design.replace([np.inf, -np.inf], np.nan).dropna(subset=["time", "status", *peaks])
    return design[["time", "status", *peaks]]


def split_equal_groups(scores: pd.Series, cutoff: float) -> pd.Series:
    ordered = scores.sort_values()
    n = len(ordered)
    k = max(int(n * cutoff), 1)
    groups = pd.Series(index=ordered.index, dtype="object")
    groups.loc[ordered.index[:k]] = "low_risk"
    groups.loc[ordered.index[-k:]] = "high_risk"
    return groups.dropna()


def run_multivariate(design: pd.DataFrame, peaks: list[str], cutoff: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    cph = CoxPHFitter()
    cph.fit(design, duration_col="time", event_col="status", show_progress=False)

    risk_scores = pd.Series(cph.predict_log_partial_hazard(design).squeeze(), index=design.index, name="cox_linear_predictor")
    groups = split_equal_groups(risk_scores, cutoff)
    design = design.loc[groups.index].copy()
    risk_scores = risk_scores.loc[groups.index]

    mean_openness = design[peaks].mean(axis=1)
    group_means = mean_openness.groupby(groups).mean()
    if group_means["high_risk"] >= group_means["low_risk"]:
        named_groups = groups.map({"high_risk": "more_open", "low_risk": "less_open"})
    else:
        named_groups = groups.map({"high_risk": "less_open", "low_risk": "more_open"})

    more = named_groups == "more_open"
    test = logrank_test(
        design.loc[more, "time"],
        design.loc[~more, "time"],
        event_observed_A=design.loc[more, "status"],
        event_observed_B=design.loc[~more, "status"],
    )
    direction = direction_from_medians(design.loc[more, "time"], design.loc[~more, "time"])
    p_two = float(test.p_value)

    summary = pd.DataFrame(
        [{
            "peaks": ";".join(peaks),
            "n_peaks": len(peaks),
            "cox_logrank_p_two_sided": p_two,
            "direction_by_logrank": direction,
            "p_more_open_better": p_two / 2.0 if direction == "better" else 1.0 - p_two / 2.0,
            "p_more_open_worse": p_two / 2.0 if direction == "worse" else 1.0 - p_two / 2.0,
            "n_more_open": int(more.sum()),
            "n_less_open": int((~more).sum()),
        }]
    )

    groups_df = design.copy()
    groups_df["mean_openness"] = mean_openness
    groups_df["cox_linear_predictor"] = risk_scores
    groups_df["risk_group"] = groups
    groups_df["group"] = named_groups
    groups_df = groups_df.reset_index(names="case_id")

    return summary, groups_df


def main() -> None:
    args = parse_args()

    sig_df = pd.read_csv(args.atac_matrix, sep="\t", index_col=3)
    sig_df = sig_df.iloc[:, 6:]
    sig_df.columns = [col.split("_", 1)[1] if "_" in str(col) else str(col) for col in sig_df.columns]
    sig_df.columns = [str(col).strip().lower() for col in sig_df.columns]

    with open(args.clinical_json, "r", encoding="utf-8") as handle:
        clinical_list = json.load(handle)

    clinical_rows = {}
    sig_cases = set(sig_df.columns)
    for case in clinical_list:
        case_id = str(case.get("case_id", "")).strip().lower()
        if case_id not in sig_cases:
            continue
        demographic = case.get("demographic", {})
        diagnoses = case.get("diagnoses", [{}])
        clinical_rows[case_id] = {
            "vital_status": demographic.get("vital_status"),
            "days_to_last_follow_up": diagnoses[0].get("days_to_last_follow_up"),
            "days_to_death": demographic.get("days_to_death"),
        }

    clinical_df = pd.DataFrame.from_dict(clinical_rows, orient="index")
    common = [cid for cid in sig_df.columns if cid in clinical_df.index]
    sig_df = sig_df[common]
    clinical_df = clinical_df.loc[common]

    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)

    if args.mode == "multivariate":
        if not args.multivariate_peaks:
            raise ValueError("--multivariate-peaks is required when --mode multivariate")
        summary_df, groups_df = run_multivariate(sig_df, clinical_df, args.multivariate_peaks, args.cutoff)
        summary_df.to_csv(outpath, index=False)
        if args.groups_output:
            groups_path = Path(args.groups_output)
            groups_path.parent.mkdir(parents=True, exist_ok=True)
            groups_df.to_csv(groups_path, index=False)
        return

    rows = []
    for region in sig_df.index:
        scores = sig_df.loc[region, clinical_df.index]
        region_df = pd.concat([clinical_df, scores.rename(region)], axis=1).sort_values(by=region, ascending=False)
        surv = build_survival_table(region_df, region, args.cutoff)
        if surv.shape[0] < 2 or surv["group"].nunique() < 2:
            continue

        more = surv["group"] == "more_open"
        test = logrank_test(
            surv.loc[more, "time"],
            surv.loc[~more, "time"],
            event_observed_A=surv.loc[more, "status"],
            event_observed_B=surv.loc[~more, "status"],
        )
        direction = direction_from_medians(surv.loc[more, "time"], surv.loc[~more, "time"])
        p_two = float(test.p_value)
        rows.append(
            {
                "peak": region,
                "logrank_p_two_sided": p_two,
                "direction_by_logrank": direction,
                "p_more_open_better": p_two / 2.0 if direction == "better" else 1.0 - p_two / 2.0,
                "p_more_open_worse": p_two / 2.0 if direction == "worse" else 1.0 - p_two / 2.0,
                "n_more_open": int(more.sum()),
                "n_less_open": int((~more).sum()),
            }
        )

    pd.DataFrame(rows).to_csv(outpath, index=False)


if __name__ == "__main__":
    main()
