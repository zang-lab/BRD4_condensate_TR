#!/usr/bin/env python3

"""Calculate regulatory potential from a signal bedGraph around gene TSSs."""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def eprint(*args, **kwargs) -> None:
    print(*args, file=sys.stderr, **kwargs)


def open_maybe_gzip(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r", encoding="utf-8")


def load_bedgraph(bedgraph_path: str):
    pos_by_chr = defaultdict(list)
    val_by_chr = defaultdict(list)

    with open_maybe_gzip(bedgraph_path) as handle:
        for line in handle:
            if not line or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom, start, end, value = parts[:4]
            try:
                start_i = int(float(start))
                end_i = int(float(end))
                value_f = float(value)
            except ValueError:
                continue
            if end_i <= start_i:
                continue
            midpoint = (start_i + end_i) // 2
            pos_by_chr[chrom].append(midpoint)
            val_by_chr[chrom].append(value_f)

    for chrom in list(pos_by_chr):
        order = np.argsort(pos_by_chr[chrom])
        pos_by_chr[chrom] = np.asarray(pos_by_chr[chrom], dtype=np.int64)[order]
        val_by_chr[chrom] = np.asarray(val_by_chr[chrom], dtype=np.float64)[order]

    eprint(f"[bedGraph] loaded {sum(len(v) for v in pos_by_chr.values())} segments")
    return pos_by_chr, val_by_chr


def load_genes(genes_path: str):
    genes_by_chr = defaultdict(list)
    is_csv = genes_path.lower().endswith(".csv")

    if is_csv:
        with open_maybe_gzip(genes_path) as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames:
                raise ValueError("Gene CSV has no header.")
            gene_key = "gene_name" if "gene_name" in reader.fieldnames else "gene"
            for row in reader:
                try:
                    chrom = str(row["chrom"]).strip()
                    start = int(float(row["start"]))
                    end = int(float(row["end"]))
                    strand = str(row["strand"]).strip()
                    gene = str(row[gene_key]).strip()
                except Exception:
                    continue
                tss = start if strand == "+" else end
                genes_by_chr[chrom].append((gene, tss))
    else:
        with open_maybe_gzip(genes_path) as handle:
            for line in handle:
                if not line or line.startswith(("#", "track", "browser")):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                chrom, start, end, gene, _score, strand = parts[:6]
                try:
                    start_i = int(start)
                    end_i = int(end)
                except ValueError:
                    continue
                tss = start_i if strand == "+" else end_i
                genes_by_chr[chrom].append((gene, tss))

    for chrom in genes_by_chr:
        genes_by_chr[chrom].sort(key=lambda item: item[1])
    return genes_by_chr


def harmonize_chromosomes(genes_by_chr, pos_by_chr):
    gene_keys = set(genes_by_chr)
    peak_keys = set(pos_by_chr)
    if gene_keys & peak_keys:
        return genes_by_chr, pos_by_chr

    pos_with_chr = {k if k.startswith("chr") else f"chr{k}": v for k, v in pos_by_chr.items()}
    if gene_keys & set(pos_with_chr):
        return genes_by_chr, pos_with_chr

    genes_without_chr = {k[3:] if k.startswith("chr") else k: v for k, v in genes_by_chr.items()}
    if set(genes_without_chr) & peak_keys:
        return genes_without_chr, pos_by_chr

    eprint("[warning] no overlapping chromosome labels found after harmonization attempts")
    return genes_by_chr, pos_by_chr


def weight_sigmoid(distance_bp: np.ndarray, decay: float) -> np.ndarray:
    z = np.exp(-decay * distance_bp)
    return (2.0 * z) / (1.0 + z)


def rp_for_chrom(positions, values, genes, extension_bp: int, decay: float):
    if positions is None or len(positions) == 0:
        return [(gene, tss, 0.0) for gene, tss in genes]

    import bisect

    rows = []
    for gene, tss in genes:
        left = bisect.bisect_left(positions, tss - extension_bp)
        right = bisect.bisect_right(positions, tss + extension_bp)
        if right <= left:
            rows.append((gene, tss, 0.0))
            continue
        pos = positions[left:right]
        val = values[left:right]
        distances = np.abs(pos - tss).astype(np.float64)
        weights = weight_sigmoid(distances, decay)
        rows.append((gene, tss, float(np.dot(weights, val))))
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute regulatory potential from bedGraph-like signal.")
    parser.add_argument("--bedgraph", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--extension-bp", type=int, default=100000)
    parser.add_argument("--half-life-bp", type=float, default=10000.0)
    parser.add_argument("--decay", type=float, default=None)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    decay = float(args.decay) if args.decay is not None else float(np.log(2.0) / args.half_life_bp)

    pos_by_chr, val_by_chr = load_bedgraph(args.bedgraph)
    genes_by_chr = load_genes(args.genes)
    genes_by_chr, pos_by_chr = harmonize_chromosomes(genes_by_chr, pos_by_chr)

    rows = []
    for chrom, gene_list in genes_by_chr.items():
        rows.extend(
            (gene, chrom, tss, rp)
            for gene, tss, rp in rp_for_chrom(pos_by_chr.get(chrom), val_by_chr.get(chrom), gene_list, args.extension_bp, decay)
        )

    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    with outpath.open("w", encoding="utf-8") as handle:
        handle.write("gene\tchrom\tTSS\tRP\n")
        for gene, chrom, tss, rp in rows:
            handle.write(f"{gene}\t{chrom}\t{tss}\t{rp:.6g}\n")

    eprint(f"[done] wrote {len(rows)} rows to {outpath}")


if __name__ == "__main__":
    main()
