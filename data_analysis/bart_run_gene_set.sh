#!/usr/bin/env bash
set -euo pipefail

# Run BART in gene-set mode on a simple one-gene-per-line file.

usage() {
  cat <<'EOF'
Usage:
  bart_run_gene_set.sh \
    --genes gene_list.txt \
    --species mm10 \
    --name bart_genes \
    --outdir results/bart_gene
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --genes) GENES="$2"; shift 2 ;;
    --species) SPECIES="$2"; shift 2 ;;
    --name) NAME="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage; exit 1 ;;
  esac
done

: "${GENES:?Missing --genes}"
: "${SPECIES:?Missing --species}"
: "${NAME:?Missing --name}"
: "${OUTDIR:?Missing --outdir}"

mkdir -p "${OUTDIR}"

bart geneset \
  -i "${GENES}" \
  -s "${SPECIES}" \
  -o "${OUTDIR}/${NAME}"
