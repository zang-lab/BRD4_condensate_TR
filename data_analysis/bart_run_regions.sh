#!/usr/bin/env bash
set -euo pipefail

# Run BART in region mode on a BED file. The input BED can include a score
# column, such as a differential-region significance score.

usage() {
  cat <<'EOF'
Usage:
  bart_run_regions.sh \
    --regions foreground.bed \
    --species mm10 \
    --name bart_regions \
    --outdir results/bart_region \
    [--score-column 4]
EOF
}

SCORE_COLUMN=4

while [[ $# -gt 0 ]]; do
  case "$1" in
    --regions) REGIONS="$2"; shift 2 ;;
    --species) SPECIES="$2"; shift 2 ;;
    --name) NAME="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --score-column) SCORE_COLUMN="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage; exit 1 ;;
  esac
done

: "${REGIONS:?Missing --regions}"
: "${SPECIES:?Missing --species}"
: "${NAME:?Missing --name}"
: "${OUTDIR:?Missing --outdir}"

mkdir -p "${OUTDIR}"

bart regions \
  -i "${REGIONS}" \
  -s "${SPECIES}" \
  --score_column "${SCORE_COLUMN}" \
  -o "${OUTDIR}/${NAME}"
