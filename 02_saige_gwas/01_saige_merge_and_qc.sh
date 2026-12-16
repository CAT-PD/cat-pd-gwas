#!/usr/bin/env bash
# =============================================================================
# STEP 01 - Merge the SAIGE step 2 output, write the GWAS Catalog file, compute
#           genomic inflation and list genome-wide significant and suggestive loci.
# Usage:  bash 01_saige_merge_and_qc.sh
# Output: $OUT/SAIGE_STEP2/merged/
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
STEP2_DIR="$OUT/SAIGE_STEP2"; OUT_MERGE_DIR="$STEP2_DIR/merged"; mkdir -p "$OUT_MERGE_DIR"
n=$(ls "$STEP2_DIR"/*.done 2>/dev/null | wc -l)
[ "$n" -eq 22 ] || { echo "Only $n of 22 chromosomes finished - run 00_saige_step2.sh first."; exit 1; }
$RSCRIPT "$(dirname "$0")/01_saige_merge_and_qc.R" "$STEP2_DIR" "$OUT_MERGE_DIR" | tee "$OUT_MERGE_DIR/06_report.txt"
