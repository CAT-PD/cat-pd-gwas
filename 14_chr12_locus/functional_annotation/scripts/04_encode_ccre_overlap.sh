#!/usr/bin/env bash
# Step 'encode-ccre': overlap of the six variants with ENCODE candidate cis-regulatory elements
# (cCREs, GRCh38 bigBed converted to BED; bedtools intersect). Writes all rows and the overlaps only.
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/project.env"

: "${CCRE_BIGBED:?Set CCRE_BIGBED to the ENCODE cCRE GRCh38 bigBed file}"
[[ -f "$CCRE_BIGBED" ]] || {
  printf 'ERROR: CCRE_BIGBED does not exist: %s\n' "$CCRE_BIGBED" >&2
  exit 2
}
command -v "$BIGBEDTOBED" >/dev/null 2>&1 || {
  printf 'ERROR: bigBedToBed command not found: %s\n' "$BIGBEDTOBED" >&2
  exit 2
}
command -v "$BEDTOOLS" >/dev/null 2>&1 || {
  printf 'ERROR: bedtools command not found: %s\n' "$BEDTOOLS" >&2
  exit 2
}

variants="$FUNC_DIR/chr12_six_variants_GRCh38.bed"
[[ -f "$variants" ]] || {
  printf 'ERROR: run the variant-inputs step first: %s\n' "$variants" >&2
  exit 2
}

mkdir -p "$FUNC_DIR"
ccre_bed="$FUNC_DIR/ENCODE_cCREs_GRCh38.bed"
all_output="$FUNC_DIR/chr12_six_variants_ENCODE_cCRE_all.tsv"
overlap_output="$FUNC_DIR/chr12_six_variants_ENCODE_cCRE_overlap.tsv"

"$BIGBEDTOBED" "$CCRE_BIGBED" "$ccre_bed"
"$BEDTOOLS" intersect -a "$variants" -b "$ccre_bed" -wao > "$all_output"
awk -F $'\t' '$(NF) > 0' "$all_output" > "$overlap_output"

printf 'ENCODE cCRE overlap rows: %s\n' "$(wc -l < "$overlap_output")"
