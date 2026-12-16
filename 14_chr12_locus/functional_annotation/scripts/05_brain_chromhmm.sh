#!/usr/bin/env bash
# Step 'chromhmm': lifts the six variants to hg19, checks the result against the independently
# verified hg19 coordinates, and overlaps them with the Roadmap Epigenomics 15-state ChromHMM
# segmentations of eight brain epigenomes (E067-E074). Expects 6 x 8 overlap rows.
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/project.env"

: "${HG38_TO_HG19_CHAIN:?Set HG38_TO_HG19_CHAIN}"
: "${ROADMAP_DIR:?Set ROADMAP_DIR}"

command -v "$LIFTOVER" >/dev/null 2>&1 || {
  printf 'ERROR: liftOver command not found: %s\n' "$LIFTOVER" >&2
  exit 2
}
command -v "$BEDTOOLS" >/dev/null 2>&1 || {
  printf 'ERROR: bedtools command not found: %s\n' "$BEDTOOLS" >&2
  exit 2
}
[[ -f "$HG38_TO_HG19_CHAIN" ]] || {
  printf 'ERROR: chain file does not exist: %s\n' "$HG38_TO_HG19_CHAIN" >&2
  exit 2
}
[[ -d "$ROADMAP_DIR" ]] || {
  printf 'ERROR: ROADMAP_DIR does not exist: %s\n' "$ROADMAP_DIR" >&2
  exit 2
}

grch38="$FUNC_DIR/chr12_six_variants_GRCh38.bed"
verified_hg19="$FUNC_DIR/chr12_six_variants_hg19_verified.bed"
lifted_hg19="$FUNC_DIR/chr12_six_variants_hg19_lifted.bed"
unmapped="$FUNC_DIR/chr12_six_variants_hg19_unmapped.bed"

for required in "$grch38" "$verified_hg19"; do
  [[ -f "$required" ]] || {
    printf 'ERROR: run the variant-inputs step first: %s\n' "$required" >&2
    exit 2
  }
done

"$LIFTOVER" "$grch38" "$HG38_TO_HG19_CHAIN" "$lifted_hg19" "$unmapped"
unmapped_count=$(awk 'NF && $1 !~ /^#/ {count++} END {print count+0}' "$unmapped")
if [[ "$unmapped_count" -ne 0 ]]; then
  printf 'ERROR: one or more variants failed liftOver; see %s\n' "$unmapped" >&2
  exit 1
fi

if ! diff -u \
  <(sort -k4,4 "$verified_hg19") \
  <(sort -k4,4 "$lifted_hg19") \
  > "$FUNC_DIR/chr12_six_variants_hg19_coordinate_check.diff"; then
  printf 'ERROR: fresh liftOver coordinates differ from verified coordinates; see %s\n' \
    "$FUNC_DIR/chr12_six_variants_hg19_coordinate_check.diff" >&2
  exit 1
fi

cat > "$FUNC_DIR/brain_epigenome_names.tsv" <<'EOF'
E067	Angular_gyrus
E068	Anterior_caudate
E069	Cingulate_gyrus
E070	Germinal_matrix
E071	Hippocampus
E072	Inferior_temporal_lobe
E073	Dorsolateral_prefrontal_cortex
E074	Substantia_nigra
EOF

output="$FUNC_DIR/chr12_six_variants_brain_ChromHMM_overlap.tsv"
: > "$output"
while IFS=$'\t' read -r epigenome_id tissue; do
  bed="$ROADMAP_DIR/${epigenome_id}_15_coreMarks_hg19lift_dense.bed"
  [[ -f "$bed" ]] || {
    printf 'ERROR: Roadmap state file does not exist: %s\n' "$bed" >&2
    exit 2
  }
  "$BEDTOOLS" intersect -a "$lifted_hg19" -b "$bed" -wa -wb |
    awk -v id="$epigenome_id" -v tissue="$tissue" \
      'BEGIN{OFS="\t"} {print id,tissue,$0}' >> "$output"
done < "$FUNC_DIR/brain_epigenome_names.tsv"

expected_rows=$((6 * 8))
observed_rows=$(wc -l < "$output")
if [[ "$observed_rows" -ne "$expected_rows" ]]; then
  printf 'ERROR: expected %d variant-by-epigenome rows but found %d\n' \
    "$expected_rows" "$observed_rows" >&2
  exit 1
fi

printf 'Brain ChromHMM overlap rows: %s\n' "$observed_rows"
