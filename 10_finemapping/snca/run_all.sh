#!/usr/bin/env bash

# Reproduce $LOCUS_TITLE fine-mapping QC attempts.
# Posterior fine-mapping (step 9) runs only if the numerical QC thresholds pass (decision REVIEW).

set -euo pipefail

SCRIPT_DIR=$(
  cd "$(dirname "${BASH_SOURCE[0]}")" &&
    pwd
)

CONFIG_FILE=${1:-"$SCRIPT_DIR/config.private.sh"}

if [[ ! -r "$CONFIG_FILE" ]]; then
  echo "ERROR: configuration file is unreadable: $CONFIG_FILE" >&2
  echo "Copy config.example.sh to a private path and edit it." >&2
  exit 1
fi

# shellcheck disable=SC1090
source "$CONFIG_FILE"

require_variable() {
  local name=$1
  if [[ -z ${!name:-} ]]; then
    echo "ERROR: required configuration variable is empty: $name" >&2
    exit 1
  fi
}

for name in \
  SUMSTATS \
  DOSAGE_VCF \
  SAIGE_NULL_MODEL \
  OUTPUT_DIR \
  PYTHON_BIN \
  RSCRIPT_BIN \
  BCFTOOLS_BIN \
  VCF_CONTIG \
  REGION_START \
  REGION_END \
  EXPECTED_VARIANTS \
  EXPECTED_N \
  LEAD_RS_ID \
  MAX_ESTIMATE_S_RSS \
  MAX_ABS_LEAD_Z_STD_DIFF
do
  require_variable "$name"
done

for file in "$SUMSTATS" "$DOSAGE_VCF" "$SAIGE_NULL_MODEL"; do
  if [[ ! -r "$file" ]]; then
    echo "ERROR: required input is unreadable: $file" >&2
    exit 1
  fi
done

for executable in "$PYTHON_BIN" "$RSCRIPT_BIN" "$BCFTOOLS_BIN"; do
  if ! command -v "$executable" >/dev/null 2>&1; then
    echo "ERROR: executable is unavailable: $executable" >&2
    exit 1
  fi
done

export LOCUS_LABEL="${LOCUS_LABEL:-chr12}"
export LOCUS_TITLE="${LOCUS_TITLE:-Chromosome 12}"
export BETA_ALLELE_COLUMN="${BETA_ALLELE_COLUMN:-other_allele}"
echo "Beta allele column: $BETA_ALLELE_COLUMN"

PRIVATE_DIR="$OUTPUT_DIR/private"
PUBLIC_DIR="$OUTPUT_DIR/public"
LOG_DIR="$OUTPUT_DIR/logs"
REFERENCE_DIR="$PUBLIC_DIR/reference_panel"

mkdir -p \
  "$PRIVATE_DIR" \
  "$PUBLIC_DIR" \
  "$LOG_DIR"

TARGET_IDS="$PUBLIC_DIR/${LOCUS_LABEL}_target_variant_ids.txt"
TARGET_REGIONS="$PUBLIC_DIR/${LOCUS_LABEL}_target_regions.tsv"
TARGET_RECORDS="$PUBLIC_DIR/${LOCUS_LABEL}_target_records.tsv"

echo "[1/9] Validate and order regional summary statistics"
"$PYTHON_BIN" \
  "$SCRIPT_DIR/scripts/00_prepare_targets.py" \
  --sumstats "$SUMSTATS" \
  --outdir "$PUBLIC_DIR" \
  --vcf-contig "$VCF_CONTIG" \
  --start "$REGION_START" \
  --end "$REGION_END" \
  --expected-variants "$EXPECTED_VARIANTS" \
  --expected-n "$EXPECTED_N" \
  --lead-rs-id "$LEAD_RS_ID" \
  2>&1 | tee "$LOG_DIR/00_prepare_targets.log"

echo "[2/9] Recover the exact SAIGE sample set"
VCF_ALL_SAMPLES="$PRIVATE_DIR/${LOCUS_LABEL}_vcf_all_samples.txt"
EXACT_SAMPLES="$PRIVATE_DIR/${LOCUS_LABEL}_saige_exact_samples.txt"
EXCLUDED_SAMPLES="$PRIVATE_DIR/${LOCUS_LABEL}_vcf_samples_excluded_by_saige.txt"

"$BCFTOOLS_BIN" query \
  -l "$DOSAGE_VCF" \
  > "$VCF_ALL_SAMPLES"

"$RSCRIPT_BIN" \
  "$SCRIPT_DIR/scripts/01_extract_saige_samples.R" \
  "$SAIGE_NULL_MODEL" \
  "$VCF_ALL_SAMPLES" \
  "$EXACT_SAMPLES" \
  "$EXCLUDED_SAMPLES" \
  "$PUBLIC_DIR/${LOCUS_LABEL}_saige_sample_extraction_report.txt" \
  "$EXPECTED_N" \
  2>&1 | tee "$LOG_DIR/01_extract_saige_samples.log"

echo "[3/9] Query exact-sample dosages"
QUERY_SAMPLE_ORDER="$PRIVATE_DIR/${LOCUS_LABEL}_bcftools_sample_order.txt"
RAW_DOSAGES="$PRIVATE_DIR/${LOCUS_LABEL}_position_overlapping_dosages.tsv"
FILTERED_DOSAGES="$PRIVATE_DIR/${LOCUS_LABEL}_exact_ordered_dosages.tsv"

"$BCFTOOLS_BIN" query \
  -S "$EXACT_SAMPLES" \
  -l "$DOSAGE_VCF" \
  > "$QUERY_SAMPLE_ORDER"

"$BCFTOOLS_BIN" query \
  -S "$EXACT_SAMPLES" \
  -R "$TARGET_REGIONS" \
  -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%DS]\n' \
  "$DOSAGE_VCF" \
  > "$RAW_DOSAGES"

echo "[4/9] Retain one exact CHROM:POS:REF:ALT record per target"
"$PYTHON_BIN" \
  "$SCRIPT_DIR/scripts/02_filter_exact_dosage_records.py" \
  --targets "$TARGET_RECORDS" \
  --input "$RAW_DOSAGES" \
  --output "$FILTERED_DOSAGES" \
  --report "$PUBLIC_DIR/${LOCUS_LABEL}_exact_record_filter_report.txt" \
  --expected-variants "$EXPECTED_VARIANTS" \
  --expected-samples "$EXPECTED_N" \
  2>&1 | tee "$LOG_DIR/02_filter_exact_dosage_records.log"

echo "[5/9] Build exact-sample raw and covariate-residualised LD"
"$RSCRIPT_BIN" \
  "$SCRIPT_DIR/scripts/03_build_exact_and_residualised_ld.R" \
  "$SAIGE_NULL_MODEL" \
  "$SUMSTATS" \
  "$FILTERED_DOSAGES" \
  "$QUERY_SAMPLE_ORDER" \
  "$PUBLIC_DIR" \
  "$EXPECTED_N" \
  "$LEAD_RS_ID" \
  2>&1 | tee "$LOG_DIR/03_build_exact_and_residualised_ld.log"

REFERENCE_METRICS=()

if [[ -n ${REFERENCE_PLINK_PREFIX:-} ]]; then
  echo "[6/9] Build and audit WGS reference-panel LD"

  if [[ -z ${PLINK19_BIN:-} ]] ||
      ! command -v "$PLINK19_BIN" >/dev/null 2>&1; then
    echo "ERROR: PLINK19_BIN is required for the reference-panel audit" >&2
    exit 1
  fi

  for extension in bed bim fam; do
    reference_file="${REFERENCE_PLINK_PREFIX}.${extension}"
    if [[ ! -r "$reference_file" ]]; then
      echo "ERROR: reference-panel file is unreadable: $reference_file" >&2
      exit 1
    fi
  done

  mkdir -p "$REFERENCE_DIR"
  REFERENCE_EXTRACT="$PRIVATE_DIR/${LOCUS_LABEL}_reference_extract_ids.txt"
  REFERENCE_ORDER="$REFERENCE_DIR/${LOCUS_LABEL}_reference_ld.variant_order.txt"
  REFERENCE_ALLELES="$REFERENCE_DIR/${LOCUS_LABEL}_reference_ld.alleles.tsv"
  REFERENCE_OUT="$REFERENCE_DIR/${LOCUS_LABEL}_reference_ld"

  "$PYTHON_BIN" \
    "$SCRIPT_DIR/scripts/04_build_reference_order.py" \
    --bim "${REFERENCE_PLINK_PREFIX}.bim" \
    --targets "$TARGET_IDS" \
    --extract-output "$REFERENCE_EXTRACT" \
    --order-output "$REFERENCE_ORDER" \
    --allele-output "$REFERENCE_ALLELES" \
    --expected-variants "$EXPECTED_VARIANTS" \
    2>&1 | tee "$LOG_DIR/04_build_reference_order.log"

  "$PLINK19_BIN" \
    --bfile "$REFERENCE_PLINK_PREFIX" \
    --extract "$REFERENCE_EXTRACT" \
    --keep-allele-order \
    --r square \
    --out "$REFERENCE_OUT" \
    2>&1 | tee "$LOG_DIR/04_plink_reference_ld.log"

  "$RSCRIPT_BIN" \
    "$SCRIPT_DIR/scripts/05_audit_reference_ld.R" \
    "$SUMSTATS" \
    "${REFERENCE_OUT}.ld" \
    "$REFERENCE_ORDER" \
    "$REFERENCE_ALLELES" \
    "${REFERENCE_PLINK_PREFIX}.fam" \
    "$REFERENCE_DIR" \
    "$EXPECTED_N" \
    "$LEAD_RS_ID" \
    2>&1 | tee "$LOG_DIR/05_audit_reference_ld.log"

  REFERENCE_METRICS=(
    --reference-metrics
    "$REFERENCE_DIR/${LOCUS_LABEL}_reference_ld_metrics.tsv"
  )
else
  echo "[6/9] Reference-panel audit skipped by configuration"
fi

echo "[7/9] Apply the recorded manuscript QC decision rule"
"$PYTHON_BIN" \
  "$SCRIPT_DIR/scripts/06_make_decision.py" \
  --exact-metrics "$PUBLIC_DIR/${LOCUS_LABEL}_exact_sample_ld_metrics.tsv" \
  "${REFERENCE_METRICS[@]}" \
  --output "$PUBLIC_DIR/${LOCUS_LABEL}_finemapping_qc_decision.txt" \
  --summary-output "$PUBLIC_DIR/${LOCUS_LABEL}_finemapping_qc_summary.tsv" \
  --max-s "$MAX_ESTIMATE_S_RSS" \
  --max-lead-z-diff "$MAX_ABS_LEAD_Z_STD_DIFF" \
  2>&1 | tee "$LOG_DIR/06_make_decision.log"

echo "[8/9] Record software and input provenance"
{
  echo "$LOCUS_TITLE fine-mapping QC run provenance"
  echo "Run time: $(date -Is)"
  echo "Source directory: $SCRIPT_DIR"
  echo "Output directory: $OUTPUT_DIR"
  echo
  echo "Input metadata"
  stat -c '%n | bytes=%s | modified=%y' \
    "$SUMSTATS" \
    "$DOSAGE_VCF" \
    "$SAIGE_NULL_MODEL"
  if [[ -n ${REFERENCE_PLINK_PREFIX:-} ]]; then
    stat -c '%n | bytes=%s | modified=%y' \
      "${REFERENCE_PLINK_PREFIX}.bed" \
      "${REFERENCE_PLINK_PREFIX}.bim" \
      "${REFERENCE_PLINK_PREFIX}.fam"
  fi
  echo
  echo "Input checksums for non-genotype tabular inputs"
  sha256sum "$SUMSTATS"
  echo
  echo "Software"
  "$PYTHON_BIN" --version
  "$RSCRIPT_BIN" --version
  "$BCFTOOLS_BIN" --version | head -n 1
  if [[ -n ${REFERENCE_PLINK_PREFIX:-} ]]; then
    "$PLINK19_BIN" --version
  fi
} > "$PUBLIC_DIR/${LOCUS_LABEL}_run_provenance.txt" 2>&1

(
  cd "$PUBLIC_DIR"
  find . -type f \
    ! -name 'MANIFEST.sha256' \
    -print0 |
    sort -z |
    xargs -0 sha256sum \
      > MANIFEST.sha256
)

echo
echo "Completed $LOCUS_TITLE fine-mapping QC reproduction."
echo "Primary decision:"
cat "$PUBLIC_DIR/${LOCUS_LABEL}_finemapping_qc_decision.txt"
echo
echo "Public aggregate outputs: $PUBLIC_DIR"
echo "PRIVATE controlled intermediates: $PRIVATE_DIR"
echo "Do not upload the private directory."

echo "[9/9] Posterior fine-mapping (SuSiE-RSS), only if QC passed"
if grep -q "^REVIEW" "$PUBLIC_DIR/${LOCUS_LABEL}_finemapping_qc_decision.txt" || [[ "${FORCE_SUSIE:-0}" == "1" ]]; then
  "$RSCRIPT_BIN" \
    "$SCRIPT_DIR/scripts/07_run_susie.R" \
    "$PUBLIC_DIR" \
    "$EXPECTED_N" \
    "$LEAD_RS_ID" \
    "${SUSIE_L:-10}" \
    "${SUSIE_COVERAGE:-0.95}" \
    "${SUSIE_MIN_ABS_CORR:-0.5}" \
    "$(grep -m1 -E '^(REVIEW|STOP)' "$PUBLIC_DIR/${LOCUS_LABEL}_finemapping_qc_decision.txt" | cut -d: -f1)" \
    2>&1 | tee "$LOG_DIR/07_run_susie.log"
else
  echo "QC decision is STOP: SuSiE not run (set FORCE_SUSIE=1 for diagnostics only)."
fi
