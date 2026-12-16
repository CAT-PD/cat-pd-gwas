#!/usr/bin/env bash
# Driver for the chromosome 12 functional-annotation workflow. Each step is run by name
# (./run_pipeline.sh STEP ...; see usage below for the list and order). Input paths are read
# from config/project.env; outputs are written under OUTPUT_ROOT.
set -euo pipefail

PACKAGE_ROOT="$(cd "$(dirname "$0")" && pwd)"
export PACKAGE_ROOT
source "$PACKAGE_ROOT/config/project.env"

usage() {
  cat <<'EOF'
Usage:
  ./run_pipeline.sh STEP [STEP ...]

Automated steps:
  prepare-saige-inputs variant-inputs ld          regional-plots  qtl-summary
  correct-qtl-alleles  coloc
  qtl-publication encode-ccre     chromhmm     gnomad
  alphagenome     psychencode     abc          publication-outputs
  verify

Reusable alternatives:
  coloc-generic   abc-generic

Special target:
  all-automated   Run every automated analysis in the order above.

The NeuN+ Hi-C assessment is deliberately excluded because it is a manual
browser review. Generate a blank review form with:
  python scripts/10_make_hic_manual_review_template.py --output REVIEW.tsv

Configure input paths in config/project.env or override them with environment
variables. Missing required inputs cause the relevant step to fail.
EOF
}

require_file() {
  local value="$1"
  local label="$2"
  if [[ -z "$value" || ! -f "$value" ]]; then
    printf 'ERROR: %s is not configured or does not exist: %s\n' "$label" "$value" >&2
    exit 2
  fi
}

require_dir() {
  local value="$1"
  local label="$2"
  if [[ -z "$value" || ! -d "$value" ]]; then
    printf 'ERROR: %s is not configured or does not exist: %s\n' "$label" "$value" >&2
    exit 2
  fi
}

run_variant_inputs() {
  bash "$PACKAGE_ROOT/scripts/01_make_variant_inputs.sh"
}

run_prepare_saige_inputs() {
  require_file "$SAIGE_GWASCAT_SUMSTATS" "SAIGE_GWASCAT_SUMSTATS"
  mkdir -p "$SUMSTATS_EXTRACT_DIR" "$QTL_DIR"
  # Stage 00 writes the unfiltered regional extract. The coloc input is then
  # passed through the allele-pair key exclusion below, because
  # run_chr12_coloc_exact.R keys on CHR:POS:pmin(EA,OA):pmax(EA,OA) and cannot
  # distinguish an insertion from the reciprocal deletion at one position.
  python3 "$PACKAGE_ROOT/scripts/00_prepare_saige_inputs.py" \
    --sumstats "$SAIGE_GWASCAT_SUMSTATS" \
    --regional-output "$SAIGE_REGIONAL_SUMSTATS" \
    --coloc-output "$QTL_DIR/chr12_GWAS_for_QTL.prefilter.tsv" \
    --report "$OUTPUT_ROOT/saige_chr12_input_report.txt" \
    --start "$QTL_REGION_START" \
    --end "$QTL_REGION_END"

  python3 "$PACKAGE_ROOT/scripts/00b_filter_nonunique_gwas_keys.py" \
    "$QTL_DIR/chr12_GWAS_for_QTL.prefilter.tsv" \
    "$QTL_DIR/chr12_GWAS_for_QTL.tsv" \
    "$QTL_DIR/chr12_GWAS_for_QTL_key_exclusion_report.txt"
}

run_correct_qtl_master_alleles() {
  require_file "$SAIGE_GWASCAT_SUMSTATS" "SAIGE_GWASCAT_SUMSTATS"
  require_file "$QTL_DIR/Master_chr12_QTL_summary.tsv" \
    "regional QTL master table"
  # Aligns GWAS_EA/GWAS_OA in the QTL master table to the SAIGE export.
  # Numeric fields are verified and never modified; the script exits without
  # writing if any differ.
  python3 "$PACKAGE_ROOT/scripts/02b_rebuild_qtl_master_gwas_alleles.py" \
    "$QTL_DIR/Master_chr12_QTL_summary.tsv" \
    "$SAIGE_GWASCAT_SUMSTATS" \
    "$QTL_DIR/Master_chr12_QTL_summary.aligned.tsv" \
    "$QTL_DIR/Master_chr12_QTL_gwas_allele_alignment_report.txt"
  mv "$QTL_DIR/Master_chr12_QTL_summary.aligned.tsv" \
    "$QTL_DIR/Master_chr12_QTL_summary.tsv"
}

run_ld() {
  bash "$PACKAGE_ROOT/scripts/regional_plots/make_CATPD_LD_for_plot.sh"
}

run_qtl_summary() {
  require_file "$QTL_MANIFEST" "QTL_MANIFEST"
  python3 "$PACKAGE_ROOT/scripts/02_regional_qtl_summary.py" \
    --manifest "$QTL_MANIFEST" \
    --output "$QTL_DIR/Master_chr12_QTL_summary.tsv" \
    --chrom "$LOCUS_CHROM" \
    --start "$QTL_REGION_START" \
    --end "$QTL_REGION_END" \
    --assembly "$QTL_ASSEMBLY"
}

run_coloc_generic() {
  require_file "$COLOC_MANIFEST" "COLOC_MANIFEST"
  mkdir -p "$QTL_DIR/coloc_results"
  while IFS=$'\t' read -r analysis gwas qtl out_name g_snp g_beta g_varbeta g_maf q_snp q_beta q_varbeta q_maf gwas_n qtl_n case_fraction; do
    [[ "$analysis" == "analysis" || -z "$analysis" ]] && continue
    require_file "$gwas" "GWAS input for $analysis"
    require_file "$qtl" "QTL input for $analysis"
    args=(
      --gwas "$gwas" --qtl "$qtl"
      --out-prefix "$QTL_DIR/coloc_results/$out_name"
      --analysis "$analysis"
      --g-snp "$g_snp" --g-beta "$g_beta" --g-varbeta "$g_varbeta" --g-maf "$g_maf"
      --q-snp "$q_snp" --q-beta "$q_beta" --q-varbeta "$q_varbeta" --q-maf "$q_maf"
    )
    [[ -n "${gwas_n:-}" ]] && args+=(--gwas-n "$gwas_n")
    [[ -n "${qtl_n:-}" ]] && args+=(--qtl-n "$qtl_n")
    [[ -n "${case_fraction:-}" ]] && args+=(--gwas-case-fraction "$case_fraction")
    Rscript "$PACKAGE_ROOT/scripts/03_coloc_generic.R" "${args[@]}"
  done < "$COLOC_MANIFEST"

  python3 "$PACKAGE_ROOT/scripts/03_combine_coloc_summaries.py" \
    --input-dir "$QTL_DIR/coloc_results" \
    --output "$QTL_DIR/coloc_results/chr12_coloc_summary.tsv"
}

run_coloc() {
  require_file "$QTL_DIR/chr12_GWAS_for_QTL.tsv" "exact coloc GWAS input"
  require_file "$QTL_DIR/GTEx_v8/results/GTEx_brain_chr12_eQTL_labelled.tsv" \
    "exact coloc GTEx input"
  require_file \
    "$QTL_DIR/eQTL_Catalogue/brain_sQTL/regional/BrainSeq_brain_QTD000055.chr12.tsv" \
    "exact coloc BrainSeq input"
  require_file \
    "$QTL_DIR/eQTL_Catalogue/brain_sQTL/regional/CommonMind_DLPFC_naive_QTD000079.chr12.tsv" \
    "exact coloc CommonMind input"
  QTL_DIR="$QTL_DIR" Rscript \
    "$PACKAGE_ROOT/scripts/qtl_publication/run_chr12_coloc_exact.R"
}

run_regional_plots() {
  mkdir -p "$REGIONAL_PLOT_DIR"
  SUMSTATS_EXTRACT_DIR="$SUMSTATS_EXTRACT_DIR" \
    REGIONAL_PLOT_DIR="$REGIONAL_PLOT_DIR" \
    Rscript "$PACKAGE_ROOT/scripts/regional_plots/plot_chr12_methods.R"
  SUMSTATS_EXTRACT_DIR="$SUMSTATS_EXTRACT_DIR" \
    REGIONAL_PLOT_DIR="$REGIONAL_PLOT_DIR" \
    Rscript "$PACKAGE_ROOT/scripts/regional_plots/plot_chr12_left_focus.R"
  SAIGE_REGIONAL_SUMSTATS="$SAIGE_REGIONAL_SUMSTATS" \
    LD_PLOT_INPUT="$LD_PLOT_INPUT" \
    REGIONAL_PLOT_DIR="$REGIONAL_PLOT_DIR" \
    Rscript \
      "$PACKAGE_ROOT/scripts/regional_plots/plot_SAIGE_chr12_CATPD_LD_locuszoom.R"
}

run_qtl_publication() {
  require_file "$QTL_DIR/Master_chr12_QTL_summary.tsv" \
    "regional QTL master table"
  require_file "$QTL_DIR/coloc_results/chr12_coloc_summary.tsv" \
    "exact coloc summary"
  QTL_DIR="$QTL_DIR" python3 \
    "$PACKAGE_ROOT/scripts/qtl_publication/plot_chr12_GWAS_QTL.py"
  QTL_DIR="$QTL_DIR" python3 \
    "$PACKAGE_ROOT/scripts/qtl_publication/make_supplementary_figure.py"
  QTL_DIR="$QTL_DIR" python3 \
    "$PACKAGE_ROOT/scripts/qtl_publication/make_supplementary_table.py"
  QTL_DIR="$QTL_DIR" python3 \
    "$PACKAGE_ROOT/scripts/qtl_publication/polish_supplementary_workbook.py"
}

run_encode_ccre() {
  require_file "$CCRE_BIGBED" "CCRE_BIGBED"
  bash "$PACKAGE_ROOT/scripts/04_encode_ccre_overlap.sh"
}

run_chromhmm() {
  require_file "$HG38_TO_HG19_CHAIN" "HG38_TO_HG19_CHAIN"
  require_dir "$ROADMAP_DIR" "ROADMAP_DIR"
  bash "$PACKAGE_ROOT/scripts/05_brain_chromhmm.sh"
  python3 "$PACKAGE_ROOT/scripts/06_summarise_chromhmm.py" \
    --input "$FUNC_DIR/chr12_six_variants_brain_ChromHMM_overlap.tsv" \
    --out-long "$FUNC_DIR/chr12_six_variants_brain_ChromHMM_summary_long.tsv" \
    --out-wide "$FUNC_DIR/chr12_six_variants_brain_ChromHMM_summary_wide.tsv"
}

run_alphagenome() {
  require_file "$ALPHAGENOME_API_KEY_FILE" "ALPHAGENOME_API_KEY_FILE"
  require_file "$ALPHAGENOME_VARIANTS" "ALPHAGENOME_VARIANTS"
  require_file "$ALPHAGENOME_GTF" "ALPHAGENOME_GTF"
  require_file "$ALPHAGENOME_COMMON_DIR/ag_common.py" \
    "AlphaGenome shared helper ag_common.py"
  require_dir "$ALPHAGENOME_PIPELINE_DIR" "ALPHAGENOME_PIPELINE_DIR"
  require_dir "$ALPHAGENOME_LOCAL_SCRIPTS_DIR" "ALPHAGENOME_LOCAL_SCRIPTS_DIR"
  bash "$PACKAGE_ROOT/scripts/07_run_alphagenome.sh"
}

run_gnomad() {
  FUNC_DIR="$FUNC_DIR" python3 \
    "$PACKAGE_ROOT/scripts/functional_publication/get_gnomad_chr12_af.py"
}

run_psychencode() {
  require_file "$PSYCHENCODE_CIS_EQTL" "PSYCHENCODE_CIS_EQTL"
  require_file "$PSYCHENCODE_ISOQTL" "PSYCHENCODE_ISOQTL"
  python3 "$PACKAGE_ROOT/scripts/08_psychencode_lookup.py" \
    --variants-bed "$FUNC_DIR/chr12_six_variants_hg19_verified.bed" \
    --cis-eqtl "$PSYCHENCODE_CIS_EQTL" \
    --isoqtl "$PSYCHENCODE_ISOQTL" \
    --out-dir "$CHROM_DIR/results"
}

run_abc() {
  require_file "$ABC_PREDICTIONS" "ABC_PREDICTIONS"
  CHROM_DIR="$CHROM_DIR" ABC_PREDICTIONS="$ABC_PREDICTIONS" python3 \
    "$PACKAGE_ROOT/scripts/functional_publication/extract_chr12_ABC_links_detailed.py"
}

run_abc_generic() {
  require_file "$ABC_PREDICTIONS" "ABC_PREDICTIONS"
  python3 "$PACKAGE_ROOT/scripts/09_extract_abc_links.py" \
    --abc "$ABC_PREDICTIONS" \
    --variants-bed "$FUNC_DIR/chr12_six_variants_hg19_verified.bed" \
    --interval-bed "$CHROM_DIR/inputs/chr12_highLD_interval_hg19.bed" \
    --out-dir "$CHROM_DIR/results/ABC"
}

run_publication_outputs() {
  ALPHAGENOME_OUTPUT_DIR="$ALPHAGENOME_OUTPUT_DIR" \
    FUNC_DIR="$FUNC_DIR" QTL_DIR="$QTL_DIR" \
    FINAL_PUBLICATION_DIR="$FINAL_PUBLICATION_DIR" \
    python3 \
      "$PACKAGE_ROOT/scripts/functional_publication/make_chr12_integrated_supplementary_outputs.py"
  FINAL_PUBLICATION_DIR="$FINAL_PUBLICATION_DIR" \
    python3 \
      "$PACKAGE_ROOT/scripts/functional_publication/add_alphagenome_summary_to_table.py"
}

run_verify() {
  args=(
    --root "$OUTPUT_ROOT"
    --code-root "$PACKAGE_ROOT"
    --out-dir "$AUDIT_DIR"
    --coloc-strong-threshold "$COLOC_PP_H4_STRONG_THRESHOLD"
  )
  [[ -n "$ALPHAGENOME_PUBLICATION_DIR" ]] && args+=(--alphagenome-publication-dir "$ALPHAGENOME_PUBLICATION_DIR")
  [[ -n "$VERIFY_EXPECT" ]] && args+=(--expect "$VERIFY_EXPECT")
  [[ "$VERIFY_STRICT" == "1" ]] && args+=(--strict)
  python3 "$PACKAGE_ROOT/scripts/11_verify_outputs.py" "${args[@]}"
}

if [[ "$#" -eq 0 ]]; then
  usage
  exit 2
fi

steps=("$@")
if [[ "$1" == "all-automated" ]]; then
  steps=(
    prepare-saige-inputs variant-inputs ld regional-plots qtl-summary
    correct-qtl-alleles coloc qtl-publication
    encode-ccre chromhmm gnomad alphagenome psychencode abc
    publication-outputs verify
  )
fi

for step in "${steps[@]}"; do
  case "$step" in
    prepare-saige-inputs) run_prepare_saige_inputs ;;
    correct-qtl-alleles) run_correct_qtl_master_alleles ;;
    variant-inputs) run_variant_inputs ;;
    ld) run_ld ;;
    regional-plots) run_regional_plots ;;
    qtl-summary) run_qtl_summary ;;
    coloc) run_coloc ;;
    coloc-generic) run_coloc_generic ;;
    qtl-publication) run_qtl_publication ;;
    encode-ccre) run_encode_ccre ;;
    chromhmm) run_chromhmm ;;
    gnomad) run_gnomad ;;
    alphagenome) run_alphagenome ;;
    psychencode) run_psychencode ;;
    abc) run_abc ;;
    abc-generic) run_abc_generic ;;
    publication-outputs) run_publication_outputs ;;
    verify) run_verify ;;
    -h|--help|help) usage ;;
    *)
      printf 'ERROR: unknown step: %s\n' "$step" >&2
      usage >&2
      exit 2
      ;;
  esac
done
