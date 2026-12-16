#!/usr/bin/env bash
# Step 'alphagenome': AlphaGenome variant-effect predictions (REF vs ALT) for the six variants:
# DNase and ATAC accessibility, RNA-seq expression, splice junctions and TF ChIP-seq (CTCF, EZH2),
# each in two selected tracks, using the batch scripts in scripts/alphagenome/. Then prepares the
# top-peak tables used by the integrated supplementary outputs. Requires an AlphaGenome API key.
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/project.env"

for name in \
  ALPHAGENOME_PYTHON ALPHAGENOME_API_KEY_FILE ALPHAGENOME_PIPELINE_DIR \
  ALPHAGENOME_LOCAL_SCRIPTS_DIR ALPHAGENOME_COMMON_DIR \
  ALPHAGENOME_VARIANTS ALPHAGENOME_GTF ALPHAGENOME_OUTPUT_DIR; do
  [[ -n "${!name:-}" ]] || {
    printf 'ERROR: %s must be configured\n' "$name" >&2
    exit 2
  }
done

for file in \
  "$ALPHAGENOME_PYTHON" "$ALPHAGENOME_API_KEY_FILE" \
  "$ALPHAGENOME_COMMON_DIR/ag_common.py" "$ALPHAGENOME_VARIANTS" \
  "$ALPHAGENOME_GTF"; do
  [[ -f "$file" ]] || {
    printf 'ERROR: required AlphaGenome file does not exist: %s\n' "$file" >&2
    exit 2
  }
done

dnase_script="$ALPHAGENOME_LOCAL_SCRIPTS_DIR/dnase_two_tracks_batch.py"
atac_script="$ALPHAGENOME_LOCAL_SCRIPTS_DIR/atac_two_tracks_batch.py"
rna_script="$ALPHAGENOME_PIPELINE_DIR/rnaseq_two_tracks_batch.py"
splice_script="$ALPHAGENOME_PIPELINE_DIR/junction_events_two_tracks_batch.py"
tf_script="$ALPHAGENOME_PIPELINE_DIR/chip_tf_two_tracks_batch.py"
for script in "$dnase_script" "$atac_script" "$rna_script" "$splice_script" "$tf_script"; do
  [[ -f "$script" ]] || {
    printf 'ERROR: required AlphaGenome analysis script does not exist: %s\n' "$script" >&2
    exit 2
  }
done

mkdir -p "$ALPHAGENOME_OUTPUT_DIR"/{dnase,atac,rna,splice,tf}
export PYTHONPATH="$ALPHAGENOME_COMMON_DIR${PYTHONPATH:+:$PYTHONPATH}"

"$ALPHAGENOME_PYTHON" "$dnase_script" \
  --api-key-file "$ALPHAGENOME_API_KEY_FILE" --organism human \
  --variants "$ALPHAGENOME_VARIANTS" --out-dir "$ALPHAGENOME_OUTPUT_DIR/dnase" \
  --csv-summary "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_dnase_summary.csv" \
  --csv-peaks1 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_dnase_astrocyte.csv" \
  --csv-peaks2 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_dnase_putamen.csv" \
  --window-bp 1048576 --peak-min-prom 0.05 --peak-min-sep-bp 150 \
  --peak-max-dist-kb 400

"$ALPHAGENOME_PYTHON" "$atac_script" \
  --api-key-file "$ALPHAGENOME_API_KEY_FILE" --organism human \
  --variants "$ALPHAGENOME_VARIANTS" --out-dir "$ALPHAGENOME_OUTPUT_DIR/atac" \
  --csv-summary "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_atac_summary.csv" \
  --csv-peaks1 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_atac_motorNeuron.csv" \
  --csv-peaks2 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_atac_sciaticNerve.csv" \
  --window-bp 1048576 --peak-min-prom 0.20 --peak-min-sep-bp 150 \
  --peak-max-dist-kb 400

"$ALPHAGENOME_PYTHON" "$rna_script" \
  --api-key-file "$ALPHAGENOME_API_KEY_FILE" --organism human \
  --variants "$ALPHAGENOME_VARIANTS" --out-dir "$ALPHAGENOME_OUTPUT_DIR/rna" \
  --tsv-gtex "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_rnaseq_metrics_GTEx.tsv" \
  --tsv-encode "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_rnaseq_metrics_ENCODE.tsv" \
  --tsv-events-gtex "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_rnaseq_events_GTEx.tsv" \
  --tsv-events-encode "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_rnaseq_events_ENCODE.tsv" \
  --window-bp 1048576 --effect-max-dist-kb 400 --event-min-prom 0.05 \
  --event-min-sep-bp 150 --tau-mode auto

"$ALPHAGENOME_PYTHON" "$splice_script" \
  --api-key-file "$ALPHAGENOME_API_KEY_FILE" --organism human \
  --variants "$ALPHAGENOME_VARIANTS" --gtf "$ALPHAGENOME_GTF" \
  --out-dir "$ALPHAGENOME_OUTPUT_DIR/splice" \
  --tsv-perjunc-sj1 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_perjunc_SN.tsv" \
  --tsv-perjunc-sj2 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_perjunc_Putamen.tsv" \
  --tsv-summary-sj1 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_sum_SN.tsv" \
  --tsv-summary-sj2 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_sum_Putamen.tsv" \
  --window-bp 1048576 --kernel-bp 50 --expr-thresh 0 \
  --region-kb 400 --psi-switch-thresh 0.05

"$ALPHAGENOME_PYTHON" "$tf_script" \
  --api-key-file "$ALPHAGENOME_API_KEY_FILE" --organism human \
  --variants "$ALPHAGENOME_VARIANTS" --out-dir "$ALPHAGENOME_OUTPUT_DIR/tf" \
  --csv-summary "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_chip_summary.csv" \
  --csv-peaks1 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_chip_peaks_CTCF.csv" \
  --csv-peaks2 "$ALPHAGENOME_OUTPUT_DIR/CHR12_PD_chip_peaks_EZH2.csv" \
  --window-bp 1048576 --peaks --peak-min-prom 0.05 \
  --peak-min-sep-bp 150 --peak-max-dist-kb 400 --local-kb 1

python3 "$PACKAGE_ROOT/scripts/alphagenome/prepare_integration_inputs.py" \
  --output-dir "$ALPHAGENOME_OUTPUT_DIR"

printf 'AlphaGenome component completed: %s\n' "$ALPHAGENOME_OUTPUT_DIR"
