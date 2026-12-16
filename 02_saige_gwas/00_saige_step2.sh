#!/usr/bin/env bash
# =============================================================================
# SAIGE step 2, genome-wide, with the exact score test.
#   Step 1 is NOT run.
# Usage:
#   bash 00_saige_step2.sh 12            # one chromosome (test)
#   bash 00_saige_step2.sh all           # all 22 (run with nohup, see README)
#   MAXJOBS=6 bash 00_saige_step2.sh all # set number of parallel chromosomes
# Output: $OUT/SAIGE_STEP2/chr{N}_CATPD.txt (+ .log, .done)
# Finished chromosomes (.done present) are skipped, so it is safe to restart.
# =============================================================================
set -uo pipefail
source "$(dirname "$0")/config.sh"
STEP2_DIR="$OUT/SAIGE_STEP2"; mkdir -p "$STEP2_DIR"
MAXJOBS=${MAXJOBS:-6}
RS="$SAIGE_DIR/.pixi/envs/default/bin/Rscript"
CHRS=${1:?give a chromosome number or "all"}
[ "$CHRS" = "all" ] && CHRS=$(seq 1 22)

run_chr () {
  c=$1
  [ -f "$STEP2_DIR/chr${c}_CATPD.done" ] && { echo "chr$c already done - skipped"; return 0; }
  vcf="$IMPUTED_ROOT/chr${c}.dose.vcf.gz"
  [ -f "$vcf" ] && [ -f "$vcf.csi" ] || { echo "chr$c: missing $vcf or its .csi"; return 1; }
  rm -f "$STEP2_DIR/chr${c}_CATPD.txt" "$STEP2_DIR/chr${c}_CATPD.txt.index"
  echo "[$(date '+%F %T')] chr$c started"
  ( cd "$SAIGE_DIR" && "$RS" extdata/step2_SPAtests.R \
      --vcfFile "$vcf" --vcfFileIndex "$vcf.csi" --vcfField DS \
      --chrom "chr${c}" \
      --SAIGEOutputFile "$STEP2_DIR/chr${c}_CATPD.txt" \
      --minMAF 0 --minMAC 20 \
      --GMMATmodelFile "$SAIGE_RDA" \
      --varianceRatioFile "$SAIGE_VR" \
      --sparseGRMFile "$SAIGE_GRM" \
      --sparseGRMSampleIDFile "$SAIGE_GRM_IDS" \
      --LOCO FALSE \
      --is_Firth_beta TRUE --pCutoffforFirth 0.1 \
      --is_output_moreDetails TRUE \
      --AlleleOrder ref-first \
      --is_fast FALSE \
      --nThreads 1 ) > "$STEP2_DIR/chr${c}_CATPD.log" 2>&1
  if [ $? -eq 0 ] && [ -s "$STEP2_DIR/chr${c}_CATPD.txt" ]; then
    touch "$STEP2_DIR/chr${c}_CATPD.done"; echo "[$(date '+%F %T')] chr$c finished"
  else
    echo "[$(date '+%F %T')] chr$c FAILED - see $STEP2_DIR/chr${c}_CATPD.log"
  fi
}
export -f run_chr; export STEP2_DIR SAIGE_DIR RS IMPUTED_ROOT SAIGE_RDA SAIGE_VR SAIGE_GRM SAIGE_GRM_IDS

echo "Running chromosomes: $(echo $CHRS) with up to $MAXJOBS in parallel"
printf "%s\n" $CHRS | xargs -P "$MAXJOBS" -I{} bash -c 'run_chr {}'
echo "Done: $(ls "$STEP2_DIR"/*.done 2>/dev/null | wc -l) of 22 chromosomes complete."
echo "When all 22 are complete: bash 01_saige_merge_and_qc.sh"
