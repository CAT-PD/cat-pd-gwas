#!/usr/bin/env bash
# =============================================================================
# TRACTOR-Mix CONDITIONAL on local ancestry (primary analysis), chunked for speed.
#   Model: TractorMix.score_cond with the null model from 00_fit_null_model.R
#   (Model_Null.rds) and AC_threshold = 20. Ancestry-specific dosages are tested
#   jointly and per ancestry, adjusted for local-ancestry haplotype counts.
#   Each chromosome is split into chunks of CHUNK variants that run in parallel.
#   Ancestries (G-nomix codes): 0=AFR 1=EAS 2=NAT 3=AJ 4=EUR 5=SAS. AFR and NAT
#   (<2% of haplotypes) are not modelled by default (ANCS="1 3 4 5"); they are too
#   rare and make the local-ancestry covariates unstable. Haplotype counts are
#   included for all modelled ancestries except the last in ANCS (SAS = reference).
# Usage:
#   bash 01_tractormix_conditional.sh 12                      # one chromosome
#   MAXJOBS=40 nohup bash 01_tractormix_conditional.sh all > logs/01_tractormix_conditional.log 2>&1 &
#   Re-running the same command resumes: finished chunks and chromosomes are skipped.
# Options (environment): CHUNK=10000  MAXJOBS=40  SPLITJOBS=6  ANCS="1 3 4 5"
# Output: $OUT/TRACTORMIX_conditional/tractormix_cond_chr{N}.tsv (+ .done)
#         Temporary chunk files are deleted after each chromosome is merged.
#         Read by 03_qc.R cond and 04_summary_statistics.R cond.
# =============================================================================
set -u
source "$(dirname "$0")/config.sh"
D="$OUT/TRACTORMIX_conditional"; T="$D/chunks"; TRACT_DIR=${TRACT_DIR:-/path/to/cohort_data/CATPD_GWAS/ANALYSIS/TRACTS}; mkdir -p "$D" "$T"
CHUNK=${CHUNK:-10000}; MAXJOBS=${MAXJOBS:-40}; SPLITJOBS=${SPLITJOBS:-6}
ANCS=${ANCS:-"1 3 4 5"}
LAS=$(echo $ANCS | awk '{for(i=1;i<NF;i++) printf "%s ", $i}')       # all but last
TR=${TRACTOR_RSCRIPT:-/path/to/cohort_data/miniconda3/envs/tractormix/bin/Rscript}
NULL_RDS="$D/Model_Null.rds"; SAFE_R="$(cd "$(dirname "$0")" && pwd)/helper_safe_chunk.R"; df -h /data | tail -1; [ -s "$NULL_RDS" ] || { echo "null model missing: $NULL_RDS"; exit 1; }
COND_R="$(dirname "$TRACTORMIX_SCORE_R")/TractorMix.score_cond.R"
CHRS=${1:?give a chromosome number or "all"}; [ "$CHRS" = "all" ] && CHRS=$(seq 1 22)
echo "ancestries modelled (geno): $ANCS | hapcount covariates: $LAS | chunk size: $CHUNK"
echo "AFR and NAT not modelled (<2% of haplotypes). anc names: 0=AFR 1=EAS 2=NAT 3=AJ 4=EUR 5=SAS" > "$D/ANCESTRIES_USED.txt"; echo "geno: $ANCS  la: $LAS" >> "$D/ANCESTRIES_USED.txt"

## ---- 1. split one file into chunks (header repeated in every chunk) ----------
split_file () {   # $1 = chr, $2 = anc, $3 = dosage|hapcount
  c=$1; k=$2; t=$3; in="$TRACT_DIR/chr${c}.filtered.anc${k}.${t}.txt.gz"
  [ -f "$T/chr${c}.anc${k}.${t}.split.done" ] && return 0
  [ -f "$in" ] || { echo "missing $in"; return 1; }
  zcat "$in" | awk -v n="$CHUNK" -v pre="$T/chr${c}.anc${k}.${t}" '
    BEGIN{p=-1} NR==1{h=$0; next}
    { ch=int((NR-2)/n); if (ch!=p) { if (cmd) close(cmd); cmd=sprintf("gzip -1 > %s.part%04d.txt.gz", pre, ch); print h | cmd; p=ch } print | cmd }
    END{ if (cmd) close(cmd) }' && touch "$T/chr${c}.anc${k}.${t}.split.done"
}
## ---- 2. run TractorMix on one chunk ------------------------------------------
run_chunk () {    # $1 = chr, $2 = part (0000)
  c=$1; p=$2; o="$T/out_chr${c}.part${p}.tsv"
  [ -f "$o.done" ] && return 0
  geno=""; la=""
  for k in $ANCS; do geno="$geno\"$T/chr${c}.anc${k}.dosage.part${p}.txt.gz\","; done
  for k in $LAS;  do la="$la\"$T/chr${c}.anc${k}.hapcount.part${p}.txt.gz\","; done
  cat > "$T/run_chr${c}.part${p}.R" <<RS
suppressPackageStartupMessages({library(GMMAT); library(Matrix); library(data.table)
  library(doParallel); library(foreach); library(dplyr); library(abind)})
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
Model_Null <- readRDS("$NULL_RDS"); source("$COND_R")
TractorMix.score_cond(obj = Model_Null, infiles_geno = c(${geno%,}), infiles_la = c(${la%,}),
                      AC_threshold = 20, outfiles = "$o", n_core = 1)
RS
  rm -f "$o"
  R_PARALLEL_PORT=$((20000 + 10#$c * 200 + 10#$p)) "$TR" "$T/run_chr${c}.part${p}.R" > "$T/run_chr${c}.part${p}.log" 2>&1 && [ -s "$o" ] \
    && touch "$o.done" || { echo "chr$c part $p: direct run failed, processing with the variant-isolation helper"; "$TR" "$SAFE_R" "$T/run_chr${c}.part${p}.R" 250 > "$T/run_chr${c}.part${p}.safe.log" 2>&1; tail -1 "$T/run_chr${c}.part${p}.safe.log"; [ -f "$o.done" ] || echo "chr$c part $p FAILED - see $T/run_chr${c}.part${p}.safe.log"; }
}
export -f split_file run_chunk; export T TRACT_DIR CHUNK ANCS LAS TR NULL_RDS COND_R SAFE_R

for c in $CHRS; do
  [ -f "$D/tractormix_cond_chr${c}.done" ] && { echo "chr$c already done"; continue; }
  echo "[$(date '+%F %T')] chr$c: splitting"
  { for k in $ANCS; do echo "$c $k dosage"; done; for k in $LAS; do echo "$c $k hapcount"; done; } \
    | xargs -P "$SPLITJOBS" -L1 bash -c 'split_file $0 $1 $2'
  nparts=$(ls "$T"/chr${c}.anc$(echo $ANCS | cut -d" " -f1).dosage.part*.txt.gz 2>/dev/null | wc -l)
  for k in $ANCS; do n=$(ls "$T"/chr${c}.anc${k}.dosage.part*.txt.gz | wc -l); [ "$n" -eq "$nparts" ] || { echo "chr$c: chunk count mismatch"; exit 1; }; done
  echo "[$(date '+%F %T')] chr$c: $nparts chunks queued"
  echo "$c" >> "$T/queued_chrs.txt"
  for i in $(seq 0 $((nparts-1))); do printf "%s %04d\n" "$c" "$i"; done >> "$T/jobs.txt"
done

sort -u "$T/jobs.txt" -o "$T/jobs.txt"
echo "[$(date '+%F %T')] running $(wc -l < "$T/jobs.txt") chunks, $MAXJOBS at a time"
sort -u "$T/jobs.txt" -o "$T/jobs.txt"
xargs -P "$MAXJOBS" -L1 bash -c 'run_chunk $0 $1' < "$T/jobs.txt"

## ---- 3. merge per chromosome and clean up ------------------------------------
for c in $(sort -un "$T/queued_chrs.txt"); do
  [ -f "$D/tractormix_cond_chr${c}.done" ] && continue
  parts=$(ls "$T"/out_chr${c}.part*.tsv 2>/dev/null | sort)
  ndone=$(ls "$T"/out_chr${c}.part*.tsv.done 2>/dev/null | wc -l); nexp=$(grep -c "^$c " "$T/jobs.txt")
  if [ "$ndone" -lt "$nexp" ]; then echo "chr$c: only $ndone of $nexp chunks finished - repeat the same command to resume"; continue; fi
  first=1; for f in $parts; do if [ $first -eq 1 ]; then cat "$f"; first=0; else tail -n +2 "$f"; fi; done > "$D/tractormix_cond_chr${c}.tsv"
  touch "$D/tractormix_cond_chr${c}.done"
  rm -f "$T"/chr${c}.anc*.part*.txt.gz "$T"/chr${c}.anc*.split.done
  echo "[$(date '+%F %T')] chr$c merged: $(($(wc -l < "$D/tractormix_cond_chr${c}.tsv")-1)) variants; chunk inputs deleted"
done
done_re=$(ls "$D"/tractormix_cond_chr*.done 2>/dev/null | sed 's/.*chr\([0-9]*\)\.done/\1/' | paste -sd'|' -)
[ -n "$done_re" ] && { grep -v -E "^($done_re) " "$T/jobs.txt" > "$T/jobs.tmp" || true; mv "$T/jobs.tmp" "$T/jobs.txt"; }
echo "Finished: $(ls "$D"/tractormix_cond_chr*.done 2>/dev/null | wc -l) chromosome(s) complete."
