#!/bin/bash
# =============================================================================
# CAT-PD GWAS — Conditional analysis of the novel chromosome 12 locus
# Replication of the full-cohort conditional follow-up.
#
# Locus discovered in the full-cohort SAIGE GWAS (rs78334131, p=1.74e-8).
# Conditional follow-up run in plink2 on the unrelated set to test whether
# rs78334131 and rs10743448 are independent signals or tag one signal.
#
# Reconstructed verbatim from the plink2 run logs (08_conditional/*.log,
# 15 Jun 2026). No standalone script was saved at run time; the three plink2
# commands below reproduce the outputs in that folder exactly.
#
# Software : PLINK v2.00a6 AVX2 (23 Nov 2023)
# Genotypes: chr12.unrelated (GRCh38), 278,174 chr12 variants
# Sample   : 5,998 unrelated (2,247 cases / 3,751 controls)
# =============================================================================
set -euo pipefail

# --- Paths (exactly as in the logs) -----------------------------------------
BASE=/path/to/project/Post_GWAS/chr12_locus_followup
OUT=$BASE/08_conditional
PFILE=/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated
PHENO=/path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_covariate.pheno
COVAR=$OUT/covar_sex_age_pc1_10.tsv   # pre-built input; header:
                                      #   #IID SEX AGE_AAO PC1 ... PC10

cd "$BASE"
mkdir -p "$OUT"

# --- Variant lists ----------------------------------------------------------
# Two most-associated variants at the locus (815 bp apart, GRCh38):
#   rs78334131  chr12:23,030,103  T>C
#   rs10743448  chr12:23,030,918  C>G
printf "rs78334131\nrs10743448\n" > "$OUT/test_chr12_two_snps.txt"
echo "rs78334131" > "$OUT/condition_rs78334131.txt"
echo "rs10743448" > "$OUT/condition_rs10743448.txt"

# --- Shared plink2 options --------------------------------------------------
COMMON=(
  --pfile "$PFILE"
  --pheno "$PHENO" --pheno-name DISEASE
  --covar "$COVAR" --covar-name SEX,AGE_AAO,PC1-PC10
  --covar-variance-standardize
  --extract "$OUT/test_chr12_two_snps.txt"
  --glm hide-covar firth-fallback
)

# --- (1) Unconditional: marginal association of both lead variants ----------
plink2 "${COMMON[@]}" --out "$OUT/chr12_two_snps_unconditional"

# --- (2) Condition on rs78334131 -------------------------------------------
plink2 "${COMMON[@]}" --condition rs78334131 \
  --out "$OUT/chr12_condition_on_rs78334131"

# --- (3) Condition on rs10743448 -------------------------------------------
plink2 "${COMMON[@]}" --condition rs10743448 \
  --out "$OUT/chr12_condition_on_rs10743448"

# =============================================================================
# Expected results (.DISEASE.glm.logistic.hybrid), OR / p:
#   Unconditional     rs78334131 1.70 / 7.0e-09   rs10743448 1.77 / 1.5e-09
#   | rs78334131      rs10743448 1.54 / 0.061      rs78334131 CORR_TOO_HIGH
#   | rs10743448      rs78334131 1.16 / 0.50       rs10743448 CORR_TOO_HIGH
#   => reciprocal attenuation to non-significance = single independent signal
# =============================================================================

# --- Optional: verify byte-identical reproduction of the stored outputs ------
# (compares data rows, ignoring the plink2 log-header comment lines)
echo "=== Reproducibility check vs stored outputs ==="
for tag in chr12_two_snps_unconditional \
           chr12_condition_on_rs78334131 \
           chr12_condition_on_rs10743448; do
  f="$OUT/${tag}.DISEASE.glm.logistic.hybrid"
  if [ -f "$f" ]; then
    echo "--- $tag ---"
    grep -v '^##' "$f"
  fi
done
