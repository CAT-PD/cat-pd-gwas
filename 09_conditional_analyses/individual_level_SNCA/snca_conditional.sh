#!/usr/bin/env bash
# Reciprocal conditional analysis at SNCA (PLINK 2 logistic regression, unrelated participants,
# sex + age + 10 PCs; same covariates and sample set as the ATT analysis).
set -euo pipefail
A=/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS
M=/path/to/cohort_data/CATPD_GWAS/DATA/META
W=${1:-/path/to/project/Post_GWAS/finemap/SNCA_conditional}; mkdir -p $W
printf "rs356182\nrs28412513\nrs7684318\nrs73831461\n" > $W/snps.txt
{
for cond in none rs356182 rs28412513; do
  extra=""; [ $cond != none ] && extra="--condition $cond"
  plink2 --pfile $A/chr4.unrelated --extract $W/snps.txt $extra \
    --pheno $M/CATPD_unrel.cov --pheno-name DISEASE --1 \
    --covar $M/CATPD_unrel.cov --covar-name SEX,AGE_AAO,PC1-PC10 --covar-variance-standardize \
    --glm hide-covar firth-fallback --out $W/cond_$cond --silent
  echo "== conditioned on: $cond"
  awk 'NR>1 && $13>0 {printf "  %-11s OR=%.3f P=%.2e\n",$3,$13,$16}' $W/cond_$cond.DISEASE.glm.logistic.hybrid
done
plink2 --pfile $A/chr4.unrelated --extract $W/snps.txt --r2-unphased square --out $W/ld --silent
echo "r2 matrix (order: rs356182 rs28412513 rs7684318 rs73831461):"; cat $W/ld.unphased.vcor2
} | tee $W/SNCA_conditional_summary.txt
