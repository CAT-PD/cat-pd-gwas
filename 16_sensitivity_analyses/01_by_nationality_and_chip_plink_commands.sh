#!/usr/bin/env bash
# PLINK 2 commands of this analysis, as recorded in the PLINK logs ("Options in effect").
# Input paths are placeholders; sample lists and covariate files are controlled data.

# ARM
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_ARM.txt \
  --out /path/to/project/analysis/17_nationality/ARM \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent

# AZE
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_AZE.txt \
  --out /path/to/project/analysis/17_nationality/AZE \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent

# GEO
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_GEO.txt \
  --out /path/to/project/analysis/17_nationality/GEO \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent

# KAZ
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_KAZ.txt \
  --out /path/to/project/analysis/17_nationality/KAZ \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent

# TJK
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_TJK.txt \
  --out /path/to/project/analysis/17_nationality/TJK \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent

# mixed_chips
plink2 \
  --1 \
  --covar /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/17_nationality/pos.txt \
  --glm hide-covar firth-fallback \
  --keep /path/to/project/analysis/17_nationality/keep_mixed_chips.txt \
  --out /path/to/project/analysis/17_nationality/mixed_chips \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr12.unrelated \
  --pheno /path/to/cohort_data/CATPD_GWAS/DATA/META/CATPD_unrel.cov \
  --pheno-name DISEASE \
  --silent
