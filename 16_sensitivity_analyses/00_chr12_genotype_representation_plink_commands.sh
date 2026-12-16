#!/usr/bin/env bash
# PLINK 2 commands of this analysis, as recorded in the PLINK logs ("Options in effect").
# Input paths are placeholders; sample lists and covariate files are controlled data.
# Two further frequency runs (CAS_chr12, CAS_chr12_unrel) stopped with a PLINK error (missing --pfile
# argument), produced no output and were not used; they are omitted here.

# CAS_chr12_dosage
plink2 \
  --covar /path/to/cohort_data/CATPD_GWAS/subset_gwas/CAS_unrelated.cov \
  --covar-name SEX,AGE_AAO,PC1-PC10 \
  --covar-variance-standardize \
  --extract bed1 /path/to/project/analysis/13_maf_check/pos.txt \
  --glm hide-covar firth-fallback cols=+a1freq,+beta,+ci \
  --out /path/to/project/analysis/13_maf_check/CAS_chr12_dosage \
  --pheno /path/to/cohort_data/CATPD_GWAS/subset_gwas/CAS_unrelated.cov \
  --pheno-name DISEASE \
  --require-pheno DISEASE \
  --silent \
  --vcf /path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12/CAS/unzipped/chr12.dose.vcf.gz dosage=DS

# CAS_dose
plink2 \
  --extract bed1 /path/to/project/analysis/13_maf_check/pos.txt \
  --freq \
  --out /path/to/project/analysis/13_maf_check/CAS_dose \
  --silent \
  --vcf /path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12/CAS/unzipped/chr12.dose.vcf.gz dosage=DS

# CAS_dose_unrel
plink2 \
  --extract bed1 /path/to/project/analysis/13_maf_check/pos.txt \
  --freq \
  --keep /path/to/cohort_data/CATPD_GWAS/subset_gwas/CAS_unrelated.cov \
  --out /path/to/project/analysis/13_maf_check/CAS_dose_unrel \
  --silent \
  --vcf /path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12/CAS/unzipped/chr12.dose.vcf.gz dosage=DS

# CAS_hard
plink2 \
  --extract bed1 /path/to/project/analysis/13_maf_check/pos.txt \
  --freq \
  --out /path/to/project/analysis/13_maf_check/CAS_hard \
  --silent \
  --vcf /path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12/CAS/unzipped/chr12.dose.vcf.gz
