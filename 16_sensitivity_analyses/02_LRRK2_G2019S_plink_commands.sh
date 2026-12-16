#!/usr/bin/env bash
# PLINK 2 commands of this analysis, as recorded in the PLINK logs ("Options in effect").
# Input paths are placeholders; sample lists and covariate files are controlled data.

# g2019s
plink2 \
  --export A \
  --extract /path/to/project/analysis/18_lrrk2/g2019s_ids.txt \
  --out /path/to/project/analysis/18_lrrk2/g2019s \
  --pfile /path/to/cohort_data/CATPD_GWAS/DATA/RAW/GENOTOOLS/CATPD_before_qc \
  --silent
