#!/usr/bin/env bash
# CAT-PD GWAS - configuration (paths and shared settings)

OUT=/path/to/project/Post_GWAS/GWAS_analysis

GWAS=/path/to/cohort_data/CATPD_GWAS/DATA
IMPUTED_ROOT=/path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GWASQC_Mar_2026/2026-MAR-22/unzipped
ANALYSIS=$GWAS/ANALYSIS
SUMSTATS=/path/to/project/Post_GWAS/Sumstats

CHR=12
START=22950000
END=23050000
WIDE_START=22000000
WIDE_END=23500000
# rs7316156 rs80184703 rs75354144 rs10842093 rs78334131 rs10743448
POSITIONS="23009356 23011838 23013449 23015217 23030103 23030918"

# Tools
PLINK2=plink2
BCFTOOLS=bcftools
RSCRIPT=Rscript

# SAIGE (exact files recorded in SAIGE_STEP2/chr12_CATPD.log)
SAIGE_DIR="/path/to/SAIGE"
SAIGE_RDA="$ANALYSIS/SAIGE_STEP1/CATPD_relatednessCutoff_0.0884_250000_randomMarkersUsed.sparseGRM.rda"
SAIGE_VR="$ANALYSIS/SAIGE_STEP1/CATPD_relatednessCutoff_0.0884_250000_randomMarkersUsed.sparseGRM.varianceRatio.txt"
SAIGE_GRM="$ANALYSIS/GRM/CATPD_relatednessCutoff_0.0884_250000_randomMarkersUsed.sparseGRM.mtx"
SAIGE_GRM_IDS="$ANALYSIS/GRM/CATPD_relatednessCutoff_0.0884_250000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt"
SAIGE_RAW_CHR12="$ANALYSIS/SAIGE_STEP2/chr12_CATPD"
DOSAGE_VCF_CHR12="$IMPUTED_ROOT/chr12.dose.vcf.gz"

# ATT
ATT_PFILE_CHR12="$ANALYSIS/ATT_GWAS/chr12.unrelated"
ATT_GWASCAT="$SUMSTATS/ATT.GWASCatalog.tsv.gz"

# TRACTOR-Mix (script recorded in TRACTORMIX_RESULTS/run_chr12.R)
TRACTORMIX_SCORE_R="/path/to/cohort_data/TRACTOR-MIX/TractorMix.score.R"
TRACT_DIR="$GWAS/IMPUTED/SOFTCALL_MAF005/TRACTS"
TRACT_PREFIX="$TRACT_DIR/chr12.filtered"
TRACT_COVAR="$ANALYSIS/PCA/CATPD.step1.tsv"
MSP_CHR12="$GWAS/IMPUTED/LA_inference_results/model_chm12/MSP_12_NEW.msp"
# ancestry codes: AFR=0 EAS=1 NAT=2 AJ=3 EUR=4 SAS=5
