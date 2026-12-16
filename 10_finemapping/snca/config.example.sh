#!/usr/bin/env bash

# Copy this file to config.private.sh and edit the copy.
# Never upload a completed private configuration containing controlled paths.

# Required inputs.
SUMSTATS="/path/to/SAIGE_chr4_89.2_90.2Mb.tsv"
DOSAGE_VCF="/path/to/chr4.dose.vcf.gz"
SAIGE_NULL_MODEL="/path/to/SAIGE_step1_null_model.rda"

# Optional CAT-PD WGS reference-panel PLINK 1 binary prefix.
# Leave empty to skip the reference-panel audit.
REFERENCE_PLINK_PREFIX="/path/to/LDpanel_chr4"

# Output directory. It must not be inside this shareable source directory.
OUTPUT_DIR="/path/to/SNCA_run"

# Executables.
PYTHON_BIN="python3"
RSCRIPT_BIN="Rscript"
BCFTOOLS_BIN="bcftools"
PLINK19_BIN="plink"

# Locus label (used as the prefix of every output file) and display title.
LOCUS_LABEL="SNCA"
LOCUS_TITLE="SNCA"

# Analysis constants for the selected locus.
VCF_CONTIG="chr4"
REGION_START=89200000
REGION_END=90200000
EXPECTED_VARIANTS=5123
EXPECTED_N=6259
LEAD_RS_ID="rs356182"

# Conservative, prospectively recorded manuscript-QC thresholds.
# These are decision thresholds for retaining a fine-mapping result, not
# universal properties of susieR.
MAX_ESTIMATE_S_RSS=0.05
MAX_ABS_LEAD_Z_STD_DIFF=4.0


# Allele convention of SUMSTATS: the column holding the allele that `beta` and
# `effect_allele_frequency` refer to. GWAS-Catalog export: effect_allele.
BETA_ALLELE_COLUMN="effect_allele"

# Posterior fine-mapping (step 9). Runs only if the numerical QC thresholds pass (decision REVIEW),
# unless FORCE_SUSIE=1 (for diagnostics only; not for reporting).
SUSIE_L=10
SUSIE_COVERAGE=0.95
SUSIE_MIN_ABS_CORR=0.5
FORCE_SUSIE=0
