# CAT-PD beta-beta replication lookup: configuration
#
# Edit paths only if the the analysis server locations differ.

ANALYSIS_DIR <- "/path/to/project/Post_GWAS/replication_lookup"

CATPD_FILE <- paste0(
  "/path/to/project/Post_GWAS/Sumstats/",
  "CATPD_SAIGE.GWASCatalog.tsv.gz"
)

# Allele to which the CAT-PD beta refers:
#   "labelled_effect": beta corresponds to effect_allele (CAT-PD SAIGE GWAS Catalog file:
#                      effect_allele = SAIGE Allele2 = ALT)
#   "labelled_other":  beta corresponds to other_allele
# Checked against the SAIGE output at rs356182 (A, beta -0.271), rs10743448 (G, -0.555)
# and rs78334131 (C, +0.503).
CATPD_BETA_ALLELE_MODE <- "labelled_effect"

# These three small files are the index sets used in the analysis.
NALLS_INDEX_FILE <- paste0(
  "/path/to/cohort_data/RISK_LOCI/",
  "90LOCI_EUROPEANS_CHR_POS.txt"
)

FOO_INDEX_FILE <- paste0(
  "/path/to/cohort_data/RISK_LOCI/",
  "META_FOO_23ANDME_90LOCI_EASTASIAN_CHR_POS.txt"
)

LOESCH_INDEX_FILE <- paste0(
  "/path/to/cohort_data/RISK_LOCI/",
  "META_LOESCH_23ANDME_90LOCI_LATINO_CHR_POS.txt"
)

# This is the 30-row index table written by the historical Kim section.
# It preserves the exact Kim variant set compared, while this analysis uses
# beta_fe, standard_error_fe and p_value_fe consistently.
KIM_INDEX_FILE <- paste0(
  "/path/to/project/Post_GWAS/03_nalls_lookup/",
  "kim2024_index_variants.txt"
)

# Addition: Leonard 2025 European index variants (157), three columns
# without header: CHR:POS:REF:ALT, effect allele, beta (same file as the PRS).
LEONARD_INDEX_FILE <- paste0(
  "/path/to/cohort_data/CATPD_GWAS/PRS/SCORE/",
  "Leonard_2025_EUR.txt"
)

GENOME_BUILD <- "GRCh38"

# Conservative publication setting. A/T and C/G variants are excluded because
# their strand orientation cannot be resolved safely from the three-column
# Nalls, Foo and Loesch input files.
EXCLUDE_PALINDROMIC <- TRUE

# Calculate an MD5 checksum for the large CAT-PD file in the input manifest.
# Set FALSE only if checksum time is prohibitive; reference inputs and code are
# always checksummed.
COMPUTE_CATPD_MD5 <- TRUE

