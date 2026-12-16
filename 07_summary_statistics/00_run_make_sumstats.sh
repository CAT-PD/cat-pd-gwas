#!/usr/bin/env bash
# Produce GWAS-Catalog-format summary statistics for the analyses into summary_statistics/
set -euo pipefail
OUT=/path/to/project/summary_statistics; mkdir -p "$OUT"
DIR="$(cd "$(dirname "$0")" && pwd)"
export R_LIBS_USER=~/R/library
Rscript "$DIR/00_make_sumstats.R" "$OUT" 2>&1 | tee "$OUT/make_sumstats.log"
cp "$DIR/00_make_sumstats.R" "$DIR/00_run_make_sumstats.sh" "$OUT/"
cat > "$OUT/README.txt" <<'TXT'
CAT-PD summary statistics (GRCh38), GWAS Catalog format, produced 15 Oct 2026.

CATPD_SAIGE.GWASCatalog.tsv.gz   Full cohort (6259; 2328 cases, 3931 controls), SAIGE step 2 with
                                             minor allele count >=20.
CATPD_ATT.GWASCatalog.tsv.gz            Unrelated participants (5998), admix-kit ATT without quantile normalisation;
                                             positions/alleles/ALT frequency from the analysed PLINK 2 files.
CATPD_METAL_CAS_MDE.GWASCatalog.tsv.gz       Inverse-variance meta-analysis (METAL) of the Central Asian and Middle Eastern strata.
CATPD_GWAMA_fixed_CAS_MDE_EUR...             GWAMA fixed-effects meta-analysis of CAS, MDE and EUR strata.
CATPD_GWAMA_random_CAS_MDE_EUR...            GWAMA random-effects meta-analysis of CAS, MDE and EUR strata.

All files: effect_allele is the allele to which beta (log odds ratio) and effect_allele_frequency refer.
  SAIGE and ATT: effect allele = alternate (ALT) allele.
  METAL and GWAMA: effect allele = PLINK A1 allele of the stratum analyses (alleles aligned before meta-analysis).
variant_id = chromosome:position:REF:ALT. rsid added from the SAIGE export where available.
n: total sample size (NA for METAL). GWAMA files add n_studies, direction (CAS,MDE,EUR), I2 and heterogeneity P.
See SHA256SUMS.txt for checksums and make_sumstats.log for the lead-variant checks.
TXT
cd "$OUT" && sha256sum *.tsv.gz > SHA256SUMS.txt && ls -lh "$OUT"
