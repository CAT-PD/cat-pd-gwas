#!/usr/bin/env bash
# Ancestry-stratified GWAS (CAS, MDE, EUR), reconstructed exactly from the PLINK 2 logs of the analysis.
# Inputs (controlled, not distributed): per-ancestry imputed dosage VCFs (GenoTools, Sept 2025, GP2 release 12)
# and <STRATUM>_unrelated.cov (IID, DISEASE, SEX, AGE_AAO, PC1-PC10; unrelated participants only).
set -euo pipefail
IMP=${IMP:-/path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12}
GWAS=${GWAS:-/path/to/cohort_data/CATPD_GWAS/subset_gwas}

# run per ancestry per chromosome
for ancestry in CAS MDE EUR; do for c in $(seq 1 22); do
  # apply quality control minor allele count 10, minor allele freq > 5%
  plink2 --vcf $IMP/$ancestry/unzipped/chr$c.dose.vcf.gz --snps-only just-acgt --set-all-var-ids '@:#:$r:$a' \
         --maf 0.05 --mac 10 --hwe 1e-5 --pheno $GWAS/${ancestry}_unrelated.cov --pheno-name DISEASE \
         --make-pgen --threads 1 --out $GWAS/$ancestry/chr${c}_imputed.qc
  # run GWAS stratified by case/control
  plink2 --pfile $GWAS/$ancestry/chr${c}_imputed.qc --pheno $GWAS/${ancestry}_unrelated.cov --pheno-name DISEASE --require-pheno DISEASE \
         --covar $GWAS/${ancestry}_unrelated.cov --covar-name SEX,AGE_AAO,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 --covar-variance-standardize \
         --glm hide-covar firth-fallback cols=+beta,+a1freqcc,+a1countcc,+a1count,+totallele,+totallelecc,+gcountcc,+ci \
         --ci 0.95 --adjust --threads 1 --out $GWAS/$ancestry/chr$c
done; done
