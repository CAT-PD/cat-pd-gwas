#!/usr/bin/env bash
# Step 3. Ancestry-specific dosages and haplotype counts for TRACTOR-Mix: each imputed variant is assigned to its overlapping
# local-ancestry window (extract_tracts.py from Tractor, in this folder), giving anc<k>.dosage and anc<k>.hapcount files per chromosome.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)    # this folder (holds extract_tracts.py)
IMP=${IMP:-/path/to/imputed_vcfs}      # chr<c>.dose.vcf.gz (phased, imputed)
MSP=${MSP:-/path/to/output/LA/Result}  # CATPD_chrom<c>/chr<c>.renamed.msp
OUT=${OUT:-/path/to/output/TRACTS}; NANC=${NANC:-6}
mkdir -p $OUT
for c in $(seq 1 22); do
  python3 $HERE/extract_tracts.py --vcf $IMP/chr$c.dose.vcf.gz --msp $MSP/CATPD_chrom$c/chr$c.renamed.msp --num-ancs $NANC --output-dir $OUT
done
