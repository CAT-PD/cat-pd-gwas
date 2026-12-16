#!/usr/bin/env bash
# Step 1. Local-ancestry inference with G-nomix, per chromosome, on directly genotyped (phased) variants.
# Model training uses the GP2 local-ancestry reference panel restricted to variants genotyped in CAT-PD, with the settings in
# gnomix_config.yaml ("best" configuration: 0.5 cM base windows, context ratio 0.5, smoother of 50 windows, calibrated probabilities;
# admixed training data simulated over 0-24 generations). The trained models are then applied to the CAT-PD haplotypes.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)                 # this folder (holds gnomix_config.yaml)
GNOMIX=${GNOMIX:-/path/to/gnomix}                 # https://github.com/AI-sandbox/gnomix
PY=${PY:-python3}
QUERY=${QUERY:-/path/to/typed_variants}           # ALLCHR_OnlyTyped.<chr>.vcf.gz (bcftools view -i 'INFO/TYPED=1' on the imputed VCFs)
REF=${REF:-/path/to/reference/ref_panel.<chr>.vcf.gz}
SMAP=${SMAP:-/path/to/reference/sample_map.tsv}   # reference sample -> ancestry group
GMAP=${GMAP:-/path/to/genetic_map_GRCh38.tsv}
OUT=${OUT:-/path/to/output/LA}
for c in $(seq 1 22); do
  mkdir -p $OUT/train_chr$c $OUT/Result/CATPD_chrom$c
  # 1. train (query, output, chromosome, phase, genetic map, reference VCF, sample map, config)
  ( cd $GNOMIX && $PY gnomix.py $QUERY/ALLCHR_OnlyTyped.$c.vcf.gz $OUT/train_chr$c $c False $GMAP ${REF/<chr>/$c} $SMAP $HERE/gnomix_config.yaml )
  # 2. inference with the trained model (query, output, chromosome, phase, model)
  ( cd $GNOMIX && $PY gnomix.py $QUERY/ALLCHR_OnlyTyped.$c.vcf.gz $OUT/Result/CATPD_chrom$c chr$c False $OUT/train_chr$c/models/model_chm_$c/model_chm_$c.pkl )
done
# Next: 02_rename_msp.py harmonises sample identifiers in each .msp output, producing chr<c>.renamed.msp
