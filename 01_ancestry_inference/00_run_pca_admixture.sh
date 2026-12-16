#!/usr/bin/env bash
# Step 0. Global ancestry: principal components and supervised ADMIXTURE. Commands as recorded in the
# logs in logs/pca and logs/admixture. Independent of the local-ancestry steps 1-3.
set -euo pipefail
T=${T:-/path/to/target}            # quality-controlled CAT-PD genotypes (PLINK binary)
REF=${REF:-/path/to/GP2_reference}  # GP2 reference panel (ten ancestry groups)
# Principal components (GCTA 1.93.1): LD-pruned common variants, 50 PCs
plink --bfile $T --maf 0.01 --indep-pairwise 200 50 0.2 --out pca_LD
plink --bfile $T --extract pca_LD.prune.in --make-bed --out pca_LD_target
gcta64 --bfile pca_LD_target --make-grm --autosome --out AutosomalPCA
gcta64 --grm AutosomalPCA --pca 50 --out AutosomalPCA_PCs
# Supervised ADMIXTURE (1.3.0), K=10: reference and target merged on overlapping variants (MAF >=1%), LD-pruned;
# the .pop file labels reference individuals with their GP2 group and target individuals with "-"
plink --bfile $T --bmerge $REF --make-bed --out Common_Bfile1And2
plink --bfile Common_Bfile1And2 --maf 0.01 --indep-pairwise 200 50 0.2 --out LD
plink --bfile Common_Bfile1And2 --extract LD.prune.in --make-bed --out LD_Bfile1And2
admixture --supervised LD_Bfile1And2.bed 10
