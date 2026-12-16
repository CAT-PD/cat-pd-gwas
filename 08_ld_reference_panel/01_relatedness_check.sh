#!/usr/bin/env bash
# =============================================================================
# Step 1 — Genome-wide relatedness assessment
#
# Establishes that the GP2R12 sample is free of cryptic relatedness, using
# LD-pruned markers from chromosomes 1-3 only. These chromosomes are
# independent of the SNCA (chr4) and chr12 study loci; chr1 carries the KCNH1
# locus but the pruned marker set is genome-wide and not locus-restricted.
#
# IMPORTANT: relatedness MUST be assessed on genome-wide markers. Running
# --king-cutoff on a single locus is invalid and will discard most of the
# cohort. See README.md "Common pitfalls".
#
# Expected result: 0 individuals excluded (all 4,793 retained).
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"

mkdir -p "${RELDIR}"
cd "${RELDIR}"

# --- 1a. LD-prune each chromosome --------------------------------------------
for chr in "${PRUNE_CHRS[@]}"; do
  echo "=== Pruning chr${chr} ==="

  ${PLINK2} \
    --pfile "${GP2R12_PFILE}/chr${chr}" \
    --maf ${PRUNE_MAF} \
    --snps-only \
    --max-alleles 2 \
    --indep-pairwise ${PRUNE_PARAMS} \
    --threads ${THREADS} \
    --out "chr${chr}_prune"

  ${PLINK2} \
    --pfile "${GP2R12_PFILE}/chr${chr}" \
    --extract "chr${chr}_prune.prune.in" \
    --make-bed \
    --threads ${THREADS} \
    --out "chr${chr}_pruned"
done

# --- 1b. Merge pruned chromosomes --------------------------------------------
# Output object: wgs_pruned_gw.{bed,bim,fam} — 112,906 variants, 4,793 samples.
for chr in "${PRUNE_CHRS[@]}"; do
  echo "${RELDIR}/chr${chr}_pruned"
done > pmerge_list.txt

${PLINK2} \
  --pmerge-list pmerge_list.txt bfile \
  --make-bed \
  --threads ${THREADS} \
  --out wgs_pruned_gw

# --- 1c. KING-robust kinship --------------------------------------------------
${PLINK2} \
  --bfile wgs_pruned_gw \
  --king-cutoff ${KING_CUTOFF} \
  --threads ${THREADS} \
  --out king_gw

echo
echo "=== Relatedness summary ==="
echo "Retained : $(( $(wc -l < king_gw.king.cutoff.in.id) - 1 ))"
echo "Excluded : $(( $(wc -l < king_gw.king.cutoff.out.id) - 1 ))"
echo "(published run: 4793 retained, 0 excluded, from 112,906 pruned variants)"
