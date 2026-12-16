#!/usr/bin/env bash
# =============================================================================
# Step 2 — Build locus-specific LD reference panels
#
# Extracts three genomic windows from GP2R12 and applies the sample exclusion
# list, producing PLINK 1 binary filesets (.bed/.bim/.fam) suitable as an LD
# reference for GCTA-COJO and for computing LD matrices for SuSiE.
#
# No variant-level QC is applied. This is deliberate: the panel retains the
# full variant complement of the source call set, and filtering happens at the
# intersection with the GWAS summary statistics. See README.md.
#
# Output: ${OUTDIR}/<locus>/LDpanel_<locus>_final.{bed,bim,fam}
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"

if [[ ! -f "${EXCLUDE}" ]]; then
  echo "ERROR: exclusion list not found at ${EXCLUDE}" >&2
  echo "       Provide the list of related individuals to exclude (see README)." >&2
  exit 1
fi

split_region() {  # "4:89200000-90200000" -> CHR START END
  local r=$1
  CHR="${r%%:*}"; local range="${r##*:}"
  START="${range%-*}"; END="${range##*-}"
}

# --- 2a. Loci extracted from PLINK 2 pfiles (SNCA, chr12_novel) ---------------
for name in "${PFILE_LOCI[@]}"; do
  split_region "${LOCI[$name]}"
  sub="${OUTDIR}/${name}"
  mkdir -p "${sub}"
  echo "=== ${name} : chr${CHR}:${START}-${END} (pfile route) ==="

  # Region extraction
  ${PLINK2} \
    --pfile "${GP2R12_PFILE}/chr${CHR}" \
    --chr "${CHR}" --from-bp "${START}" --to-bp "${END}" \
    --make-bed \
    --out "${sub}/LDpanel_${name}"

  # Sample exclusion
  ${PLINK2} \
    --bfile "${sub}/LDpanel_${name}" \
    --remove "${EXCLUDE}" \
    --make-bed \
    --out "${sub}/LDpanel_${name}_final"
done

# --- 2b. Locus extracted from VCF (KCNH1_chr1) -------------------------------
# This locus was built from the release VCF rather than the pfiles, in a single
# step using an inclusion list. It yields the identical 4,462-sample set.
# Note: the VCF route does not carry sex coding, so the .fam reports all
# samples as ambiguous. This does not affect LD estimation.
KEEPLIST="${OUTDIR}/keep_4462_unrelated_vcfids.txt"

if [[ -f "${KEEPLIST}" ]]; then
  for name in "${VCF_LOCI[@]}"; do
    split_region "${LOCI[$name]}"
    sub="${OUTDIR}/${name}"
    mkdir -p "${sub}"
    echo "=== ${name} : chr${CHR}:${START}-${END} (VCF route) ==="

    ${PLINK2} \
      --vcf "${GP2R12_VCF}/chr${CHR}.vcf.gz" \
      --chr "${CHR}" --from-bp "${START}" --to-bp "${END}" \
      --keep "${KEEPLIST}" \
      --make-bed \
      --out "${sub}/LDpanel_${name}_4462"
  done
else
  echo "WARNING: ${KEEPLIST} not found; skipping VCF-route loci." >&2
  echo "         Generate it from any completed *_final.fam (see README)." >&2
fi

# --- 2c. Summary --------------------------------------------------------------
echo
echo "=== Panel summary ==="
printf "%-32s %10s %10s\n" "PANEL" "VARIANTS" "SAMPLES"
for f in "${OUTDIR}"/*/LDpanel_*_final.bim "${OUTDIR}"/*/LDpanel_*_4462.bim; do
  [[ -e "$f" ]] || continue
  b="${f%.bim}"
  printf "%-32s %10s %10s\n" "$(basename "$b")" \
    "$(wc -l < "$f")" "$(wc -l < "${b}.fam")"
done
echo
echo "Expected (published run):"
echo "  LDpanel_SNCA_final              40541       4462"
echo "  LDpanel_chr12_novel_final       41532       4462"
echo "  LDpanel_KCNH1_chr1_4462         81554       4462"
