#!/usr/bin/env bash
# =============================================================================
# Step 3 — Harmonise summary-statistic allele frequencies to the LD panel
#
# WHY THIS IS REQUIRED
# --------------------
# SAIGE summary statistics exported in GWAS-Catalog format report
# effect_allele_frequency relative to an allele that does not always match the
# A1 designated in the WGS panel. Passing these frequencies to GCTA-COJO
# unmodified causes most variants to be rejected as frequency-discordant.
#
# Anyone reproducing this analysis will hit the same failure if this step is
# skipped. Run it before every GCTA-COJO invocation.
#
# USAGE
#   ./03_prepare_cojo_input.sh <panel_prefix> <input.ma> <output.ma>
#
# EXAMPLE
#   ./03_prepare_cojo_input.sh \
#       $OUTDIR/chr12_novel/LDpanel_chr12_novel_final \
#       $COJO/chr12_novel_SAIGE.ma \
#       $COJO/chr12_novel_SAIGE_freqfixed.ma
#
# .ma format (GCTA-COJO): SNP A1 A2 freq b se p N
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"

PANEL=${1:?usage: $0 <panel_prefix> <input.ma> <output.ma>}
IN_MA=${2:?usage: $0 <panel_prefix> <input.ma> <output.ma>}
OUT_MA=${3:?usage: $0 <panel_prefix> <input.ma> <output.ma>}

TMPFREQ=$(mktemp -t panelfreq.XXXXXX)
trap 'rm -f "${TMPFREQ}"*' EXIT

# --- 3a. Panel allele frequencies ---------------------------------------------
${PLINK2} --bfile "${PANEL}" --freq --out "${TMPFREQ}"

# --- 3b. Rewrite the freq column as the panel frequency of the .ma's own A1 ---
# .afreq columns: #CHROM ID REF ALT [PROVISIONAL_REF?] ALT_FREQS OBS_CT
# ALT_FREQS is located by header name, not position, since the optional
# PROVISIONAL_REF? column shifts it.
awk -v OFS="\t" '
  NR==FNR {
    if (FNR==1) { for (i=1;i<=NF;i++) if ($i=="ALT_FREQS") afc=i; next }
    ref[$2]=$3; alt[$2]=$4; af[$2]=$afc
    next
  }
  FNR==1 { print; next }
  ($1 in af) {
    if      ($2 == alt[$1]) f = af[$1]
    else if ($2 == ref[$1]) f = 1 - af[$1]
    else { unmatched++; next }
    print $1, $2, $3, f, $5, $6, $7, $8
    kept++
  }
  END {
    print "  variants written  : " kept+0        > "/dev/stderr"
    print "  allele mismatches : " unmatched+0   > "/dev/stderr"
  }
' "${TMPFREQ}.afreq" "${IN_MA}" > "${OUT_MA}"

echo "Wrote ${OUT_MA}"
echo
echo "SANITY CHECKS before running GCTA-COJO:"
echo "  1. 'allele mismatches' above should be 0."
echo "  2. Confirm the direction of effect for your lead variant. If the .ma"
echo "     A1 does not correspond to the effect allele in the source summary"
echo "     statistics, the beta is attached to the wrong allele and this"
echo "     script will not detect it — it harmonises frequency only."
echo "  3. Monomorphic panel variants (freq 0 or 1) are retained and will"
echo "     return NA conditional statistics. Exclude them from any summary of"
echo "     'variants analysed'."
