#!/usr/bin/env bash
# =============================================================================
# Verification — confirm a rebuilt panel matches the published one
#
# Run after 02_build_panels.sh. Compares against the values in README.md.
# =============================================================================
set -uo pipefail
source "$(dirname "$0")/config.sh"

pass=0; fail=0
check() {  # label expected observed
  if [[ "$2" == "$3" ]]; then
    printf "  [PASS] %-42s %s\n" "$1" "$3"; pass=$((pass+1))
  else
    printf "  [FAIL] %-42s got %s, expected %s\n" "$1" "$3" "$2"; fail=$((fail+1))
  fi
}

echo "=== 1. Variant and sample counts ==="
declare -A EXP_VAR=( [SNCA]=40541 [chr12_novel]=41532 [KCNH1_chr1]=81554 )
for name in SNCA chr12_novel KCNH1_chr1; do
  b=$(ls "${OUTDIR}/${name}"/LDpanel_*_final.bim \
         "${OUTDIR}/${name}"/LDpanel_*_4462.bim 2>/dev/null | head -1)
  [[ -n "$b" ]] || { echo "  [SKIP] ${name}: not built"; continue; }
  b="${b%.bim}"
  check "${name} variants"  "${EXP_VAR[$name]}" "$(wc -l < "${b}.bim")"
  check "${name} samples"   "4462"              "$(wc -l < "${b}.fam")"
done

echo
echo "=== 2. Coordinate windows ==="
for name in SNCA chr12_novel KCNH1_chr1; do
  b=$(ls "${OUTDIR}/${name}"/LDpanel_*_final.bim \
         "${OUTDIR}/${name}"/LDpanel_*_4462.bim 2>/dev/null | head -1)
  [[ -n "$b" ]] || continue
  awk -v n="${name}" -v want="${LOCI[$name]}" '
    NR==1 { mn=$4; mx=$4; chr=$1 }
    { if ($4<mn) mn=$4; if ($4>mx) mx=$4; if ($1!=chr) mixed=1 }
    END {
      printf "  %-14s chr%s:%s-%s%s\n", n, chr, mn, mx,
             (mixed ? "  [FAIL] multiple chromosomes" : "")
      printf "  %-14s expected within %s\n", "", want
    }' "$b"
done

echo
echo "=== 3. Identifier format and uniqueness ==="
for name in SNCA chr12_novel KCNH1_chr1; do
  b=$(ls "${OUTDIR}/${name}"/LDpanel_*_final.bim \
         "${OUTDIR}/${name}"/LDpanel_*_4462.bim 2>/dev/null | head -1)
  [[ -n "$b" ]] || continue
  check "${name} duplicate IDs" "0" "$(cut -f2 "$b" | sort | uniq -d | wc -l)"
  fmt=$(head -1 "$b" | cut -f2)
  printf "  [INFO] %-42s %s\n" "${name} ID format" "${fmt}"
done

echo
echo "=== 4. Sample sets identical across loci ==="
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
for name in SNCA chr12_novel KCNH1_chr1; do
  f=$(ls "${OUTDIR}/${name}"/LDpanel_*_final.fam \
         "${OUTDIR}/${name}"/LDpanel_*_4462.fam 2>/dev/null | head -1)
  [[ -n "$f" ]] && grep -o 'CATPD_[0-9]\+' "$f" | sort -u > "$tmp/$name"
done
if [[ -f "$tmp/SNCA" ]]; then
  same=yes
  for name in chr12_novel KCNH1_chr1; do
    [[ -f "$tmp/$name" ]] && ! cmp -s "$tmp/SNCA" "$tmp/$name" && same=no
  done
  check "sample sets identical" "yes" "$same"
fi

echo
echo "=== 5. Relatedness ==="
if [[ -f "${RELDIR}/king_gw.king.cutoff.out.id" ]]; then
  check "KING exclusions" "0" \
        "$(( $(wc -l < "${RELDIR}/king_gw.king.cutoff.out.id") - 1 ))"
  check "pruned variants" "112906" "$(wc -l < "${RELDIR}/wgs_pruned_gw.bim")"
else
  echo "  [SKIP] relatedness check not run"
fi

echo
echo "=== 6. Expected panel composition (informational, not a failure) ==="
echo "  Panels intentionally retain monomorphic and rare variants:"
echo "    SNCA         1029 monomorphic, 36233 with MAF < 0.01"
echo "    chr12_novel  1006 monomorphic, 37616 with MAF < 0.01"
echo "  Multiallelic sites are retained as decomposed biallelic records:"
echo "    SNCA 1275 positions, chr12_novel 1523 positions with >1 record"

echo
echo "======================================================================"
echo "  ${pass} passed, ${fail} failed"
echo "======================================================================"
[[ ${fail} -eq 0 ]]
