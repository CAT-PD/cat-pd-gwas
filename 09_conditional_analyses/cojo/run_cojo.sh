#!/usr/bin/env bash
# =============================================================================
# CAT-PD approximate conditional analysis (GCTA-COJO), summary statistics
#   SNCA (chr4) and chromosome 12: full-cohort SAIGE (beta refers to effect_allele)
# LD reference: CAT-PD unrelated WGS panel (4462 participants), one PLINK 1 fileset per locus.
# For each locus: stepwise selection (--cojo-slct, P<5e-8), full-region conditioning on the lead,
# and (where a second variant is given) reciprocal two-variant models.
# Usage: bash run_cojo.sh [output_dir]
# =============================================================================
set -uo pipefail
GCTA=${GCTA:-/path/to/project/tools/gcta_old/gcta_1.93.2beta/gcta64}
PLINK2=${PLINK2:-plink2}
SAIGE=${SAIGE_SUMSTATS:-/path/to/project/Post_GWAS/Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz}
META=${META_SUMSTATS:-/path/to/project/Post_GWAS/GWAS_analysis/15_metal_gwama/GWAMA_Fixed_CAS_MDE_EUR.out}
P=${PANEL_DIR:-/path/to/project/Post_GWAS/LD_panel}
O=${1:-/path/to/project/Post_GWAS/COJO}
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
# label | source | chr | start | end | panel prefix | lead | second (or -)
LOCI=(
 "SNCA|SAIGE|4|89200000|90200000|$P/SNCA/LDpanel_SNCA_final|chr4:89704960:G:A|chr4:89750398:A:G"
 "chr12|SAIGE|12|22530000|23530000|$P/chr12_novel/LDpanel_chr12_novel_final|chr12:23030918:C:G|chr12:23030103:T:C"
)
for L in "${LOCI[@]}"; do
  IFS='|' read -r LAB SRC CHR S E PANEL LEAD SEC <<< "$L"; D=$O/$LAB; mkdir -p $D; cd $D
  echo "################ $LAB ($SRC) ################"
  [ -f ${PANEL}.bim ] || { echo "  ERROR: panel not found: $PANEL (set PANEL_DIR)"; continue; }
  # 1. COJO .ma (SNP A1 A2 freq b se p N), IDs as chr:pos:ref:alt to match the panel
  if [ "$SRC" = SAIGE ]; then
    zcat $SAIGE | awk -F'\t' -v c=$CHR -v s=$S -v e=$E 'BEGIN{OFS="\t"; print "SNP","A1","A2","freq","b","se","p","N"}
       NR>1 && $1==c && $2>=s && $2<=e {print "chr"$9,$3,$4,$7,$5,$6,$8,$11}' > raw.ma
  else   # GWAMA .out: rs_number(chr:pos:ref:alt) reference_allele(=effect) other_allele eaf OR OR_se OR_95L OR_95U z p-value ... n_samples
    awk -F'\t' -v c=$CHR -v s=$S -v e=$E 'BEGIN{OFS="\t"; print "SNP","A1","A2","freq","b","se","p","N"}
       NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
       {split($h["rs_number"],v,":"); if(v[1]==c && v[2]>=s && v[2]<=e && $h["OR_95L"]>0){
          b=log($h["OR"]); se=(log($h["OR_95U"])-log($h["OR_95L"]))/(2*1.959964)
          print "chr"$h["rs_number"],$h["reference_allele"],$h["other_allele"],$h["eaf"],b,se,$h["p-value"],$h["n_samples"]}}' $META > raw.ma
  fi
  # 2. frequencies harmonised to the panel (frequency of the .ma A1 in the panel)
  $PLINK2 --bfile $PANEL --freq --out panel --silent
  awk -v OFS="\t" 'NR==FNR{ if(FNR==1){for(i=1;i<=NF;i++) if($i=="ALT_FREQS") a=i; next} r[$2]=$3; t[$2]=$4; f[$2]=$a; next}
     FNR==1{print; next} ($1 in f){ if($2==t[$1]) q=f[$1]; else if($2==r[$1]) q=1-f[$1]; else {mm++; next}
     print $1,$2,$3,q,$5,$6,$7,$8; k++} END{print "  .ma variants in panel: " k+0 " | allele mismatches: " mm+0 > "/dev/stderr"}' \
     panel.afreq raw.ma > cojo.ma
  echo "  lead row:"; grep -w "$LEAD" cojo.ma || echo "  WARNING: lead not in panel-matched input"
  # 3. stepwise selection
  $GCTA --bfile $PANEL --cojo-file cojo.ma --cojo-slct --cojo-p 5e-8 --out slct > slct.stdout 2>&1
  echo "  frequency-rejected: $( [ -s slct.freq.badsnps ] && echo $(( $(wc -l < slct.freq.badsnps) - 1 )) || echo 0 )"
  echo "  === independent signals (cojo-slct) ==="
  if [ -s slct.jma.cojo ]; then cat slct.jma.cojo; else echo "  none at P<5e-8"; tail -3 slct.stdout; fi
  # 4. full-region conditioning on the lead
  echo $LEAD > cond_lead.txt
  $GCTA --bfile $PANEL --cojo-file cojo.ma --cojo-cond cond_lead.txt --out cond_lead > cond.stdout 2>&1
  echo "  === strongest residuals after conditioning on the lead ==="
  awk 'NR==1{print; next} $13!="NA" && $13!=""' cond_lead.cma.cojo 2>/dev/null | sort -k13,13g | head -4 || true
  # 5. reciprocal two-variant models
  if [ "$SEC" != "-" ]; then
    printf "%s\n%s\n" $LEAD $SEC > pair.txt; echo $SEC > cond_sec.txt
    $GCTA --bfile $PANEL --cojo-file cojo.ma --extract pair.txt --cojo-cond cond_lead.txt --out sec_given_lead > /dev/null 2>&1
    $GCTA --bfile $PANEL --cojo-file cojo.ma --extract pair.txt --cojo-cond cond_sec.txt  --out lead_given_sec > /dev/null 2>&1
    echo "  === second | lead ==="; cat sec_given_lead.cma.cojo
    echo "  === lead | second ==="; cat lead_given_sec.cma.cojo
  fi
  rm -f panel.afreq panel.log raw.ma
done
