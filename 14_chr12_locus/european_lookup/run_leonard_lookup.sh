#!/usr/bin/env bash
# =============================================================================
# CAT-PD chromosome 12 locus: look-up in the Leonard et al. (2025) cross-European
# PD meta-analysis (NDKP release; GRCh38), with SNCA variants as positive controls.
# Usage: bash run_leonard_lookup.sh [output_dir]
# =============================================================================
set -euo pipefail
L=${LEONARD_SUMSTATS:-/path/to/cohort_data/RISK_LOCI/NDKP/Leonard_2025.tsv}
C=${CATPD_SUMSTATS:-/path/to/project/Post_GWAS/Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz}
W=${1:-/path/to/project/Post_GWAS/leonard_lookup}; mkdir -p $W
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
cp $SCRIPT_DIR/targets.txt $W/targets.txt
echo "Leonard file: $L"; echo "CAT-PD file:  $C"
# build check: rs356182 is at 89,704,960 in GRCh38 (90,626,111 in GRCh37)
n38=$(awk -F'\t' '$1==4 && $2==89704960' $L | wc -l)
[ "$n38" -ge 1 ] || { echo "ERROR: Leonard file does not appear to be GRCh38"; exit 1; }
echo "build check: GRCh38 confirmed (rs356182 found at chr4:89704960)"
awk -F'\t' 'NR==FNR{k[$1":"$2]=$3; next} FNR==1 || (($1":"$2) in k)' $W/targets.txt $L > $W/leonard_rows.tsv
zcat $C | awk -F'\t' 'NR==FNR{k[$1":"$2]=$3; next} FNR==1 || (($1":"$2) in k)' $W/targets.txt - > $W/catpd_rows.tsv
Rscript - "$W" <<'RS'
suppressPackageStartupMessages(library(data.table)); W <- commandArgs(TRUE)[1]
t <- fread(file.path(W,"targets.txt"), header=FALSE, col.names=c("chr","pos","rs","role"))
c <- fread(file.path(W,"catpd_rows.tsv")); l <- fread(file.path(W,"leonard_rows.tsv"))
setnames(l, c("base_pair_position","effect_allele","other_allele","effect_allele_frequency","beta","standard_error","p_value"),
            c("pos","l_ea","l_oa","l_eaf","l_beta","l_se","l_p"))
# CAT-PD: beta refers to effect_allele (GWAS Catalog export). Risk allele = allele with positive CAT-PD beta.
c <- c[, .(pos = base_pair_location, rs = rs_id, c_ea = effect_allele, c_oa = other_allele, c_beta = beta, c_se = standard_error, c_p = p_value, c_eaf = effect_allele_frequency)]
c[, risk := ifelse(c_beta > 0, c_ea, c_oa)][, `:=`(c_b = abs(c_beta), c_raf = ifelse(c_beta > 0, c_eaf, 1 - c_eaf))]
m <- merge(c, l[, .(pos, l_ea, l_oa, l_eaf, l_beta, l_se, l_p, N_datasets)], by = "pos", all.x = TRUE)
m[, alleles_match := (l_ea == c_ea & l_oa == c_oa) | (l_ea == c_oa & l_oa == c_ea)]
m[, l_b := ifelse(l_ea == risk, l_beta, -l_beta)][, l_raf := ifelse(l_ea == risk, l_eaf, 1 - l_eaf)]
m[alleles_match == FALSE | is.na(alleles_match), `:=`(l_b = NA, l_raf = NA)]
m[, het_z := (c_b - l_b) / sqrt(c_se^2 + l_se^2)][, het_p := 2 * pnorm(-abs(het_z))]
m <- merge(m, t[, .(rs, role)], by = "rs")
out <- m[, .(rs, role, risk_allele = risk,
             CATPD_OR = round(exp(c_b), 3), CATPD_95CI = sprintf("%.3f-%.3f", exp(c_b - 1.96*c_se), exp(c_b + 1.96*c_se)),
             CATPD_P = signif(c_p, 3), CATPD_RAF = round(c_raf, 3),
             Leonard_OR = round(exp(l_b), 3), Leonard_95CI = sprintf("%.3f-%.3f", exp(l_b - 1.96*l_se), exp(l_b + 1.96*l_se)),
             Leonard_P = signif(l_p, 3), Leonard_RAF = round(l_raf, 3), N_datasets,
             heterogeneity_P = signif(het_p, 3), alleles_match)]
out <- out[match(t$rs, rs)]
print(out); fwrite(out, file.path(W, "leonard_vs_catpd.tsv"), sep = "\t")
cat("\nWritten:", file.path(W, "leonard_vs_catpd.tsv"), "\n")
RS
