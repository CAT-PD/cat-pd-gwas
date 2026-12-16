#!/usr/bin/env bash
# =============================================================================
# CAT-PD chr1q32 (KCNH1 region) suggestive locus: slim supplementary follow-up
#   (1) one summary table for rs17016736 across CAT-PD analyses and external European data
#   (2) one regional association plot (GWAMA fixed effects; LD from the CAT-PD WGS panel)
# All effects are expressed for the G allele (CAT-PD risk allele).
# Usage: bash chr1q32_run_followup.sh [output_dir]
# =============================================================================
set -euo pipefail
B=/path/to/project/Post_GWAS
M=${M:-$B/GWAS_analysis/15_metal_gwama}                                   # meta-analysis (A1-aligned)
SAIGE=${SAIGE:-$B/Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz}
ATT=${ATT:-$B/GWAS_analysis/12_att/ATT_allchr_callrate95.tsv.gz}
LEONARD=${LEONARD:-/path/to/cohort_data/RISK_LOCI/NDKP/Leonard_2025.tsv}
NALLS=${NALLS:-/path/to/cohort_data/RISK_LOCI/NDKP/Nalls_2019.tsv}
PANEL=${PANEL:-$B/LD_panel/KCNH1_chr1/LDpanel_KCNH1_chr1_4462}
NALLS_POS=${NALLS_POS:-210881409}   # rs17016736 in GRCh37 (build of the NDKP Nalls file; Ensembl GRCh37)
O=${1:-$B/KCNH1_slim}; mkdir -p $O
CHR=1; POS=210708067; S=$((POS-1000000)); E=$((POS+1000000)); LEAD=chr1:210708067:C:G
echo "== extracting rows"
for t in Fixed Random; do awk -F'\t' 'NR==1 || $1 ~ /^1:210708067:/' $M/GWAMA_${t}_CAS_MDE_EUR.out > $O/gwama_${t}_lead.tsv; done
for a in CAS MDE EUR; do awk -F'\t' 'NR==1 || $1 ~ /^1:210708067:/' $M/${a}_metal_input.tsv > $O/stratum_${a}.tsv; done
zcat $SAIGE | awk -F'\t' 'NR==1 || ($1==1 && $2==210708067)' > $O/saige_lead.tsv
zcat $ATT | awk -F'\t' 'NR==1 || $1=="rs17016736"' > $O/att_lead.tsv
awk -F'\t' 'NR==1 || ($1==1 && $2==210708067)' $LEONARD > $O/leonard_lead.tsv
[ -f "$NALLS" ] && head -1 $NALLS > $O/nalls_lead.tsv && awk -F'\t' -v p=$NALLS_POS 'NR>1 && $1==1 && $2==p' $NALLS >> $O/nalls_lead.tsv || true
echo "== regional window and LD"
awk -F'\t' -v s=$S -v e=$E 'NR==1{print; next} {split($1,v,":"); if(v[1]==1 && v[2]>=s && v[2]<=e) print}' $M/GWAMA_Fixed_CAS_MDE_EUR.out > $O/gwama_fixed_window.tsv
plink2 --bfile $PANEL --r2-unphased --ld-snp $LEAD --ld-window-kb 1000 --ld-window 999999 --ld-window-r2 0 --out $O/ld_lead --silent
Rscript - "$O" <<'RS'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) }); O <- commandArgs(TRUE)[1]
z <- 1.959964; rows <- list()
add <- function(analysis, b, se, p, eaf, n, extra = "") rows[[length(rows) + 1]] <<-
  data.table(analysis, OR = exp(b), L95 = exp(b - z * se), U95 = exp(b + z * se), P = p, G_freq = eaf, N = n, note = extra)
# GWAMA (reference_allele = effect allele)
for (t in c("Fixed", "Random")) { g <- fread(file.path(O, sprintf("gwama_%s_lead.tsv", t)))
  s <- ifelse(g$reference_allele == "G", 1, -1); b <- s * log(g$OR); se <- (log(g$OR_95U) - log(g$OR_95L)) / (2 * z)
  add(sprintf("Meta-analysis, %s effects (GWAMA; CAS+MDE+EUR)", tolower(t)), b, se, g[["p-value"]],
      ifelse(s > 0, g$eaf, 1 - g$eaf), g$n_samples, sprintf("I2 = %.1f%%; heterogeneity P = %.3f; directions %s", 100 * g$i2, g[["q_p-value"]], g$effects)) }
for (a in c("CAS", "MDE", "EUR")) { x <- fread(file.path(O, sprintf("stratum_%s.tsv", a))); s <- ifelse(x$EA == "G", 1, -1)
  add(sprintf("Ancestry stratum %s (PLINK 2, unrelated)", a), s * x$BETA, x$SE, x$P, ifelse(s > 0, x$EAF, 1 - x$EAF), x$N) }
x <- fread(file.path(O, "saige_lead.tsv")); s <- ifelse(x$effect_allele == "G", 1, -1)
add("Pooled SAIGE (full cohort)", s * x$beta, x$standard_error, x$p_value, ifelse(s > 0, x$effect_allele_frequency, 1 - x$effect_allele_frequency), x$n)
x <- fread(file.path(O, "att_lead.tsv")); if (nrow(x)) add("Pooled ATT (unrelated; admix-kit, ALT = G)", x$G_BETA, x$G_SE, x$P, NA, x$N)
x <- fread(file.path(O, "leonard_lead.tsv")); s <- ifelse(x$effect_allele == "G", 1, -1)
add("Leonard et al. 2025, cross-European meta-analysis", s * x$beta, x$standard_error, x$p_value, ifelse(s > 0, x$effect_allele_frequency, 1 - x$effect_allele_frequency), NA, sprintf("%d datasets", x$N_datasets))
if (file.exists(file.path(O, "nalls_lead.tsv"))) { x <- fread(file.path(O, "nalls_lead.tsv"))
  if (nrow(x) && all(c("effect_allele", "beta", "standard_error", "p_value") %in% names(x))) { s <- ifelse(x$effect_allele == "G", 1, -1)
    add("Nalls et al. 2019, European meta-analysis", s * x$beta, x$standard_error, x$p_value,
        if ("effect_allele_frequency" %in% names(x)) ifelse(s > 0, x$effect_allele_frequency, 1 - x$effect_allele_frequency) else NA,
        if (all(c("N_cases", "N_controls") %in% names(x))) x$N_cases + x$N_controls else NA,
        if ("N_cases" %in% names(x)) sprintf("%d cases, %d controls; GRCh37 position", x$N_cases, x$N_controls) else "GRCh37 position") } }
tab <- rbindlist(rows)
tab[, `95% CI` := sprintf("%.2f-%.2f", L95, U95)][, OR := round(OR, 3)][, P := signif(P, 3)][, G_freq := round(G_freq, 3)]
tab <- tab[, .(analysis, OR, `95% CI`, P, G_allele_frequency = G_freq, N, note)]
print(tab); fwrite(tab, file.path(O, "KCNH1_rs17016736_summary_table.tsv"), sep = "\t")
# regional plot
g <- fread(file.path(O, "gwama_fixed_window.tsv")); g[, c("chr", "pos") := tstrsplit(rs_number, ":", keep = 1:2, type.convert = TRUE)]
ld <- fread(file.path(O, "ld_lead.vcor")); setnames(ld, sub("^#", "", names(ld))); r2c <- intersect(c("UNPHASED_R2", "R2"), names(ld))[1]
ld <- unique(rbind(ld[, .(ID = ID_B, r2 = get(r2c))], data.table(ID = ld$ID_A[1], r2 = 1)), by = "ID")
g[, ID := paste0("chr", rs_number)][, ID_sw := sub("^(chr[^:]+:[0-9]+):([^:]+):([^:]+)$", "\\1:\\3:\\2", ID)]
g <- merge(g, ld, by = "ID", all.x = TRUE); g <- merge(g, ld[, .(ID_sw = ID, r2s = r2)], by = "ID_sw", all.x = TRUE); g[is.na(r2) & !is.na(r2s), r2 := r2s]
g[, bin := cut(r2, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE, labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
g[, bin := factor(fifelse(is.na(bin), "not in panel", as.character(bin)), levels = c("not in panel", "<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
g[, logp := -log10(`p-value`)]; lead <- g[pos == 210708067]
cols <- c("not in panel" = "grey80", "<0.2" = "#2b4c9b", "0.2-0.4" = "#7fbfdc", "0.4-0.6" = "#4daf4a", "0.6-0.8" = "#ff9f1c", "0.8-1.0" = "#e41a1c")
p <- ggplot(g[order(!is.na(r2), r2)], aes(pos / 1e6, logp)) + geom_point(aes(fill = bin), shape = 21, size = 1.9, colour = "grey30", stroke = 0.2) +
  geom_point(data = lead, shape = 23, size = 4.5, fill = "purple") + geom_text(data = lead, label = "rs17016736", vjust = -1.2, size = 3.3) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = cols, name = expression(r^2~"with rs17016736"), drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = "Chromosome 1 position (Mb, GRCh38)", y = expression(-log[10](P)), title = "Chromosome 1q32 regional association (fixed-effects meta-analysis)") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13))
ggsave(file.path(O, "KCNH1_regional.png"), p, width = 10, height = 5.5, dpi = 300); ggsave(file.path(O, "KCNH1_regional.pdf"), p, width = 10, height = 5.5, device = cairo_pdf)
cat(sprintf("plotted %d variants | with panel LD %d\nSaved table and plot in %s\n", nrow(g), sum(!is.na(g$r2)), O))
RS
