#!/usr/bin/env bash
# =============================================================================
# CAT-PD chromosome 21 (21q11.2, 16.79 Mb) suggestive signal: slim supplementary follow-up
# (same scope as the chr1q32/KCNH1 follow-up)
#   (1) one summary table for rs67030148 across CAT-PD analyses and European data (Leonard 2025; Nalls 2019)
#   (2) one regional association plot (ATT, the analysis with the strongest signal; in-sample LD)
# Effects are expressed for the G allele (CAT-PD risk allele; the ALT allele C is protective).
# Usage: bash chr21_run_followup.sh [output_dir]
# =============================================================================
set -euo pipefail
B=/path/to/project/Post_GWAS
NEW=${NEW:-/path/to/project/summary_statistics}            # GWAS-Catalog exports (ALT = effect)
M=${M:-$B/GWAS_analysis/15_metal_gwama}                                   # stratum inputs + GWAMA outputs (A1-aligned)
LEONARD=${LEONARD:-/path/to/cohort_data/RISK_LOCI/NDKP/Leonard_2025.tsv}
NALLS=${NALLS:-/path/to/cohort_data/RISK_LOCI/NDKP/Nalls_2019.tsv}
PFILE=${PFILE:-/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS/chr21.unrelated}
RS=rs67030148; CHR=21; POS=16786798; RISK=G; S=$((POS-1000000)); E=$((POS+1000000))
O=${1:-$B/chr21_slim}; mkdir -p $O
# GRCh37 position (build of the NDKP Nalls file) from Ensembl, unless supplied
NALLS_POS=${NALLS_POS:-$(curl -s "https://grch37.rest.ensembl.org/variation/human/$RS?content-type=application/json" | grep -o '"start":[0-9]*' | head -1 | cut -d: -f2)}
echo "== $RS: GRCh38 $CHR:$POS | GRCh37 (for Nalls) ${NALLS_POS:-unavailable}"
echo "== extracting rows"
for t in Fixed Random; do awk -F'\t' -v k="^$CHR:$POS:" 'NR==1 || $1 ~ k' $M/GWAMA_${t}_CAS_MDE_EUR.out > $O/gwama_${t}_lead.tsv; done
for a in CAS MDE EUR; do awk -F'\t' -v k="^$CHR:$POS:" 'NR==1 || $1 ~ k' $M/${a}_metal_input.tsv > $O/stratum_${a}.tsv; done
zcat $NEW/CATPD_SAIGE.GWASCatalog.tsv.gz | awk -F'\t' -v c=$CHR -v p=$POS 'NR==1 || ($1==c && $2==p)' > $O/saige_lead.tsv
zcat $NEW/CATPD_ATT.GWASCatalog.tsv.gz | awk -F'\t' -v c=$CHR -v p=$POS 'NR==1 || ($1==c && $2==p)' > $O/att_lead.tsv
awk -F'\t' -v c=$CHR -v p=$POS 'NR==1 || ($1==c && $2==p)' $LEONARD > $O/leonard_lead.tsv
if [ -n "${NALLS_POS:-}" ] && [ -f "$NALLS" ]; then awk -F'\t' -v c=$CHR -v p=$NALLS_POS 'NR==1 || ($1==c && $2==p)' $NALLS > $O/nalls_lead.tsv; fi
echo "== regional window (ATT) and in-sample LD (unrelated participants)"
zcat $NEW/CATPD_ATT.GWASCatalog.tsv.gz | awk -F'\t' -v c=$CHR -v s=$S -v e=$E 'NR==1 || ($1==c && $2>=s && $2<=e)' > $O/att_window.tsv
plink2 --pfile $PFILE --r2-unphased --ld-snp $RS --ld-window-kb 1000 --ld-window 999999 --ld-window-r2 0 --out $O/ld_lead --silent
Rscript - "$O" "$RISK" "$RS" "$POS" <<'RS'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE); O <- a[1]; RISK <- a[2]; RSID <- a[3]; LPOS <- as.integer(a[4])
z <- 1.959964; rows <- list()
add <- function(analysis, b, se, p, f, n, extra = "") rows[[length(rows) + 1]] <<-
  data.table(analysis, OR = exp(b), L95 = exp(b - z * se), U95 = exp(b + z * se), P = p, risk_allele_frequency = f, N = n, note = extra)
orient <- function(ea, b, f) { s <- ifelse(ea == RISK, 1, -1); list(b = s * b, f = if (all(is.na(f))) NA_real_ else ifelse(s > 0, f, 1 - f)) }
for (t in c("Fixed", "Random")) { g <- fread(file.path(O, sprintf("gwama_%s_lead.tsv", t)))
  if (nrow(g)) { o <- orient(g$reference_allele, log(g$OR), g$eaf); se <- (log(g$OR_95U) - log(g$OR_95L)) / (2 * z)
    add(sprintf("Meta-analysis, %s effects (GWAMA; CAS+MDE+EUR)", tolower(t)), o$b, se, g[["p-value"]], o$f, g$n_samples,
        sprintf("I2 = %.1f%%; heterogeneity P = %.3f; directions %s (for %s)", 100 * g$i2, g[["q_p-value"]], g$effects, g$reference_allele)) } }
for (s in c("CAS", "MDE", "EUR")) { x <- fread(file.path(O, sprintf("stratum_%s.tsv", s)))
  if (nrow(x)) { o <- orient(x$EA, x$BETA, x$EAF); add(sprintf("Ancestry stratum %s (PLINK 2, unrelated)", s), o$b, x$SE, x$P, o$f, x$N) }
  else add(sprintf("Ancestry stratum %s (PLINK 2, unrelated)", s), NA, NA, NA, NA, NA, "not tested in stratum (MAF<0.05 or QC)") }
for (k in list(c("saige_lead.tsv", "Pooled SAIGE (full cohort)"), c("att_lead.tsv", "Pooled ATT (unrelated participants)"))) {
  x <- fread(file.path(O, k[1])); if (nrow(x)) { o <- orient(x$effect_allele, x$beta, x$effect_allele_frequency)
    add(k[2], o$b, x$standard_error, x$p_value, o$f, x$n) } }
x <- fread(file.path(O, "leonard_lead.tsv"))
if (nrow(x)) { o <- orient(x$effect_allele, x$beta, x$effect_allele_frequency)
  add("Leonard et al. 2025, cross-European meta-analysis", o$b, x$standard_error, x$p_value, o$f, NA, sprintf("%d datasets", x$N_datasets)) } else
  add("Leonard et al. 2025, cross-European meta-analysis", NA, NA, NA, NA, NA, "variant not in summary statistics")
if (file.exists(file.path(O, "nalls_lead.tsv"))) { x <- fread(file.path(O, "nalls_lead.tsv"))
  if (nrow(x)) { o <- orient(x$effect_allele, x$beta, if ("effect_allele_frequency" %in% names(x)) x$effect_allele_frequency else NA)
    add("Nalls et al. 2019, European meta-analysis", o$b, x$standard_error, x$p_value, o$f,
        if (all(c("N_cases", "N_controls") %in% names(x))) x$N_cases + x$N_controls else NA,
        if ("N_cases" %in% names(x)) sprintf("%d cases, %d controls; GRCh37 position", x$N_cases, x$N_controls) else "GRCh37 position") } else
    add("Nalls et al. 2019, European meta-analysis", NA, NA, NA, NA, NA, "variant not in summary statistics") }
tab <- rbindlist(rows)
tab[, `95% CI` := ifelse(is.na(L95), "", sprintf("%.2f-%.2f", L95, U95))][, OR := round(OR, 3)][, P := signif(P, 3)][, risk_allele_frequency := round(risk_allele_frequency, 3)]
tab <- tab[, .(analysis, OR, `95% CI`, P, risk_allele_frequency, N, note)]
setnames(tab, c("OR", "risk_allele_frequency"), c(sprintf("OR (%s allele)", RISK), sprintf("%s_allele_frequency", RISK)))
print(tab); fwrite(tab, file.path(O, sprintf("chr21_%s_summary_table.tsv", RSID)), sep = "\t")
# regional plot (ATT; LD with the lead in the 5998 unrelated participants)
g <- fread(file.path(O, "att_window.tsv"))
ld <- fread(file.path(O, "ld_lead.vcor")); setnames(ld, sub("^#", "", names(ld))); r2c <- intersect(c("UNPHASED_R2", "R2"), names(ld))[1]
ld <- unique(rbind(ld[, .(rsid = ID_B, r2 = get(r2c))], data.table(rsid = RSID, r2 = 1)), by = "rsid")
g <- merge(g, ld, by = "rsid", all.x = TRUE)
g[, bin := cut(r2, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE, labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
g[, bin := factor(fifelse(is.na(bin), "not available", as.character(bin)), levels = c("not available", "<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
g[, logp := -log10(p_value)]; lead <- g[base_pair_location == LPOS]
cols <- c("not available" = "grey80", "<0.2" = "#2b4c9b", "0.2-0.4" = "#7fbfdc", "0.4-0.6" = "#4daf4a", "0.6-0.8" = "#ff9f1c", "0.8-1.0" = "#e41a1c")
p <- ggplot(g[order(!is.na(r2), r2)], aes(base_pair_location / 1e6, logp)) + geom_point(aes(fill = bin), shape = 21, size = 1.9, colour = "grey30", stroke = 0.2) +
  geom_point(data = lead, shape = 23, size = 4.5, fill = "purple") + geom_text(data = lead, label = RSID, vjust = -1.2, size = 3.3) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = cols, name = bquote(r^2~"with"~.(RSID)), drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = "Chromosome 21 position (Mb, GRCh38)", y = expression(-log[10](P)), title = "Chromosome 21 regional association (ATT)") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13))
ggsave(file.path(O, "chr21_regional.png"), p, width = 10, height = 5.5, dpi = 300); ggsave(file.path(O, "chr21_regional.pdf"), p, width = 10, height = 5.5, device = cairo_pdf)
cat(sprintf("plotted %d variants | with LD %d\nSaved table and plot in %s\n", nrow(g), sum(!is.na(g$r2)), O))
RS
