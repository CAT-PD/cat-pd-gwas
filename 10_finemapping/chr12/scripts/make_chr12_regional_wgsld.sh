#!/usr/bin/env bash
# Chromosome 12 regional association plot (SAIGE statistics), coloured by LD with
# rs10743448 estimated in the CAT-PD WGS reference panel (4462 unrelated genome-sequenced participants).
# Window = panel coverage chr12:22,530,000-23,530,000 (GRCh38). Variants absent from the panel are grey.
set -euo pipefail
SS=/path/to/project/Post_GWAS/Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz
PANEL=/path/to/project/Post_GWAS/LD_panel/chr12_novel/LDpanel_chr12_novel_final
O=${1:-/path/to/project/Post_GWAS/finemap/chr12_regional_wgsld}; mkdir -p $O
START=22530000; END=23530000; LEAD_ID=chr12:23030918:C:G
zcat $SS | awk -F'\t' -v s=$START -v e=$END 'NR==1 || ($1==12 && $2>=s && $2<=e)' > $O/sumstats_window.tsv
echo "variants in window: $(($(wc -l < $O/sumstats_window.tsv)-1))"
grep -c -w "$LEAD_ID" ${PANEL}.bim | sed 's/^/lead in panel (1 = yes): /'
plink2 --bfile $PANEL --r2-unphased --ld-snp $LEAD_ID --ld-window-kb 1000 --ld-window 999999 --ld-window-r2 0 \
       --out $O/ld_lead --silent
echo "panel variants with r2 to lead: $(($(wc -l < $O/ld_lead.vcor)-1))"
Rscript - "$O" <<'RS'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
O <- commandArgs(TRUE)[1]
ss <- fread(file.path(O, "sumstats_window.tsv"))
ld <- fread(file.path(O, "ld_lead.vcor")); setnames(ld, sub("^#", "", names(ld)))
r2col <- intersect(c("UNPHASED_R2", "R2"), names(ld))[1]
ld <- unique(rbind(ld[, .(ID = ID_B, r2 = get(r2col))], data.table(ID = ld$ID_A[1], r2 = 1)), by = "ID")
ss[, ID := paste0("chr", variant_id)]
# also accept panel IDs with REF/ALT swapped
ss[, ID_sw := sub("^(chr[^:]+:[0-9]+):([^:]+):([^:]+)$", "\\1:\\3:\\2", ID)]
ss <- merge(ss, ld, by = "ID", all.x = TRUE)
ss <- merge(ss, ld[, .(ID_sw = ID, r2_sw = r2)], by = "ID_sw", all.x = TRUE)
ss[is.na(r2) & !is.na(r2_sw), r2 := r2_sw]
ss[, r2bin := cut(r2, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE, labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
ss[, r2bin := factor(fifelse(is.na(r2bin), "not in panel", as.character(r2bin)), levels = c("not in panel", "<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
ss[, logp := -log10(p_value)]
cols <- c("not in panel" = "grey80", "<0.2" = "#2b4c9b", "0.2-0.4" = "#7fbfdc", "0.4-0.6" = "#4daf4a", "0.6-0.8" = "#ff9f1c", "0.8-1.0" = "#e41a1c")
cat(sprintf("plotted %d variants | with panel LD %d | not in panel %d\n", nrow(ss), sum(!is.na(ss$r2)), sum(is.na(ss$r2))))
lead <- ss[rs_id == "rs10743448"]; lab <- ss[rs_id %in% c("rs10743448", "rs78334131")]
p <- ggplot(ss[order(!is.na(r2), r2)], aes(base_pair_location / 1e6, logp)) +
  geom_point(aes(fill = r2bin), shape = 21, size = 1.9, colour = "grey30", stroke = 0.2) +
  geom_point(data = lead, shape = 23, size = 4.5, fill = "purple", colour = "black") +
  geom_text(data = lab, aes(label = rs_id), size = 3.3, vjust = -1.1) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = cols, name = expression(r^2~"with rs10743448"), drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = "Chromosome 12 position (Mb, GRCh38)", y = expression(-log[10](P)),
       title = "Chromosome 12 regional association (LD from CAT-PD WGS reference panel)") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13))
ggsave(file.path(O, "chr12_regional_wgsld.png"), p, width = 10, height = 5.5, dpi = 300)
ggsave(file.path(O, "chr12_regional_wgsld.pdf"), p, width = 10, height = 5.5, device = cairo_pdf)
fwrite(ss[, .(rs_id, variant_id, base_pair_location, effect_allele, other_allele, beta, p_value, r2_with_rs10743448_wgs = r2)],
       file.path(O, "chr12_regional_wgsld_data.tsv"), sep = "\t")
cat("Saved", file.path(O, c("chr12_regional_wgsld.png", "chr12_regional_wgsld.pdf", "chr12_regional_wgsld_data.tsv")), "\n")
RS
