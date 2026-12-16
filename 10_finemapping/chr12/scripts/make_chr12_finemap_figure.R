#!/usr/bin/env Rscript
# Chromosome 12 regional association + SuSiE PIP figure (in-sample LD fine-mapping)
# Uses only public outputs (chr12_susie_pip.tsv), so it also runs from the deposit.
# Usage: Rscript make_chr12_finemap_figure.R <public_or_results_dir> <out_prefix>
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE); pub <- a[1]; out <- a[2]
LEAD <- "rs10743448"
pip <- fread(file.path(pub, "chr12_susie_pip.tsv"))[model == "primary: residualised exact-sample LD"]
pip[, pos := as.integer(tstrsplit(variant_id, ":", keep = 2)[[1]])]
pip[, logp := -log10(p_value)]
pip[, r2bin := cut(r2_with_lead, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE,
                   labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
pip[, in_cs := !is.na(cs)]
iL <- match(LEAD, pip$rs_id); stopifnot(!is.na(iL))
cols <- c("<0.2" = "#2b4c9b", "0.2-0.4" = "#7fbfdc", "0.4-0.6" = "#4daf4a", "0.6-0.8" = "#ff9f1c", "0.8-1.0" = "#e41a1c")
mb <- function(x) x / 1e6
lab <- pip[in_cs == TRUE]
cat(sprintf("variants %d | credible-set variants: %s\n", nrow(pip), paste(pip[in_cs == TRUE, sprintf("%s (PIP %.3f)", rs_id, pip)], collapse = ", ")))
base <- theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13))
pA <- ggplot(pip[order(r2_with_lead)], aes(mb(pos), logp)) +
  geom_point(aes(fill = r2bin, shape = in_cs), size = 2.2, colour = "grey25", stroke = 0.25) +
  geom_point(data = pip[iL], shape = 23, size = 4.5, fill = "purple", colour = "black") +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "grey50") +
  geom_text(data = lab, aes(label = rs_id), size = 3.2, vjust = -1.1) +
  scale_fill_manual(values = cols, name = expression(r^2~"with rs10743448"), drop = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), labels = c("Other", "95% credible set"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = NULL, y = expression(-log[10](P)), title = "Chromosome 12 regional association") + base
pB <- ggplot(pip, aes(mb(pos), pip)) +
  geom_point(aes(fill = r2bin, shape = in_cs), size = 2.2, colour = "grey25", stroke = 0.25, show.legend = FALSE) +
  geom_point(data = pip[iL], shape = 23, size = 4.5, fill = "purple", colour = "black") +
  geom_text(data = pip[in_cs == TRUE], aes(label = sprintf("%s\nPIP %.2f", rs_id, pip)), size = 3, hjust = -0.15, lineheight = 0.9) +
  scale_fill_manual(values = cols, drop = FALSE) + scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24)) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Chromosome 12 position (Mb, GRCh38)", y = "Posterior inclusion probability",
       title = "SuSiE-RSS (in-sample LD, L = 10): one 95% credible set (2 variants)") + base
fig <- pA / pB + plot_layout(heights = c(3, 2)) + plot_annotation(tag_levels = "A")
ggsave(paste0(out, ".png"), fig, width = 10, height = 8, dpi = 300)
ggsave(paste0(out, ".pdf"), fig, width = 10, height = 8, device = cairo_pdf)
fwrite(pip[, .(rs_id, variant_id, pos, z, p_value, pip, r2_with_rs10743448 = r2_with_lead, credible_set = cs)],
       paste0(out, "_data.tsv"), sep = "\t")
cat("Saved", paste0(out, c(".png", ".pdf", "_data.tsv")), "\n")
