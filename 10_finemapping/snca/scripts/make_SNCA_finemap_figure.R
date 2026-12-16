#!/usr/bin/env Rscript
# SNCA regional association + SuSiE PIP figure (in-sample LD fine-mapping)
# Usage: Rscript make_SNCA_finemap_figure.R <public_dir> <out_prefix> [gene_start] [gene_end]
#   public_dir : .../SNCA_run/public
#   out_prefix : e.g. .../SNCA_run/public/SNCA_finemap_figure
# r2 colouring uses the signed in-sample covariate-residualised LD (the LD used for fine-mapping).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE); pub <- a[1]; out <- a[2]
gs <- if (length(a) >= 3) as.numeric(a[3]) else 89700345     # SNCA, GRCh38 (approx.; check annotation)
ge <- if (length(a) >= 4) as.numeric(a[4]) else 89838315
LEAD <- "rs356182"; LEAD_B <- "rs28412513"

pip <- fread(file.path(pub, "SNCA_susie_pip.tsv"))[model == "primary: residualised exact-sample LD"]
pip[, pos := as.integer(tstrsplit(variant_id, ":", keep = 2)[[1]])]
va  <- fread(file.path(pub, "SNCA_exact_sample_variant_audit.tsv"))
stopifnot(identical(va$variant_id, pip$variant_id))
R <- as.matrix(fread(file.path(pub, "SNCA_exact_sample_covariate_residualised_signed_ld.tsv"), header = FALSE))
iA <- match(LEAD, pip$rs_id); iB <- match(LEAD_B, pip$rs_id); stopifnot(!is.na(iA), !is.na(iB))
pip[, `:=`(r2A = R[, iA]^2, r2B = R[, iB]^2, logp = -log10(p_value))]
rm(R); invisible(gc())
pip[, r2bin := cut(r2A, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE,
                   labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))]
pip[, grp := fifelse(rs_id == LEAD, "rs356182 (lead)", fifelse(r2B >= 0.8, "Group B (r2 >= 0.8 with rs28412513)", "Other"))]
cols <- c("<0.2" = "#2b4c9b", "0.2-0.4" = "#7fbfdc", "0.4-0.6" = "#4daf4a", "0.6-0.8" = "#ff9f1c", "0.8-1.0" = "#e41a1c")
mb <- function(x) x / 1e6
xl <- if (length(a) >= 6) as.numeric(a[5:6]) / 1e6 else range(mb(pip$pos))
cat(sprintf("variants %d | lead %s r2 with %s = %.3f | group B size %d\n",
            nrow(pip), LEAD, LEAD_B, pip$r2A[iB], sum(pip$grp == "Group B (r2 >= 0.8 with rs28412513)")))

base <- theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13))
pA <- ggplot(pip[order(r2A)], aes(mb(pos), logp)) +
  geom_point(aes(fill = r2bin, shape = grp == "Group B (r2 >= 0.8 with rs28412513)"), size = 1.8, colour = "grey25", stroke = 0.2) +
  geom_point(data = pip[iA], shape = 23, size = 4, fill = "purple", colour = "black") +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "grey50") +
  annotate("text", x = mb(pip$pos[iA]), y = pip$logp[iA] + 0.9, label = LEAD, hjust = 1.15, size = 3.5) +
  annotate("text", x = mb(pip$pos[iB]), y = pip$logp[iB] + 0.3, label = paste0(LEAD_B, " (group B)"), hjust = -0.15, size = 3.5) +
  scale_fill_manual(values = cols, name = expression(r^2~"with rs356182"), drop = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), labels = c("Other", "Group B"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3))) +
  coord_cartesian(xlim = xl) + labs(x = NULL, y = expression(-log[10](P)), title = "SNCA regional association") + base
pG <- ggplot() + annotate("segment", x = mb(gs), xend = mb(ge), y = 0, yend = 0, linewidth = 3, colour = "grey30") +
  annotate("text", x = mb((gs + ge) / 2), y = 0.6, label = "SNCA (\u2190 minus strand)", fontface = "italic", size = 3.5) +
  coord_cartesian(xlim = xl, ylim = c(-0.6, 1.2)) + theme_void()
pB <- ggplot(pip, aes(mb(pos), pip)) +
  geom_point(aes(fill = r2bin, shape = grp == "Group B (r2 >= 0.8 with rs28412513)"), size = 1.8, colour = "grey25", stroke = 0.2, show.legend = FALSE) +
  geom_point(data = pip[iA], shape = 23, size = 4, fill = "purple", colour = "black") +
  scale_fill_manual(values = cols, drop = FALSE) + scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24)) +
  coord_cartesian(xlim = xl) +
  labs(x = "Chromosome 4 position (Mb, GRCh38)", y = "Posterior inclusion probability",
       title = "SuSiE-RSS (in-sample LD, L = 10): no 95% credible set met the purity threshold") + base
fig <- pA / pG / pB + plot_layout(heights = c(3, 0.4, 2)) + plot_annotation(tag_levels = list(c("A", "", "B")))
ggsave(paste0(out, ".png"), fig, width = 10, height = 8.5, dpi = 300)
ggsave(paste0(out, ".pdf"), fig, width = 10, height = 8.5, device = cairo_pdf)
fwrite(pip[, .(rs_id, variant_id, pos, z, p_value, pip, r2_with_rs356182 = round(r2A, 4), r2_with_rs28412513 = round(r2B, 4), group = grp)],
       paste0(out, "_data.tsv"), sep = "\t")
cat("Saved", paste0(out, c(".png", ".pdf", "_data.tsv")), "\n")
