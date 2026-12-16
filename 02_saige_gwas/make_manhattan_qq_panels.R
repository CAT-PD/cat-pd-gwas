#!/usr/bin/env Rscript
# Figure panels: genome-wide Manhattan + QQ plot for one association analysis.
# Usage: Rscript make_manhattan_qq_panels.R <format: saige|att> <sumstats.gz> <panel letter> <title> <out_prefix> [pvar_dir]
#   saige: GWAS-Catalog export (chromosome, base_pair_location, p_value, rs_id)
#   att:   admix-kit ATT output (snp, P[, CHR]); positions taken from <pvar_dir>/chr{N}.unrelated.pvar
# Writes <out_prefix>.png/.pdf, <out_prefix>_lambda.txt and <out_prefix>_loci.tsv (independent loci, P<5e-8, 1 Mb).
suppressPackageStartupMessages(library(data.table))

# read command line args
args <- commandArgs(TRUE); fmt <- args[1]; f <- args[2]; tag <- args[3]; ttl <- args[4]; out <- args[5]


pvar_dir <- if (length(args) >= 6) args[6] else "/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS"

if (fmt %in% c("saige", "gwascat")) {   # GWAS Catalog format; identifier column rs_id, rsid or variant_id
  idc <- intersect(c("rs_id", "rsid", "variant_id"), names(fread(cmd = paste("zcat", f), nrows = 0)))[1]
  sumstats <- fread(cmd = paste("zcat", f), select = c("chromosome", "base_pair_location", "p_value", idc))
  setnames(sumstats, c("chr", "pos", "p", "id"))
} else {
  sumstats <- fread(cmd = paste("zcat", f)); nm <- names(sumstats)
  pc <- intersect(c("P", "p", "p_value"), nm)[1]; ic <- intersect(c("snp", "SNP", "ID", "variant_id"), nm)[1]
  pos_cols <- intersect(c("POS", "pos", "BP", "base_pair_location"), nm)
  if (length(pos_cols)) {
    cc <- intersect(c("CHR", "chr", "chromosome", "#CHROM"), nm)[1]
    sumstats <- sumstats[, .(chr = get(cc), pos = get(pos_cols[1]), p = get(pc), id = get(ic))]
  } else {
    pv <- rbindlist(lapply(1:22, function(k) {
      x <- fread(file.path(pvar_dir, sprintf("chr%d.unrelated.pvar", k)), select = 1:3, skip = "#CHROM")
      setnames(x, c("chr", "pos", "id")); x[, chr := k]; x }))
    sumstats <- merge(sumstats[, .(id = get(ic), p = get(pc))], unique(pv, by = "id"), by = "id")
    cat("ATT variants with positions:", nrow(sumstats), "\n")
  }
}
sumstats[, chr := as.integer(sub("^chr", "", chr))]; sumstats <- sumstats[is.finite(p) & p > 0 & chr %in% 1:22]
lam <- median(qchisq(sumstats$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)

# independent loci: greedy 1 Mb clumping on P
s <- sumstats[p < 5e-8][order(p)]; loci <- s[0]
while (nrow(s)) { top <- s[1]; loci <- rbind(loci, top); s <- s[!(chr == top$chr & abs(pos - top$pos) < 1e6)] }
fwrite(loci[, .(chr, pos, id, p)], paste0(out, "_loci.tsv"), sep = "\t")
writeLines(sprintf("lambda_GC\t%.4f\nvariants\t%d\ngenome_wide_loci\t%d", lam, nrow(sumstats), nrow(loci)), paste0(out, "_lambda.txt"))
obs <- -log10(sort(sumstats$p)); n <- length(obs); expd <- -log10(ppoints(n))
# QQ: every variant is plotted; points that coincide at the plotted resolution (0.002 -log10 units) are drawn once
keep <- which(!duplicated(data.table(round(expd * 500), round(obs * 500))))
m <- sumstats[order(chr, pos)]   # all variants (no thinning by P)
len <- sumstats[, .(len = max(pos)), by = chr][order(chr)][, off := c(0, cumsum(as.numeric(len))[-.N])]
m <- merge(m, len[, .(chr, off)], by = "chr"); m[, `:=`(x = pos + off, y = -log10(p))]
# Display de-duplication (not thinning): every variant is kept unless another point of the same chromosome
# falls in the same plotting cell (genome width / NX, y-range / NY), where it would be drawn on the same pixel.
# Applied uniformly across all P values, so the density of points is continuous (no step at any P threshold).
dedup <- function(m, nx, ny) { yr <- max(10, max(m$y) + 1); gw <- max(m$x)
  m[!duplicated(data.table(m$chr, round(m$x / (gw / nx)), round(m$y / (yr / ny))))] }
m_all <- m; m_png <- dedup(m_all, 13200, 4000); m_pdf <- dedup(m_all, 3300, 1000)
cat(sprintf("variants %d | plotted points PNG %d, PDF %d\n", nrow(m_all), nrow(m_png), nrow(m_pdf)))
m <- m_png
mid <- m[, .(mid = (min(x) + max(x)) / 2), by = chr]
labs <- list(c(4, 89704960, "SNCA"), c(12, 23030918, "LINC02955"))
ymax <- max(10, max(m$y) + 1)
draw <- function() {
  layout(matrix(1:2, 1), widths = c(3.3, 1)); par(mar = c(3.6, 4.6, 2.6, 1), las = 1, cex.axis = 0.85, mgp = c(2.4, 0.6, 0))
  plot(m$x, m$y, pch = 20, cex = 0.42, col = ifelse(m$chr %% 2 == 1, "#2c5f8a", "#8fb7d4"), xaxt = "n", bty = "l",
       xlab = "Chromosome", ylab = expression(-log[10](italic(P))), ylim = c(0, ymax), xaxs = "i")
  mtext(mid$chr, side = 1, at = mid$mid, line = 0.25, cex = ifelse(mid$chr >= 19, 0.5, 0.62))
  abline(h = -log10(5e-8), col = "#c0392b", lty = 2, lwd = 1.1); abline(h = -log10(1e-6), col = "grey55", lty = 3)
  for (lab in labs) { r <- m[chr == as.integer(lab[1]) & abs(pos - as.integer(lab[2])) < 5e5][which.max(y)]
    if (nrow(r) && r$y > 5) text(r$x, r$y + 0.45, lab[3], cex = 0.8, font = 3) }
  mtext(tag, side = 3, adj = -0.06, line = 0.8, font = 2, cex = 1.6); mtext(ttl, side = 3, adj = 0, line = 0.6, font = 2, cex = 1)
  par(mar = c(3.6, 4.3, 2.6, 1), mgp = c(2.4, 0.6, 0))
  plot(expd[keep], obs[keep], pch = 20, cex = 0.5, col = "#2c5f8a", bty = "l", ylim = c(0, ymax),
       xlab = expression(Expected~-log[10](italic(P))), ylab = expression(Observed~-log[10](italic(P))))
  abline(0, 1, col = "#c0392b", lty = 2); legend("topleft", bty = "n", legend = bquote(lambda[GC] == .(sprintf("%.3f", lam))), cex = 0.95)
}
png(paste0(out, ".png"), width = 3300, height = 1050, res = 300); draw(); invisible(dev.off())
if (Sys.getenv("HIRES") == "1") { png(paste0(out, "_600dpi.png"), width = 6600, height = 2100, res = 600); draw(); invisible(dev.off()) }
m <- m_pdf; pdf(paste0(out, ".pdf"), width = 11, height = 3.5); draw(); invisible(dev.off())
cat(sprintf("Saved %s.png/.pdf | lambda %.3f | variants %d | GW loci %d\n", out, lam, nrow(sumstats), nrow(loci))); print(loci)
