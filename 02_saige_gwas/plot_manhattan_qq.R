suppressPackageStartupMessages(library(data.table))
f   <- "/path/to/project/Post_GWAS/Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz"
out <- "/path/to/project/Post_GWAS/GWAS_analysis/SAIGE_STEP2/merged/SAIGE_manhattan_qq.png"
d <- fread(cmd = paste("zcat", f), select = c("chromosome","base_pair_location","p_value"))
setnames(d, c("chr","pos","p")); d <- d[is.finite(p) & p > 0]
lam <- median(qchisq(d$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
# QQ data (all variants; keep top points + a thinned rest for plotting)
obs <- -log10(sort(d$p)); n <- length(obs); expd <- -log10(ppoints(n))
# QQ: every variant is plotted; points that coincide at the plotted resolution (0.002 -log10 units) are drawn once
keep <- which(!duplicated(data.table(round(expd * 500), round(obs * 500))))
# Manhattan: keep all P<1e-3, 5% of the rest
m <- d[order(chr, pos)]   # all variants (no thinning by P)
len <- m[, .(len = max(pos)), by = chr][order(chr)][, off := c(0, cumsum(as.numeric(len))[-.N])]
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
png(out, width = 3000, height = 1000, res = 160)
layout(matrix(1:2, 1), widths = c(3.2, 1))
par(mar = c(4.5, 4.5, 3, 1))
plot(m$x, m$y, pch = 20, cex = 0.45, col = ifelse(m$chr %% 2 == 1, "#2c7fb8", "#7fcdbb"),
     xaxt = "n", xlab = "Chromosome", ylab = expression(-log[10](P)),
     ylim = c(0, max(10, max(m$y) + 0.8)), main = "CAT-PD SAIGE")
axis(1, at = mid$mid, labels = mid$chr, cex.axis = 0.75)
abline(h = -log10(5e-8), col = "red", lty = 2); abline(h = -log10(1e-6), col = "grey50", lty = 3)
for (lab in list(c(4, 89704960, "SNCA"), c(12, 23030918, "chr12 rs10743448"))) {
  r <- m[chr == as.integer(lab[1]) & abs(pos - as.integer(lab[2])) < 5e5][which.max(y)]
  if (nrow(r)) text(r$x, r$y + 0.4, lab[3], cex = 0.8, font = 3)
}
plot(expd[keep], obs[keep], pch = 20, cex = 0.5, col = "#2c7fb8",
     xlab = expression(Expected~-log[10](P)), ylab = expression(Observed~-log[10](P)),
     main = sprintf("QQ  (lambda = %.3f)", lam))
abline(0, 1, col = "red", lty = 2)
dev.off(); cat("Saved:", out, "\nlambda =", round(lam, 3), "\n")
