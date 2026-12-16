# Manhattan + QQ (with lambda) for the meta-analyses
suppressPackageStartupMessages(library(data.table))
W   <- "/path/to/project/Post_GWAS/GWAS_analysis/15_metal_gwama"
OUT <- file.path(W, "plots"); dir.create(OUT, showWarnings = FALSE)
runs <- list(
  list(name = "METAL fixed effects (CAS + MDE)",         file = "METAL_CAS_MDE_1.tbl",           id = "MarkerName", p = "P-value", tag = "METAL_fixed_CAS_MDE"),
  list(name = "GWAMA fixed effects (CAS + MDE + EUR)",   file = "GWAMA_Fixed_CAS_MDE_EUR.out",   id = "rs_number",  p = "p-value", tag = "GWAMA_fixed_CAS_MDE_EUR"),
  list(name = "GWAMA random effects (CAS + MDE + EUR)",  file = "GWAMA_Random_CAS_MDE_EUR.out",  id = "rs_number",  p = "p-value", tag = "GWAMA_random_CAS_MDE_EUR"))
labels <- list(c(4, 89704960, "SNCA"), c(12, 23030918, "chr12"), c(1, 210708067, "chr1q32"))
lam <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)

load_run <- function(r) {
  d <- fread(file.path(W, r$file), select = c(r$id, r$p))
  setnames(d, c("id", "p"))
  d[, c("chr", "pos") := tstrsplit(id, ":", keep = 1:2)]
  d[, `:=`(chr = suppressWarnings(as.integer(chr)), pos = as.integer(pos), id = NULL)]
  d[is.finite(p) & p > 0 & p <= 1 & !is.na(chr) & chr %in% 1:22]
}

panel <- function(d, title) {
  L <- lam(d$p)
  # Manhattan (all P < 1e-3 kept, 5% of the rest)
  m <- d[order(chr, pos)]   # all variants (no thinning by P)
  len <- d[, .(len = max(pos)), by = chr][order(chr)][, off := c(0, cumsum(as.numeric(len))[-.N])]
  m <- merge(m, len[, .(chr, off)], by = "chr"); m[, `:=`(x = pos + off, y = -log10(p))]
  # display de-duplication (not thinning): one point per plotting cell, applied uniformly across all P values
  yr <- max(10, max(m$y) + 1); gw <- max(m$x); m <- m[!duplicated(data.table(chr, round(x / (gw / 6000)), round(y / (yr / 2000))))]
  mid <- m[, .(mid = (min(x) + max(x)) / 2), by = chr]
  ymax <- max(10, max(m$y) + 1)
  par(mar = c(4, 4.5, 3, 1))
  plot(m$x, m$y, pch = 20, cex = 0.4, col = ifelse(m$chr %% 2 == 1, "#2c7fb8", "#7fcdbb"),
       xaxt = "n", xlab = "Chromosome", ylab = expression(-log[10](P)), ylim = c(0, ymax),
       main = title, cex.main = 1)
  axis(1, at = mid$mid, labels = mid$chr, cex.axis = 0.7)
  abline(h = -log10(5e-8), col = "red", lty = 2); abline(h = -log10(1e-6), col = "grey50", lty = 3)
  for (lb in labels) {
    r <- m[chr == as.integer(lb[1]) & abs(pos - as.integer(lb[2])) < 5e5][which.max(y)]
    if (nrow(r) && r$y > 5) text(r$x, r$y + 0.45, lb[3], cex = 0.75, font = 3)
  }
  # QQ (all variants; top 20k + thinned rest)
  obs <- -log10(sort(d$p)); n <- length(obs); ex <- -log10(ppoints(n))
  # QQ: every variant is plotted; points that coincide at the plotted resolution (0.002 -log10 units) are drawn once
  k <- which(!duplicated(data.table(round(ex * 500), round(obs * 500))))
  par(mar = c(4, 4.5, 3, 1))
  plot(ex[k], obs[k], pch = 20, cex = 0.45, col = "#2c7fb8",
       xlab = expression(Expected~-log[10](P)), ylab = expression(Observed~-log[10](P)),
       main = sprintf("QQ  (lambda = %.3f)", L), cex.main = 1, ylim = c(0, ymax))
  abline(0, 1, col = "red", lty = 2)
  L
}

res <- list()
png(file.path(OUT, "meta_all_manhattan_qq.png"), width = 3000, height = 900 * length(runs), res = 160)
layout(matrix(seq_len(2 * length(runs)), ncol = 2, byrow = TRUE), widths = c(3.2, 1))
for (r in runs) {
  cat("Plotting", r$name, "...\n"); d <- load_run(r)
  L <- panel(d, sprintf("%s  -  %s variants", r$name, format(nrow(d), big.mark = ",")))
  res[[r$tag]] <- data.table(analysis = r$name, variants = nrow(d), lambda = round(L, 3),
                             n_GWsig = sum(d$p < 5e-8), n_suggestive = sum(d$p < 1e-6))
  # individual figure as well
  png(file.path(OUT, paste0(r$tag, "_manhattan_qq.png")), width = 3000, height = 1000, res = 160)
  layout(matrix(1:2, 1), widths = c(3.2, 1)); panel(d, r$name); dev.off()
  dev.set(dev.prev())
}
dev.off()
s <- rbindlist(res); print(s); fwrite(s, file.path(OUT, "meta_lambda_summary.tsv"), sep = "\t")
cat("Saved plots to:", OUT, "\n")
