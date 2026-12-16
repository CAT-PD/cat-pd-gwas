#!/usr/bin/env Rscript
# Figure panels: genome-wide Manhattan + QQ plot for one association analysis.
# Usage: Rscript 06_manhattan_qq.R <format: saige|att> <sumstats.gz> <panel letter> <title> <out_prefix> [pvar_dir]
#   saige: GWAS-Catalog export (chromosome, base_pair_location, p_value, rs_id)
#   att:   admix-kit ATT output (snp, P[, CHR]); positions taken from <pvar_dir>/chr{N}.unrelated.pvar
# Writes <out_prefix>.png/.pdf, <out_prefix>_lambda.txt and <out_prefix>_loci.tsv (independent loci, P<5e-8, 1 Mb).
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); fmt <- a[1]; f <- a[2]; tag <- a[3]; ttl <- a[4]; out <- a[5]
pvar_dir <- if (length(a) >= 6) a[6] else "/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS"
rd <- function(f, ...) if (grepl("\\.gz$", f)) fread(cmd = paste("zcat", f), ...) else fread(f, ...)
if (fmt %in% c("saige", "gwascat")) {   # GWAS Catalog format (SAIGE export or Sumstats_new files)
  h <- names(rd(f, nrows = 0)); idc <- intersect(c("rs_id", "rsid", "variant_id"), h)[1]
  d <- rd(f, select = c("chromosome", "base_pair_location", "p_value", idc)); setnames(d, c("chr", "pos", "p", "id"))
} else if (fmt == "metal_input") {      # stratum input files: MARKER (chr:pos:ref:alt) ... P
  d <- rd(f, select = c("MARKER", "P")); d[, c("chr", "pos") := tstrsplit(MARKER, ":", keep = 1:2, type.convert = TRUE)]
  d <- d[, .(chr, pos, p = P, id = MARKER)]
} else {
  d <- fread(cmd = paste("zcat", f)); nm <- names(d)
  pc <- intersect(c("P", "p", "p_value"), nm)[1]; ic <- intersect(c("snp", "SNP", "ID", "variant_id"), nm)[1]
  pos_cols <- intersect(c("POS", "pos", "BP", "base_pair_location"), nm)
  if (length(pos_cols)) {
    cc <- intersect(c("CHR", "chr", "chromosome", "#CHROM"), nm)[1]
    d <- d[, .(chr = get(cc), pos = get(pos_cols[1]), p = get(pc), id = get(ic))]
  } else {
    pv <- rbindlist(lapply(1:22, function(k) {
      x <- fread(file.path(pvar_dir, sprintf("chr%d.unrelated.pvar", k)), select = 1:3, skip = "#CHROM")
      setnames(x, c("chr", "pos", "id")); x[, chr := k]; x }))
    d <- merge(d[, .(id = get(ic), p = get(pc))], unique(pv, by = "id"), by = "id")
    cat("ATT variants with positions:", nrow(d), "\n")
  }
}
d[, chr := as.integer(sub("^chr", "", chr))]; d <- d[is.finite(p) & p > 0 & chr %in% 1:22]
lam <- median(qchisq(d$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
# independent loci: greedy 1 Mb clumping on P
s <- d[p < 5e-8][order(p)]; loci <- s[0]
while (nrow(s)) { top <- s[1]; loci <- rbind(loci, top); s <- s[!(chr == top$chr & abs(pos - top$pos) < 1e6)] }
fwrite(loci[, .(chr, pos, id, p)], paste0(out, "_loci.tsv"), sep = "\t")
writeLines(sprintf("lambda_GC\t%.4f\nvariants\t%d\ngenome_wide_loci\t%d", lam, nrow(d), nrow(loci)), paste0(out, "_lambda.txt"))
obs <- -log10(sort(d$p)); n <- length(obs); expd <- -log10(ppoints(n))
# QQ: every variant is plotted; points that coincide at the plotted resolution (0.002 -log10 units) are drawn once
keep <- which(!duplicated(data.table(round(expd * 500), round(obs * 500))))
m <- d[order(chr, pos)]   # all variants (no thinning by P)
len <- d[, .(len = max(pos)), by = chr][order(chr)][, off := c(0, cumsum(as.numeric(len))[-.N])]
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
CURATED <- data.table(chr = c(4L, 12L, 1L), pos = c(89704960L, 23030918L, 210708067L), gene = c("SNCA", "LINC02955", "KCNH1"))
genes_bed <- Sys.getenv("GENES_BED", "/path/to/project/Post_GWAS/chr12_locus_followup/gencode.v44.genes.bed")
nearest_gene <- function(cc, pp) {
  cur <- CURATED[chr == cc & abs(pos - pp) < 1e6]; if (nrow(cur)) return(cur$gene[1])
  if (!file.exists(genes_bed)) return(sprintf("chr%d:%.1f Mb", cc, pp / 1e6))
  if (!exists("GB", inherits = TRUE)) { g <- fread(genes_bed, header = FALSE, select = 1:4); setnames(g, c("chr", "start", "end", "gene"))
    g[, chr := suppressWarnings(as.integer(sub("^chr", "", chr)))]; GB <<- g[!is.na(chr) & !grepl("^ENSG|^RNU|^RNA5|^Y_RNA|^MIR|^LINC0*$", gene)] }
  x <- GB[chr == cc][, d := pmax(0, start - pp, pp - end)][order(d)]; if (nrow(x)) x$gene[1] else sprintf("chr%d:%.1f Mb", cc, pp / 1e6) }
ymax <- max(10, max(m$y) + 1)
draw <- function() {
  layout(matrix(1:2, 1), widths = c(3.3, 1)); par(mar = c(3.6, 4.6, 2.6, 1), las = 1, cex.axis = 0.85, mgp = c(2.4, 0.6, 0))
  plot(m$x, m$y, pch = 20, cex = 0.42, col = ifelse(m$chr %% 2 == 1, "#2c5f8a", "#8fb7d4"), xaxt = "n", bty = "l",
       xlab = "Chromosome", ylab = expression(-log[10](italic(P))), ylim = c(0, ymax), xaxs = "i")
  mtext(mid$chr, side = 1, at = mid$mid, line = 0.25, cex = ifelse(mid$chr >= 19, 0.5, 0.62))
  abline(h = -log10(5e-8), col = "#c0392b", lty = 2, lwd = 1.1); abline(h = -log10(1e-6), col = "grey55", lty = 3)
  for (i in seq_len(nrow(loci))) { L <- loci[i]; r <- m[chr == L$chr & abs(pos - L$pos) < 5e5][which.max(y)]
    if (nrow(r) && (Sys.getenv("CURATED_ONLY") != "1" || nrow(CURATED[chr == L$chr & abs(pos - L$pos) < 1e6]) > 0)) text(r$x, r$y + 0.45, nearest_gene(L$chr, L$pos), cex = 0.8, font = 3) }
  if (tag != "-") mtext(tag, side = 3, adj = -0.06, line = 0.8, font = 2, cex = 1.6); mtext(ttl, side = 3, adj = 0, line = 0.6, font = 2, cex = 1)
  par(mar = c(3.6, 4.3, 2.6, 1), mgp = c(2.4, 0.6, 0))
  plot(expd[keep], obs[keep], pch = 20, cex = 0.5, col = "#2c5f8a", bty = "l", ylim = c(0, ymax),
       xlab = expression(Expected~-log[10](italic(P))), ylab = expression(Observed~-log[10](italic(P))))
  abline(0, 1, col = "#c0392b", lty = 2); legend("topleft", bty = "n", legend = bquote(lambda[GC] == .(sprintf("%.3f", lam))), cex = 0.95)
}
png(paste0(out, ".png"), width = 3300, height = 1050, res = 300); draw(); invisible(dev.off())
if (Sys.getenv("HIRES") == "1") { png(paste0(out, "_600dpi.png"), width = 6600, height = 2100, res = 600); draw(); invisible(dev.off()) }
m <- m_pdf; pdf(paste0(out, ".pdf"), width = 11, height = 3.5); draw(); invisible(dev.off())
cat(sprintf("Saved %s.png/.pdf | lambda %.3f | variants %d | GW loci %d\n", out, lam, nrow(d), nrow(loci))); print(loci)
