#!/usr/bin/env Rscript
# Repeat a TractorMix chunk that failed because one or more variants gave a singular system.
# The chunk's variants are processed in blocks inside tryCatch; failing blocks are bisected until the
# offending variant(s) are isolated. Those variants are skipped (listed in <out>.untestable.tsv); all
# other variants get the standard TractorMix.score_cond output, written to the usual out_<chunk>.tsv.
# Usage: Rscript helper_safe_chunk.R <run_chrN.partXXXX.R> [block_size]
# Called automatically by 01_tractormix_conditional.sh when a chunk fails; it reads the inputs, null model,
# allele-count threshold and output path from that chunk's generated R script, so the settings are
# identical to the failed run. Conditional model (TractorMix.score_cond) only.
# Outputs: <out> (results), <out>.untestable.tsv (skipped variants) and <out>.done (completion flag).
suppressPackageStartupMessages({library(GMMAT); library(Matrix); library(data.table)
  library(doParallel); library(foreach); library(dplyr); library(abind)})
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
# ---- 1. read the failed chunk's settings from its generated R script ----------------------------
a <- commandArgs(TRUE); run_script <- a[1]; BLOCK <- if (length(a) > 1) as.integer(a[2]) else 250L
src <- paste(readLines(run_script), collapse = "\n")
# grab(): return the vector given to argument `arg` (e.g. infiles_geno = c(...)) in the chunk script
grab <- function(arg) { m <- regmatches(src, regexpr(sprintf("%s = c\\([^)]*\\)", arg), src))
  eval(parse(text = sub(sprintf("^%s = ", arg), "", m))) }
geno <- grab("infiles_geno"); la <- grab("infiles_la")
out <- sub('.*outfiles = "([^"]+)".*', "\\1", src)
AC  <- as.numeric(sub(".*AC_threshold = ([0-9.]+).*", "\\1", src))
nullp <- sub('.*readRDS\\("([^"]+)"\\).*', "\\1", src); scorep <- sub('.*source\\("([^"]+)"\\).*', "\\1", src)
Model_Null <- readRDS(nullp); source(scorep)
# ---- 2. load the chunk's input files ------------------------------------------------------------
# read files as raw lines (keeps the exact input format, with or without a header line)
rd <- function(f) { x <- readLines(gzfile(f)); h <- grepl("^#?(CHROM|CHR|chrom)|\\bPOS\\b", x[1]); list(h = if (h) x[1] else NULL, d = if (h) x[-1] else x) }
G <- lapply(geno, rd); L <- lapply(la, rd)
# all dosage and haplotype-count files must have the same variants in the same order
n <- length(G[[1]]$d); stopifnot(all(sapply(c(G, L), function(z) length(z$d)) == n))
idcol <- vapply(   # variant IDs (3rd column), used to report untestable variants
strsplit(G[[1]]$d, "[ \t]+"), function(v) v[3], "")
cat(sprintf("%s: %d variants, %d ancestry dosage files, %d hapcount files, block size %d\n", basename(run_script), n, length(G), length(L), BLOCK))
# ---- 3. run the chunk block by block, isolating failing variants ---------------------------------
tmp <- file.path(dirname(out), paste0(".safe_", basename(out))); dir.create(tmp, showWarnings = FALSE)
res <- list(); bad <- integer(0); k <- 0L
# run_block(): write the rows idx of every input file to temporary files, run TractorMix.score_cond on
# them and return the results, or NULL if the run fails (e.g. singular system)
run_block <- function(idx) {
  k <<- k + 1L; gf <- file.path(tmp, sprintf("g%d_%d.txt.gz", k, seq_along(G))); lf <- file.path(tmp, sprintf("l%d_%d.txt.gz", k, seq_along(L)))
  wr <- function(z, f) { con <- gzfile(f, "w"); writeLines(c(z$h, z$d[idx]), con); close(con) }
  for (i in seq_along(G)) wr(G[[i]], gf[i]); for (i in seq_along(L)) wr(L[[i]], lf[i])
  of <- file.path(tmp, sprintf("o%d.tsv", k))
  ok <- tryCatch({ TractorMix.score_cond(obj = Model_Null, infiles_geno = gf, infiles_la = lf, AC_threshold = AC, outfiles = of, n_core = 1); TRUE },
                 error = function(e) FALSE)
  unlink(c(gf, lf)); if (ok && file.exists(of)) { r <- fread(of); unlink(of); r } else { unlink(of); NULL } }
# solve(): run a block; if it fails, split it in half and retry each half (bisection) until single
# failing variants are left, which are recorded in `bad` and skipped
solve <- function(idx) {
  r <- run_block(idx)
  if (!is.null(r)) { res[[length(res) + 1]] <<- r; return(invisible()) }
  if (length(idx) == 1) { bad <<- c(bad, idx); return(invisible()) }
  h <- floor(length(idx) / 2); solve(idx[1:h]); solve(idx[(h + 1):length(idx)]) }
for (s in seq(1, n, by = BLOCK)) solve(s:min(n, s + BLOCK - 1))
# ---- 4. write results in the standard chunk format, the list of untestable variants, and the flag
r <- rbindlist(res, use.names = TRUE, fill = TRUE)
fwrite(r, out, sep = "\t")
fwrite(data.table(variant = idcol[bad], reason = "singular system (collinear local-ancestry terms)"), paste0(out, ".untestable.tsv"), sep = "\t")
invisible(file.create(paste0(out, ".done"))); unlink(tmp, recursive = TRUE)
cat(sprintf("written %s: %d result rows | untestable variants: %d (%s)\n", basename(out), nrow(r), length(bad), paste(head(idcol[bad], 5), collapse = ", ")))
