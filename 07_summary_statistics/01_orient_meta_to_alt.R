#!/usr/bin/env Rscript
# Re-orient the METAL and GWAMA summary statistics so that effect_allele = ALT (as in SAIGE and ATT).
# variant_id is chr:pos:REF:ALT. Where effect_allele is REF: beta -> -beta, effect_allele_frequency -> 1 - EAF,
# alleles swapped, per-study direction string mirrored (+ <-> -). SE, P, n, I2 and heterogeneity P are unchanged.
# Usage: Rscript 01_orient_meta_to_alt.R <Sumstats_new dir>
suppressPackageStartupMessages(library(data.table)); setDTthreads(8)
D <- commandArgs(TRUE)[1]
files <- c("CATPD_METAL_CAS_MDE.GWASCatalog.tsv.gz", "CATPD_GWAMA_fixed_CAS_MDE_EUR.GWASCatalog.tsv.gz",
           "CATPD_GWAMA_random_CAS_MDE_EUR.GWASCatalog.tsv.gz")
LEADS <- c("4:89704960", "12:23030918", "12:23030103", "1:210708067")
for (f in files) {
  p <- file.path(D, f); d <- fread(cmd = paste("zcat", p))
  ra <- tstrsplit(d$variant_id, ":", keep = 3:4); d[, `:=`(REF_ = ra[[1]], ALT_ = ra[[2]])]
  ok_alt <- d$effect_allele == d$ALT_ & d$other_allele == d$REF_
  flip   <- d$effect_allele == d$REF_ & d$other_allele == d$ALT_
  bad <- !(ok_alt | flip)
  dcol <- intersect(c("direction_CAS_MDE", "direction_CAS_MDE_EUR"), names(d))
  d[flip, `:=`(beta = -beta, effect_allele = ALT_, other_allele = REF_)]
  if ("effect_allele_frequency" %in% names(d)) d[flip, effect_allele_frequency := round(1 - effect_allele_frequency, 6)]
  for (dc in dcol) d[flip, (dc) := chartr("+-", "-+", get(dc))]
  d[, c("REF_", "ALT_") := NULL]
  cat(sprintf("\n== %s\n  rows %s | already ALT %s | flipped %s | allele mismatch (left as is) %s\n", f,
      format(nrow(d), big.mark = ","), format(sum(ok_alt), big.mark = ","), format(sum(flip), big.mark = ","), sum(bad)))
  print(d[paste(chromosome, base_pair_location, sep = ":") %in% LEADS,
          .(chromosome, base_pair_location, effect_allele, other_allele, beta = signif(beta, 4), p_value = signif(p_value, 3))])
  tmp <- paste0(p, ".tmp.gz"); fwrite(d, tmp, sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
  stopifnot(file.rename(tmp, p))
}
r <- file.path(D, "README.txt"); x <- readLines(r)
x <- sub("^  METAL and GWAMA: effect allele = PLINK A1 allele.*$",
         "  METAL and GWAMA: effect allele = ALT (re-oriented from the stratum PLINK A1 allele; beta sign, frequency and direction adjusted).", x)
writeLines(x, r); cat("\nREADME updated.\n")
