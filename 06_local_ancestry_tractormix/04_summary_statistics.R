#!/usr/bin/env Rscript
# GWAS Catalog-style summary statistics from a TRACTOR-Mix run.
# Run once per model:
#   Rscript 04_summary_statistics.R cond     # primary analysis (01_tractormix_conditional.sh)
#   Rscript 04_summary_statistics.R uncond   # sensitivity analysis (02_tractormix_unconditional.sh)
# Both sets are deposited (CATPD_TRACTORMIX_cond_* and CATPD_TRACTORMIX_uncond_*).
# Output per model:
#   joint file      : joint test across ancestries (chi-squared, df, P)
#   per-ancestry    : beta / SE / P for the ALT allele on EAS, AJ, EUR and SAS tracts, with the
#                     number of ALT alleles carried on tracts of that ancestry
suppressPackageStartupMessages(library(data.table))
MODE <- commandArgs(TRUE)[1]; if (is.na(MODE)) MODE <- "cond"

# set input and output results directories
D <- file.path("/path/to/project/analysis",
          c(cond = "TRACTORMIX_conditional", uncond = "TRACTORMIX_unconditional")[[MODE]])   # output folder of 01_/02_
O <- "/path/to/project/summary_statistics"
# set ancestry labels 
ANC <- c(anc0 = "EAS", anc1 = "AJ", anc2 = "EUR", anc3 = "SAS")
# Sample size: all 5907 participants in the null model. Every participant contributes to every
# test (joint and per ancestry), because TRACTOR-Mix fits all ancestry-specific dosages in one
# model, with dosage 0 for an ancestry where a person carries no tract. N is therefore the same in
# the joint and in the ancestry-specific files; the information available for each ancestry at a
# variant is given by effect_allele_count_on_tract.
N <- 5907L

# ----Load in data---------------------------------------
# read in individual chromosome files and merge
d <- rbindlist(lapply(1:22, function(c) fread(file.path(D, sprintf("tractormix_%s_chr%d.tsv", MODE, c)))), fill = TRUE)
# remove chromosome prefix 
d[, chromosome := as.integer(sub("^chr", "", CHR))]
# variant format: chromosome:position:ref:alt
d[, variant_id := paste(chromosome, POS, REF, ALT, sep = ":")]
# Per-variant flags for which ancestries were included in the joint test
cat("input variants:", nrow(d), "| duplicated variant_id:", sum(duplicated(d$variant_id)), "\n")
inc <- grep("^include_anc", names(d), value = TRUE)
files <- c() # collects output paths for QC and checksums


# --- Joint test file -------------------------------------------------------
# df = number of ancestries included at that variant (sum of the include flags).
# Variants with a non-finite P are dropped.
j <- d[is.finite(P), .(chromosome, base_pair_location = POS, effect_allele = ALT, other_allele = REF,
                       chi_squared = Chi2, df = if (length(inc)) rowSums(.SD) else NA_integer_, p_value = P,
                       variant_id, rs_id = ID, n = N), .SDcols = inc]
f <- file.path(O, sprintf("CATPD_TRACTORMIX_%s_joint.GWASCatalog.tsv.gz", MODE)); fwrite(j, f, sep = "\t"); files <- c(files, f)
cat(sprintf("joint: %d variants written\n", nrow(j)))

# --- Ancestry-specific files -----------------------------------------------
# One file per ancestry with beta (for the ALT allele), SE and P, plus the
# number of effect-allele copies carried on haplotypes of that ancestry.
for (k in names(ANC)) {
  a <- sub("anc", "", k)
  x <- d[is.finite(get(paste0("Pval_", k))),
         .(chromosome, base_pair_location = POS, effect_allele = ALT, other_allele = REF,
           beta = get(paste0("Eff_", k)), standard_error = get(paste0("SE_", k)), p_value = get(paste0("Pval_", k)),
           effect_allele_count_on_tract = get(paste0("AC_count", a)), variant_id, rs_id = ID, n = N)]
  f <- file.path(O, sprintf("CATPD_TRACTORMIX_%s_%s.GWASCatalog.tsv.gz", MODE, ANC[k])); fwrite(x, f, sep = "\t"); files <- c(files, f)
  cat(sprintf("%s: %d variants written | non-finite beta/SE: %d\n", ANC[k], nrow(x), sum(!is.finite(x$beta) | !is.finite(x$standard_error))))
}
# QC: duplicates, P range, checksums
for (f in files) { z <- fread(f, select = c("variant_id", "p_value"))
  cat(sprintf("QC %-55s rows %8d | dup %d | P outside (0,1]: %d\n", basename(f), nrow(z), sum(duplicated(z$variant_id)), sum(!(z$p_value > 0 & z$p_value <= 1)))) }
system(sprintf("cd %s && sha256sum %s > CATPD_TRACTORMIX_%s.SHA256SUMS.txt && cat CATPD_TRACTORMIX_%s.SHA256SUMS.txt",
               O, paste(basename(files), collapse = " "), MODE, MODE))
