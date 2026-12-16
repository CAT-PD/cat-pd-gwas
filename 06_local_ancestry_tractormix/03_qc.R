#!/usr/bin/env Rscript
# QC of a TRACTOR-Mix run (conditional or unconditional). Usage: Rscript 03_qc.R [cond|uncond]
# Ancestry order = order of the dosage files in the run (ANCS="1 3 4 5"): anc0=EAS, anc1=AJ, anc2=EUR, anc3=SAS.
suppressPackageStartupMessages(library(data.table))

# ---script set-up--------------------------------------------------------------
# set analysis mode and file paths
MODE <- commandArgs(TRUE)[1]; if (is.na(MODE)) MODE <- "cond"          # cond | uncond
D   <- file.path("/path/to/project/analysis",
          c(cond = "TRACTORMIX_conditional", uncond = "TRACTORMIX_unconditional")[[MODE]])   # output folder of 01_/02_
SG  <- "/path/to/project/summary_statistics/CATPD_SAIGE.GWASCatalog.tsv.gz"
O   <- file.path(D, "qc"); dir.create(O, showWarnings = FALSE)
ANC <- c(anc0 = "EAS", anc1 = "AJ", anc2 = "EUR", anc3 = "SAS")
# lead variants
LEADS <- c("rs356182", "rs10743448", "rs78334131", "rs28412513", "rs7661330")

# ---load results files---------------------------------------------------------
# combine per-chromosome results in one dataframe
d <- rbindlist(lapply(1:22, function(c) fread(file.path(D, sprintf("tractormix_%s_chr%d.tsv", MODE, c)))), fill = TRUE)
cat("variants:", nrow(d), "| columns:", paste(head(names(d), 8), collapse = " "), "...\n")
cat("variants per chromosome:\n"); print(d[, .N, by = CHR][order(as.integer(sub("chr", "", CHR)))], nrows = 30)

## --- Calibration: genomic inflation factor ---------------------------------
## lambda = median observed chi-square / median expected chi-square (1 df).
lam <- function(p) { p <- p[is.finite(p) & p > 0 & p <= 1]; round(median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), 3) }
pcols <- c(P = "P", setNames(paste0("Pval_", names(ANC)), ANC))
## One summary row per test: variants tested, missing, lambda, and the number
## of genome-wide significant hits (p < 5e-8)
qc <- rbindlist(lapply(names(pcols), function(k) { p <- d[[pcols[k]]]
  data.table(test = ifelse(k == "P", "joint", paste0("ancestry ", k)), n_tested = sum(is.finite(p)),
             n_NA = sum(!is.finite(p)), lambda = lam(p), n_p5e8 = sum(p < 5e-8, na.rm = TRUE)) }))
cat("\n=== calibration ===\n"); print(qc); fwrite(qc, file.path(O, "lambda_by_test.tsv"), sep = "\t")


## --- Locus extraction ------------------------------------------------------
# Pull out genome-wide significant loci by most significant variant within 500 kilobases
loci <- function(x, pc, thr = 5e-8) { s <- x[get(pc) < thr][order(get(pc))]; out <- list()
  while (nrow(s)) { l <- s[1]; out[[length(out) + 1]] <- l; s <- s[!(CHR == l$CHR & abs(POS - l$POS) < 5e5)] }; rbindlist(out) }

# keep columns
keep <- c("CHR", "POS", "ID", "REF", "ALT", "P", grep("^(Eff|SE|Pval)_anc", names(d), value = TRUE))

## Find and save significant loci for the joint test and each ancestry
for (k in names(pcols)) { L <- loci(d, pcols[k])
  cat(sprintf("\n=== genome-wide significant loci: %s (%d) ===\n", ifelse(k == "P", "joint test", k), nrow(L)))
  if (nrow(L)) { print(L[, intersect(keep, names(L)), with = FALSE], digits = 3)
    fwrite(L[, intersect(keep, names(L)), with = FALSE], file.path(O, sprintf("loci_%s.tsv", k)), sep = "\t") } }


## --- Lead variants: TRACTOR-Mix vs SAIGE -----------------------------------
## Pull the known lead variants from the TRACTOR-Mix results and compare to SAIGE results
cat("\n=== lead variants: TRACTOR-Mix (effects for ALT; anc0=EAS anc1=AJ anc2=EUR anc3=SAS) ===\n")
ld <- d[ID %in% LEADS, intersect(c(keep, grep("^AC_count", names(d), value = TRUE)), names(d)), with = FALSE]
print(ld, digits = 3); fwrite(ld, file.path(O, "lead_variants_tractormix.tsv"), sep = "\t")
sg <- fread(cmd = sprintf("zcat %s | head -1 ; zcat %s | grep -w -E '%s'", SG, SG, paste(LEADS, collapse = "|")))
cat("\n=== same variants in SAIGE ===\n"); print(sg, digits = 3)
fwrite(sg, file.path(O, "lead_variants_saige.tsv"), sep = "\t")
cat("\nQC outputs written to", O, "\n")
