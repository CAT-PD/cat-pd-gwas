#!/usr/bin/env Rscript
# Local-ancestry sensitivity checks for the conditional TRACTOR-Mix lead variants (chr12 and SNCA).
#  (0) baseline   : the primary model on extracted rows (must reproduce the genome-wide run)
#  (1) merged WEU : EUR + AJ + SAS tracts merged into one West Eurasian tract; EAS separate
#  (2) high-conf  : participants whose local-ancestry calls at the lead variants have posterior >= 0.8 or >= 0.9
#                   (THRS) on both haplotypes (G-nomix .fb probabilities); the null model is refitted in each
#                   subset with the same covariates and genetic relationship matrix
# Inputs are only the rows for the lead variants, so this runs in minutes rather than genome-wide.
# Output: la_sensitivity_results.tsv (all models) and la_sensitivity_part1_baseline_mergedWEU.tsv (models 0-1).
suppressPackageStartupMessages({library(data.table); library(GMMAT); library(Matrix); library(doParallel)
  library(foreach); library(dplyr); library(abind)})
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

## ---- set filepaths -------------------------------------------------------------------------------
TR   <- "/path/to/cohort_data/CATPD_GWAS/ANALYSIS/TRACTS" # per-ancestry tract dosage/hapcount files
LAR  <- "/path/to/cohort_data/MATALAB/output/DATA/LA/Result" # G-nomix local-ancestry output (.msp/.fb)
LG   <- "/path/to/cohort_data/CATPD_GWAS/ANALYSIS/LAGWAS" # GRM (GCTA binary) and covariates used for the null model
W    <- "/path/to/project/analysis/TRACTORMIX_la_sensitivity"; dir.create(W, showWarnings = FALSE) # output dir
NULL_RDS <- "/path/to/project/analysis/TRACTORMIX_conditional/Model_Null.rds" # primary-analysis null model
source("/path/to/cohort_data/TRACTOR-MIX/TractorMix.score_cond.R") # conditional TRACTOR-Mix score test
# lead variants tested at each locus (the tract files are split by chromosome, so names are chromosomes)
LOCI <- list(chr12 = c("rs10743448", "rs78334131"), chr4 = c("rs356182", "rs28412513", "rs7661330", "rs10433953"))
THRS <- c(0.8, 0.9)   # posterior thresholds for the high-confidence subsets
null0 <- readRDS(NULL_RDS)

## ---- helpers -------------------------------------------------------------------------------
grab <- function(chr, k, type, ids) {
  # pulls the rows of one tract file for the given rsIDs           
  f <- sprintf("%s/%s.filtered.anc%d.%s.txt.gz", TR, chr, k, type)
  fread(cmd = sprintf("zcat %s | awk 'NR==1 || $3 ~ /^(%s)$/'", f, paste(ids, collapse = "|")))
}
wr <- function(d, f) { 
  # writes a table to tsv 
  fwrite(d, f, sep = "\t"); f 
} 

# Run one TRACTOR-Mix score analysis
# Writes inputs to disk (the scoring function reads files), runs it, and labels result columns.
run <- function(tag, geno, la, obj) {   
  # geno / la: named lists of data.tables
  # obj: fitted null model (glmmkin object)
  gf <- mapply(function(d, n) wr(d, file.path(W, sprintf("%s.%s.dosage.txt.gz", tag, n))), geno, names(geno))
  lf <- mapply(function(d, n) wr(d, file.path(W, sprintf("%s.%s.hapcount.txt.gz", tag, n))), la, names(la))
  o <- file.path(W, sprintf("%s.results.tsv", tag))
  # AC_threshold = 20: minimum allele count required to test a variant in a tract (as in the genome-wide run)
  invisible(capture.output(TractorMix.score_cond(obj = obj, infiles_geno = unname(gf), infiles_la = unname(lf),
                                                 AC_threshold = 20, outfiles = o, n_core = 1)))
  r <- fread(o); nm <- names(geno)
  # Rename _anc0, _anc1, ... columns to the population names
  for (i in seq_along(nm) - 1) setnames(r, grep(sprintf("_anc%d$", i), names(r), value = TRUE),
                                        sub(sprintf("anc%d$", i), nm[i + 1], grep(sprintf("_anc%d$", i), names(r), value = TRUE)))
  r[, analysis := tag][]
}
# Sum several tract tables element-wise (dosage or haplotype-count columns, from column 6 on);
# used to merge AJ, EUR and SAS tracts into one West Eurasian (WEU) tract.
sumdt <- function(lst) { out <- copy(lst[[1]]); sc <- 6:ncol(out)
  for (j in sc) set(out, j = j, value = as.numeric(out[[j]]))           # avoid integer truncation
  for (x in lst[-1]) for (j in sc) set(out, j = j, value = out[[j]] + x[[j]]); out
}

## ---- inputs per locus --------------------------------------------------------------------------
res <- list(); hc_n <- list()
for (L in names(LOCI)) {
  ids <- LOCI[[L]]
  dos <- lapply(c(EAS = 1, AJ = 3, EUR = 4, SAS = 5), function(k) grab(L, k, "dosage", ids))
  hap <- lapply(c(EAS = 1, AJ = 3, EUR = 4, SAS = 5), function(k) grab(L, k, "hapcount", ids))
  cat(L, ": variants extracted:", nrow(dos$EAS), "| tract samples:", ncol(dos$EAS) - 5, "\n")
  # (0) baseline: same model as the genome-wide run (EAS, AJ, EUR, SAS; hapcounts EAS, AJ, EUR)
  res[[paste0(L, "_baseline")]] <- run(paste0(L, "_baseline"), dos, hap[c("EAS", "AJ", "EUR")], null0)
  # (1) merged West Eurasian tract
  weu_d <- sumdt(dos[c("AJ", "EUR", "SAS")]); weu_h <- sumdt(hap[c("AJ", "EUR", "SAS")])
  res[[paste0(L, "_mergedWEU")]] <- run(paste0(L, "_mergedWEU"), list(EAS = dos$EAS, WEU = weu_d), list(EAS = hap$EAS), null0)
}

fwrite(rbindlist(res, fill = TRUE), file.path(W, "la_sensitivity_part1_baseline_mergedWEU.tsv"), sep = "\t")   # saved before step 2

## ---- (2) high-confidence subset from G-nomix posteriors ----------------------------------------
# Restrict to participants whose local ancestry at the lead variants is called with high confidence,
# refit the null model in that subset, and re-run the primary TRACTOR-Mix model.
# Step 2a. The tract files use the sample IDs of the renamed .msp (02_rename_msp.py), whereas the
#   posterior file (query_results.fb) keeps the original G-nomix IDs. Haplotypes are matched between
#   the two files by their identical string of ancestry calls across all windows (colhash).
colhash <- function(f) { m <- fread(f, skip = 1, header = TRUE, sep = "\t"); setNames(apply(as.matrix(m[, 7:ncol(m)]), 2, paste, collapse = ""), names(m)[7:ncol(m)]) }
for (L in names(LOCI)) {
  num <- sub("chr", "", L); d <- file.path(LAR, sprintf("CATPD_chrom%s", num))
  ren <- colhash(file.path(d, sprintf("%s.renamed.msp", L))); org <- colhash(file.path(d, "query_results.msp"))
  ## inv: call-string -> original ID; look up each renamed haplotype's string to get its original ID.
  inv <- setNames(names(org), org); map <- inv[ren]; names(map) <- names(ren)       # "<array_ID>.0" -> "CATPD_XXXXXX.0"
  cat(L, ": haplotypes mapped to .fb IDs:", sum(!is.na(map)), "of", length(map), "\n")
  # Step 2b. Posterior probability of the called ancestry at the lead variants (nearest .fb marker).
  #   For each haplotype take the maximum posterior across the six ancestries (= confidence of the
  #   call), then the lowest value across the lead positions; per participant keep the lower of the
  #   two haplotypes. Only participants in the primary null model are considered.
  fb <- fread(file.path(d, "query_results.fb"), skip = 1, header = TRUE, sep = "\t")
  pos <- fb[[2]]; lead_pos <- unique(res[[paste0(L, "_baseline")]]$POS)
  rows <- sapply(lead_pos, function(p) which.min(abs(pos - p)))
  hapmax <- function(fbid) { b <- sub("\\.([01])$", "", fbid); h <- ifelse(grepl("\\.0$", fbid), "hap1", "hap2")
    cs <- paste0(b, ":::", h, ":::", c("AFR", "EAS", "NAT", "AJ", "EUR", "SAS"))
    min(apply(as.matrix(fb[rows, cs, with = FALSE]), 1, max)) }        # lowest max-posterior across the lead positions
  pm <- sapply(map, function(x) if (is.na(x)) NA_real_ else hapmax(x))
  smp <- sub("\\.[01]$", "", names(pm))
  pmin_smp <- tapply(pm, smp, function(v) if (any(is.na(v))) NA_real_ else min(v))   # lower of the two haplotypes
  pmin_smp <- pmin_smp[names(pmin_smp) %in% null0$id_include]
  cat(L, ": per-participant max-posterior (lower haplotype) quantiles:\n"); print(round(quantile(pmin_smp, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE), 3))
  for (t in c(0.5, 0.7, 0.8, 0.9)) cat(sprintf("   posterior >= %.1f on both haplotypes: %d of %d\n", t, sum(pmin_smp >= t, na.rm = TRUE), length(null0$id_include)))
  # Step 2c. Inputs for refitting the null model: GCTA GRM (binary lower triangle, expanded to a full
  #   symmetric matrix) and the covariates of the primary model (sex, age, PC1-10).
  ids <- fread(file.path(LG, "CATPD_R12_unrelated.grm.id"), header = FALSE)$V2; n <- length(ids)
  g <- readBin(file.path(LG, "CATPD_R12_unrelated.grm.bin"), what = numeric(), n = n * (n + 1) / 2, size = 4)
  G <- matrix(0, n, n); G[upper.tri(G, diag = TRUE)] <- g; G <- G + t(G) - diag(diag(G)); dimnames(G) <- list(ids, ids)
  cv0 <- fread(file.path(LG, "covariate_tractor.txt")); cv0[, ID := as.character(IID)]
  if (all(cv0$DISEASE %in% c(1, 2))) cv0[, DISEASE := DISEASE - 1L]                 # PLINK 1/2 coding -> 0/1
  fml <- as.formula(paste("DISEASE ~ SEX + AGE +", paste0("GCTA_PC", 1:10, collapse = " + ")))
  dos <- lapply(c(EAS = 1, AJ = 3, EUR = 4, SAS = 5), function(k) grab(L, k, "dosage", LOCI[[L]]))
  hap <- lapply(c(EAS = 1, AJ = 3, EUR = 4, SAS = 5), function(k) grab(L, k, "hapcount", LOCI[[L]]))
  # Step 2d. For each threshold: keep high-confidence participants, refit the null model (glmmkin)
  #   in that subset and run the same TRACTOR-Mix model as the baseline.
  for (t in THRS) {
    keep <- names(pmin_smp)[!is.na(pmin_smp) & pmin_smp >= t]
    cv <- cv0[ID %in% keep]
    hc_n[[sprintf("%s_p%.1f", L, t)]] <- c(null_model = length(null0$id_include), high_conf = nrow(cv), cases = sum(cv$DISEASE == 1))
    cat(sprintf("%s : refitting null model for posterior >= %.1f (n = %d, cases = %d)\n", L, t, nrow(cv), sum(cv$DISEASE == 1)))
    obj <- glmmkin(fml, data = as.data.frame(cv), kins = G[cv$ID, cv$ID], id = "ID", family = binomial(link = "logit"))
    tag <- sprintf("%s_highconf%.1f", L, t)
    res[[tag]] <- run(tag, dos, hap[c("EAS", "AJ", "EUR")], obj)
  }
}

## ---- report: one table with the lead-variant results of every model, and subset sizes -------------------------------------------------------------------------------------
out <- rbindlist(res, fill = TRUE)
show <- c("analysis", "ID", "REF", "ALT", "P", grep("^(Eff|SE|Pval)_", names(out), value = TRUE))
fwrite(out[, intersect(show, names(out)), with = FALSE], file.path(W, "la_sensitivity_results.tsv"), sep = "\t")
options(width = 250); print(out[, intersect(show, names(out)), with = FALSE], digits = 3)
cat("\nhigh-confidence sample sizes:\n"); print(hc_n)
cat("\nResults written to", file.path(W, "la_sensitivity_results.tsv"), "\n")
