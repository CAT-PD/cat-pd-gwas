#!/usr/bin/env Rscript
# SuSiE-RSS posterior fine-mapping of the selected locus.
# Primary LD: exact-sample covariate-residualised signed LD (same participants,
# covariates and allele orientation as the GWAS). Sensitivity: exact-sample raw LD
# and L = 1 (single-signal model). Writes PIPs, credible sets and a summary.
# Called by run_all.sh (step 9) only when the QC decision from 06_make_decision.py is REVIEW, i.e. the
# summary statistics and the in-sample LD passed the consistency checks (estimate_s_rss, kriging_rss).
# Arguments (in order; set in config):
#   1 public output folder (holds the variant audit table and LD matrices written by the earlier steps)
#   2 GWAS sample size n          3 lead variant rsID
#   4 L, maximum number of effects   5 credible-set coverage   6 minimum absolute correlation (purity)
#   7 QC decision label (optional; recorded in the README output)
options(stringsAsFactors = FALSE)
LOCUS <- Sys.getenv("LOCUS_LABEL", unset = "chr12")
TITLE <- Sys.getenv("LOCUS_TITLE", unset = "Chromosome 12")
suppressPackageStartupMessages({ library(data.table); library(susieR) })
# ---- arguments ----------------------------------------------------------------------
a <- commandArgs(trailingOnly = TRUE)
pub <- a[[1]]; n <- as.integer(a[[2]]); lead <- a[[3]]
L <- as.integer(a[[4]]); cov <- as.numeric(a[[5]]); mac <- as.numeric(a[[6]])
qc <- if (length(a) >= 7) a[[7]] else "UNKNOWN"

# ---- inputs -------------------------------------------------------------------------
# Variant audit table: one row per variant in the window, in the order of the LD matrices,
# with the GWAS beta, SE, p-value and rsID (written by the earlier steps).
va <- fread(file.path(pub, paste0(LOCUS, "_exact_sample_variant_audit.tsv")))
# read_ld(): read a square LD (signed correlation) matrix and check that its variant order is
# identical to the audit table, so z-scores and LD rows refer to the same variants and alleles
read_ld <- function(stem) {
  R <- as.matrix(fread(file.path(pub, paste0(stem, ".tsv")), header = FALSE))
  ord <- readLines(file.path(pub, paste0(stem, ".variant_order.txt")))
  stopifnot(identical(ord, va$variant_id), nrow(R) == nrow(va), ncol(R) == nrow(va))
  dimnames(R) <- list(va$variant_id, va$variant_id); R
}
R_cov <- read_ld(paste0(LOCUS, "_exact_sample_covariate_residualised_signed_ld"))
R_raw <- read_ld(paste0(LOCUS, "_exact_sample_raw_signed_ld"))
# z-scores from the GWAS (same allele orientation as the signed LD)
z <- va$beta / va$standard_error
li <- match(lead, va$rs_id); if (is.na(li)) stop("lead variant not found: ", lead)
cat(sprintf("QC decision: %s | variants %d | N %d | lead %s (z = %.2f)\n", qc, length(z), n, lead, z[li]))

# ---- model fitting --------------------------------------------------------------------
# fit_one(): fit SuSiE-RSS for one LD matrix and L, and return
#   pip: per-variant posterior inclusion probability, r and r2 with the lead, credible-set membership
#   cs : one row per 95% credible set (size, coverage, purity, top variant, whether it contains the lead)
# Residual variance is not estimated (estimate_residual_variance = FALSE, the susie_rss default).
fit_one <- function(R, L, label) {
  f <- susie_rss(z = z, R = R, n = n, L = L, coverage = cov, min_abs_corr = mac,
                 estimate_residual_variance = FALSE, max_iter = 1000)
  cs <- f$sets$cs
  cat(sprintf("\n== %s (L = %d): converged %s | credible sets %d ==\n", label, L, f$converged, length(cs)))
  pip <- data.table(model = label, L = L, variant_id = va$variant_id, rs_id = va$rs_id,
                    z = round(z, 3), p_value = va$p_value, pip = round(f$pip, 5),
                    r_with_lead = round(R[, li], 4), r2_with_lead = round(R[, li]^2, 4), cs = NA_integer_)
  css <- list()
  for (k in seq_along(cs)) {
    idx <- cs[[k]]; pip[idx, cs := k]
    pur <- f$sets$purity[k, ]
    top <- idx[which.max(f$pip[idx])]
    css[[k]] <- data.table(model = label, L = L, cs = k, size = length(idx),
                           coverage = round(f$sets$coverage[k], 4),
                           min_abs_corr = round(pur$min.abs.corr, 3), mean_abs_corr = round(pur$mean.abs.corr, 3),
                           top_variant = va$rs_id[top], top_pip = round(f$pip[top], 4),
                           contains_lead = li %in% idx,
                           variants = paste(va$rs_id[idx][order(-f$pip[idx])], collapse = ";"))
    cat(sprintf("  CS%d: %d variants, coverage %.3f, min |r| %.2f, top %s (PIP %.3f)%s\n", k, length(idx),
                f$sets$coverage[k], pur$min.abs.corr, va$rs_id[top], f$pip[top], if (li %in% idx) " [contains lead]" else ""))
  }
  list(pip = pip, cs = rbindlist(css, fill = TRUE))
}

# Primary model plus two sensitivity models (single effect; LD not adjusted for covariates)
runs <- list(
  fit_one(R_cov, L, "primary: residualised exact-sample LD"),
  fit_one(R_cov, 1, "sensitivity: residualised LD, single signal"),
  fit_one(R_raw, L, "sensitivity: raw exact-sample LD"))
# ---- outputs ------------------------------------------------------------------------
pip <- rbindlist(lapply(runs, `[[`, "pip")); css <- rbindlist(lapply(runs, `[[`, "cs"), fill = TRUE)
fwrite(pip, file.path(pub, paste0(LOCUS, "_susie_pip.tsv")), sep = "\t")
fwrite(css, file.path(pub, paste0(LOCUS, "_susie_credible_sets.tsv")), sep = "\t")
cat("\nTop 10 PIPs (primary model):\n")
print(pip[model == "primary: residualised exact-sample LD"][order(-pip)][1:10,
      .(rs_id, z, p_value, pip, r2_with_lead, cs)])
writeLines(c(
  paste0(TITLE, " SuSiE-RSS fine-mapping"),
  paste("QC decision at time of fitting:", qc),
  "Results are provisional until the kriging diagnostic plots have been reviewed.",
  sprintf("Settings: L = %d, coverage = %.2f, min_abs_corr = %.2f, n = %d, estimate_residual_variance = FALSE", L, cov, mac, n),
  paste0("Outputs: ", LOCUS, "_susie_pip.tsv, ", LOCUS, "_susie_credible_sets.tsv")),
  file.path(pub, paste0(LOCUS, "_susie_README.txt")))
writeLines(capture.output(sessionInfo()), file.path(pub, paste0(LOCUS, "_susie_sessionInfo.txt")))
