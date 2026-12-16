#!/usr/bin/env Rscript

# Audit the optional CAT-PD WGS reference-panel LD against regional SAIGE
# summary statistics. No posterior fine-mapping model is fitted.

options(stringsAsFactors = FALSE)
LOCUS <- Sys.getenv("LOCUS_LABEL", unset = "chr12")
TITLE <- Sys.getenv("LOCUS_TITLE", unset = "Chromosome 12")

required_packages <- c("data.table", "ggplot2", "susieR")
missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing R package(s): ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(susieR)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 8L) {
  stop(
    "Usage: 05_audit_reference_ld.R SUMSTATS LD_MATRIX ORDER_FILE ",
    "ALLELE_TABLE FAM_FILE OUTPUT_DIRECTORY EXPECTED_N LEAD_RS_ID"
  )
}

sumstats_file <- args[[1]]
ld_file <- args[[2]]
order_file <- args[[3]]
allele_file <- args[[4]]
fam_file <- args[[5]]
outdir <- args[[6]]
expected_n <- as.integer(args[[7]])
lead_rs_id <- args[[8]]

input_files <- c(
  sumstats_file,
  ld_file,
  order_file,
  allele_file,
  fam_file
)
missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing reference-audit input(s):\n",
    paste(missing_files, collapse = "\n")
  )
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)

normalise_id <- function(x) {
  sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
}

ss <- fread(sumstats_file)
required_ss <- c(
  "base_pair_location",
  "variant_id",
  "rs_id",
  "effect_allele",
  "other_allele",
  "beta",
  "standard_error",
  "p_value",
  "n"
)
missing_ss <- setdiff(required_ss, names(ss))

if (length(missing_ss) > 0L) {
  stop(
    "Missing summary-statistics column(s): ",
    paste(missing_ss, collapse = ", ")
  )
}

R <- as.matrix(fread(ld_file, header = FALSE))
storage.mode(R) <- "double"
order_ids <- fread(
  order_file,
  header = FALSE,
  col.names = "variant_id"
)[["variant_id"]]
alleles <- fread(allele_file)

required_allele_columns <- c(
  "variant_id",
  "position",
  "A1",
  "A2"
)
missing_allele_columns <- setdiff(
  required_allele_columns,
  names(alleles)
)

if (length(missing_allele_columns) > 0L) {
  stop(
    "Missing reference allele-table columns: ",
    paste(missing_allele_columns, collapse = ", ")
  )
}
if (nrow(R) != ncol(R)) {
  stop("Reference LD matrix is not square")
}
if (length(order_ids) != nrow(R) ||
    nrow(alleles) != nrow(R)) {
  stop(
    "Reference dimensions differ: LD=", nrow(R), "x", ncol(R),
    ", order=", length(order_ids),
    ", alleles=", nrow(alleles)
  )
}
if (!identical(
    normalise_id(order_ids),
    normalise_id(alleles$variant_id))) {
  stop("Reference order and allele table differ")
}

ss_index <- match(
  normalise_id(order_ids),
  normalise_id(ss$variant_id)
)
if (anyNA(ss_index)) {
  stop(
    "Reference variant absent from summary statistics: ",
    order_ids[[which(is.na(ss_index))[[1]]]]
  )
}
if (anyDuplicated(ss_index)) {
  stop("Duplicate summary-statistics match in reference order")
}

ss_ordered <- ss[ss_index]
if (any(ss_ordered$base_pair_location != alleles$position)) {
  bad <- which(
    ss_ordered$base_pair_location != alleles$position
  )[[1]]
  stop(
    "Position disagreement at ",
    order_ids[[bad]]
  )
}

R <- (R + t(R)) / 2
diag(R) <- 1
maximum_asymmetry <- max(abs(R - t(R)))
maximum_diagonal_deviation <- max(abs(diag(R) - 1))
eigen_result <- eigen(R, symmetric = TRUE)
minimum_eigenvalue <- min(eigen_result$values)

if (maximum_asymmetry > 1e-6) {
  stop("Reference LD is asymmetric")
}
if (maximum_diagonal_deviation > 1e-6) {
  stop("Reference LD diagonal differs from one")
}
if (minimum_eigenvalue < -1e-3) {
  stop(
    "Reference LD has a materially negative eigenvalue: ",
    minimum_eigenvalue
  )
}

r_tol <- max(1e-8, abs(minimum_eigenvalue) * 1.05)
attr(R, "eigen") <- eigen_result

# Original SAIGE Allele2 is the BETA allele and is stored as `other_allele`
# in the derived regional table. PLINK 1.9 --r counts BIM A1.
# Which column holds the allele that BETA and effect_allele_frequency refer to.
# GWAS-Catalog export: "effect_allele".
beta_col <- Sys.getenv("BETA_ALLELE_COLUMN", unset = "other_allele")
if (!beta_col %in% c("effect_allele", "other_allele")) stop("BETA_ALLELE_COLUMN must be effect_allele or other_allele")
non_beta_col <- setdiff(c("effect_allele", "other_allele"), beta_col)
message("Beta allele column: ", beta_col)
beta_allele <- toupper(ss_ordered[[beta_col]])
non_beta_allele <- toupper(ss_ordered[[non_beta_col]])
A1 <- toupper(alleles$A1)
A2 <- toupper(alleles$A2)

beta_is_A1 <- beta_allele == A1 &
  non_beta_allele == A2
beta_is_A2 <- beta_allele == A2 &
  non_beta_allele == A1

if (any(!(beta_is_A1 | beta_is_A2))) {
  bad <- which(!(beta_is_A1 | beta_is_A2))[[1]]
  stop(
    "Could not align SAIGE and PLINK alleles at ",
    order_ids[[bad]]
  )
}

z_beta <- ss_ordered$beta / ss_ordered$standard_error
z_A1 <- ifelse(beta_is_A1, z_beta, -z_beta)

n_gwas <- as.integer(
  round(median(ss_ordered$n, na.rm = TRUE))
)
if (!is.finite(n_gwas) || n_gwas != expected_n) {
  stop("Unexpected GWAS sample size: ", n_gwas)
}

s_hat <- estimate_s_rss(
  z = z_A1,
  R = R,
  n = n_gwas,
  method = "null-mle",
  r_tol = r_tol
)

kriging <- kriging_rss(
  z = z_A1,
  R = R,
  n = n_gwas,
  s = s_hat,
  r_tol = r_tol
)

conditional <- if (!is.null(kriging$conditional_dist)) {
  as.data.table(kriging$conditional_dist)
} else if (!is.null(kriging$table)) {
  as.data.table(kriging$table)
} else {
  stop("Unrecognised kriging_rss output")
}

required_conditional <- c(
  "z",
  "condmean",
  "condvar",
  "z_std_diff",
  "logLR"
)
missing_conditional <- setdiff(
  required_conditional,
  names(conditional)
)
if (length(missing_conditional) > 0L) {
  stop(
    "Missing kriging columns: ",
    paste(missing_conditional, collapse = ", ")
  )
}

conditional[, variant_id := ss_ordered$variant_id]
conditional[, rs_id := ss_ordered$rs_id]
conditional[, p_value := ss_ordered$p_value]
conditional[
  ,
  possible_mismatch :=
    is.finite(logLR) &
    logLR > 2 &
    abs(z) > 2
]

setcolorder(
  conditional,
  c(
    "variant_id",
    "rs_id",
    "p_value",
    "z",
    "condmean",
    "condvar",
    "z_std_diff",
    "logLR",
    "possible_mismatch"
  )
)

lead_index <- which(ss_ordered$rs_id == lead_rs_id)
if (length(lead_index) != 1L) {
  stop(
    "Expected one ", lead_rs_id,
    " row; found ", length(lead_index)
  )
}

reference_n <- length(
  readLines(fam_file, warn = FALSE)
)

alignment <- data.table(
  variant_id = ss_ordered$variant_id,
  rs_id = ss_ordered$rs_id,
  position = ss_ordered$base_pair_location,
  saige_beta_allele = beta_allele,
  saige_non_beta_allele = non_beta_allele,
  plink_A1 = A1,
  plink_A2 = A2,
  flip_z_to_plink_A1 = beta_is_A2,
  z_saige_beta_allele = z_beta,
  z_plink_A1 = z_A1
)

fwrite(
  alignment,
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_allele_alignment.tsv")
  ),
  sep = "\t"
)
fwrite(
  conditional,
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_kriging.tsv")
  ),
  sep = "\t"
)
fwrite(
  conditional[possible_mismatch == TRUE],
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_flagged.tsv")
  ),
  sep = "\t"
)

plot_object <- kriging$plot +
  labs(
    title = paste0(TITLE, " WGS reference-panel LD audit"),
    subtitle = paste0(
      "GWAS n=", n_gwas,
      "; reference n=", reference_n,
      "; estimate_s_rss=",
      format(s_hat, digits = 5)
    )
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_kriging.pdf")
  ),
  plot = plot_object,
  width = 7,
  height = 6,
  units = "in"
)
ggsave(
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_kriging.png")
  ),
  plot = plot_object,
  width = 7,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

metrics <- data.table(
  ld_source = "wgs_reference_panel",
  gwas_n = n_gwas,
  variants = nrow(R),
  estimate_s_rss = as.numeric(s_hat),
  lead_abs_z_std_diff = abs(
    conditional$z_std_diff[[lead_index]]
  ),
  lead_logLR = conditional$logLR[[lead_index]],
  kriging_flags =
    conditional[possible_mismatch == TRUE, .N],
  maximum_logLR = max(
    conditional$logLR,
    na.rm = TRUE
  ),
  minimum_eigenvalue = minimum_eigenvalue,
  maximum_asymmetry = maximum_asymmetry,
  maximum_diagonal_deviation =
    maximum_diagonal_deviation,
  near_perfect_pairs = sum(
    abs(R[upper.tri(R)]) >= 0.999999
  )
)

fwrite(
  metrics,
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_metrics.tsv")
  ),
  sep = "\t"
)

report <- capture.output({
  cat(
    paste0(TITLE, " WGS reference-panel LD audit\n\n")
  )
  cat("GWAS sample size:", n_gwas, "\n")
  cat("Reference-panel sample size:", reference_n, "\n")
  cat("Variants:", nrow(R), "\n")
  cat(
    "Variants requiring z-score reversal:",
    sum(beta_is_A2),
    "\n"
  )
  cat(
    "Minimum LD eigenvalue:",
    format(minimum_eigenvalue, scientific = TRUE),
    "\n"
  )
  cat(
    "PSD tolerance:",
    format(r_tol, scientific = TRUE),
    "\n\n"
  )
  print(metrics)
  cat("\nLead-variant diagnostic:\n")
  print(conditional[lead_index])
  cat("\nDecision boundary:\n")
  cat(
    "No posterior fine-mapping model is fitted by this script.\n"
  )
})

writeLines(
  report,
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_audit_report.txt")
  )
)
cat(paste(report, collapse = "\n"), "\n")

writeLines(
  capture.output(sessionInfo()),
  file.path(
    outdir,
    paste0(LOCUS, "_reference_ld_sessionInfo.txt")
  )
)

