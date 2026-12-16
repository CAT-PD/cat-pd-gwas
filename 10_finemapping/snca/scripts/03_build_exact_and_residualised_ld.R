#!/usr/bin/env Rscript

# Build signed LD from exact-sample dosages, build covariate-residualised LD,
# and run susieR consistency diagnostics. No posterior model is fitted.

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

required_susie_functions <- c("estimate_s_rss", "kriging_rss")
missing_susie_functions <- required_susie_functions[
  !vapply(
    required_susie_functions,
    exists,
    logical(1),
    envir = asNamespace("susieR"),
    inherits = FALSE
  )
]

if (length(missing_susie_functions) > 0L) {
  stop(
    "Installed susieR lacks: ",
    paste(missing_susie_functions, collapse = ", ")
  )
}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 7L) {
  stop(
    "Usage: 03_build_exact_and_residualised_ld.R ",
    "NULL_MODEL SUMSTATS FILTERED_DOSAGES SAMPLE_ORDER ",
    "OUTPUT_DIRECTORY EXPECTED_N LEAD_RS_ID"
  )
}

null_file <- args[[1]]
sumstats_file <- args[[2]]
dosage_file <- args[[3]]
sample_order_file <- args[[4]]
outdir <- args[[5]]
expected_n <- as.integer(args[[6]])
lead_rs_id <- args[[7]]

input_files <- c(
  null_file,
  sumstats_file,
  dosage_file,
  sample_order_file
)
missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing input file(s):\n",
    paste(missing_files, collapse = "\n")
  )
}
if (!is.finite(expected_n) || expected_n <= 1L) {
  stop("Invalid expected sample size")
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)

normalise_id <- function(x) {
  sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
}

validate_ld <- function(R, label) {
  if (nrow(R) != ncol(R)) {
    stop(label, " LD matrix is not square")
  }

  R <- (R + t(R)) / 2
  diag(R) <- 1

  maximum_asymmetry <- max(abs(R - t(R)))
  maximum_diagonal_deviation <- max(abs(diag(R) - 1))
  eigen_result <- eigen(R, symmetric = TRUE)
  minimum_eigenvalue <- min(eigen_result$values)

  if (maximum_asymmetry > 1e-8) {
    stop(label, " LD matrix is asymmetric")
  }
  if (maximum_diagonal_deviation > 1e-8) {
    stop(label, " LD matrix diagonal differs from one")
  }
  if (minimum_eigenvalue < -1e-6) {
    stop(
      label,
      " LD matrix has a materially negative eigenvalue: ",
      minimum_eigenvalue
    )
  }

  attr(R, "eigen") <- eigen_result

  list(
    R = R,
    maximum_asymmetry = maximum_asymmetry,
    maximum_diagonal_deviation = maximum_diagonal_deviation,
    minimum_eigenvalue = minimum_eigenvalue,
    near_perfect_pairs = sum(
      abs(R[upper.tri(R)]) >= 0.999999
    )
  )
}

run_diagnostic <- function(z, R, n_gwas, label) {
  minimum_eigenvalue <- min(attr(R, "eigen")$values)
  r_tol <- max(1e-8, abs(minimum_eigenvalue) * 1.05)

  s_hat <- estimate_s_rss(
    z = z,
    R = R,
    n = n_gwas,
    method = "null-mle",
    r_tol = r_tol
  )

  kriging <- kriging_rss(
    z = z,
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
    stop("Unrecognised kriging_rss output for ", label)
  }

  required_columns <- c(
    "z",
    "condmean",
    "condvar",
    "z_std_diff",
    "logLR"
  )
  missing_columns <- setdiff(
    required_columns,
    names(conditional)
  )
  if (length(missing_columns) > 0L) {
    stop(
      "Missing kriging columns for ", label, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  conditional[
    ,
    possible_mismatch :=
      is.finite(logLR) &
      logLR > 2 &
      abs(z) > 2
  ]

  list(
    s = as.numeric(s_hat),
    kriging = kriging,
    conditional = conditional,
    r_tol = r_tol
  )
}

# Load the fitted SAIGE null model and its exact sample/covariate design.
model_env <- new.env(parent = emptyenv())
loaded <- load(null_file, envir = model_env)

candidates <- loaded[
  vapply(
    loaded,
    function(name) {
      object <- model_env[[name]]
      is.list(object) &&
        !is.null(object$sampleID) &&
        !is.null(object$X)
    },
    logical(1)
  )
]

if (length(candidates) != 1L) {
  stop(
    "Could not uniquely identify the SAIGE null-model object. Candidates: ",
    paste(candidates, collapse = ", ")
  )
}

model <- model_env[[candidates[[1]]]]
model_ids <- as.character(model$sampleID)
X <- as.matrix(model$X)
storage.mode(X) <- "double"

if (length(model_ids) != expected_n ||
    length(unique(model_ids)) != expected_n) {
  stop("Unexpected or duplicate SAIGE model sample IDs")
}
if (nrow(X) != expected_n || !all(is.finite(X))) {
  stop("Invalid SAIGE covariate design matrix")
}

X_qr <- qr(X)
if (X_qr$rank != ncol(X)) {
  stop("SAIGE covariate design matrix is not full rank")
}

# Read the ordered regional summary statistics.
ss <- fread(sumstats_file)
required_ss <- c(
  "variant_id",
  "rs_id",
  "effect_allele",
  "other_allele",
  "effect_allele_frequency",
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

target_p <- nrow(ss)
if (target_p < 2L) {
  stop("Too few summary-statistics variants")
}
if (anyDuplicated(normalise_id(ss$variant_id))) {
  stop("Duplicate summary-statistics variant identifiers")
}
if (any(!is.finite(ss$beta)) ||
    any(!is.finite(ss$standard_error)) ||
    any(ss$standard_error <= 0)) {
  stop("Invalid summary-statistics beta or standard error")
}

n_gwas <- as.integer(round(median(ss$n, na.rm = TRUE)))
if (!is.finite(n_gwas) || n_gwas != expected_n) {
  stop("Unexpected GWAS sample size: ", n_gwas)
}

# Read the sample order actually emitted by bcftools.
query_ids <- fread(
  sample_order_file,
  header = FALSE,
  col.names = "IID"
)[["IID"]]

if (length(query_ids) != expected_n ||
    length(unique(query_ids)) != expected_n) {
  stop("Unexpected bcftools sample-order file")
}
if (!setequal(model_ids, query_ids)) {
  stop("SAIGE null-model and bcftools sample sets differ")
}

sample_index <- match(model_ids, query_ids)
if (anyNA(sample_index)) {
  stop("Could not align bcftools samples to SAIGE null-model order")
}

# Read the exact, ordered dosage records.
dosage <- fread(
  dosage_file,
  header = FALSE,
  na.strings = c(".", "NA", "")
)

if (nrow(dosage) != target_p) {
  stop(
    "Expected ", target_p,
    " exact dosage records; found ", nrow(dosage)
  )
}
if (ncol(dosage) != 5L + expected_n) {
  stop(
    "Expected ", 5L + expected_n,
    " dosage columns; found ", ncol(dosage)
  )
}

setnames(
  dosage,
  1:5,
  c("chromosome", "position", "rs_vcf", "ref", "alt")
)

sample_columns <- names(dosage)[6:(5 + expected_n)]
if (length(sample_columns) != expected_n) {
  stop(
    "Incorrect number of dosage sample columns: ",
    length(sample_columns)
  )
}

G_query <- t(
  as.matrix(
    dosage[
      ,
      ..sample_columns
    ]
  )
)
storage.mode(G_query) <- "double"

if (!all(dim(G_query) == c(expected_n, target_p))) {
  stop(
    "Unexpected dosage dimensions: ",
    paste(dim(G_query), collapse = " x ")
  )
}
if (any(!is.finite(G_query))) {
  stop("Missing or non-finite dosages detected")
}

dosage[, ref := toupper(ref)]
dosage[, alt := toupper(alt)]
if (any(grepl(",", dosage$alt, fixed = TRUE))) {
  stop("Multiallelic dosage records detected")
}

dosage[
  ,
  record_id := paste(
    normalise_id(chromosome),
    position,
    ref,
    alt,
    sep = ":"
  )
]
if (anyDuplicated(dosage$record_id)) {
  stop("Duplicate exact dosage-record identifiers")
}

variant_index <- match(
  normalise_id(ss$variant_id),
  dosage$record_id
)
if (anyNA(variant_index)) {
  bad <- which(is.na(variant_index))[[1]]
  stop(
    "Summary variant absent from dosage records: ",
    ss$variant_id[[bad]]
  )
}

ordered_records <- dosage[variant_index]
G <- G_query[
  sample_index,
  variant_index,
  drop = FALSE
]

ref <- ordered_records$ref
alt <- ordered_records$alt

# In the derived CAT-PD table, original SAIGE Allele2 (BETA/AF allele)
# is stored as `other_allele`.
# Which column holds the allele that BETA and effect_allele_frequency refer to.
# GWAS-Catalog export: "effect_allele".
beta_col <- Sys.getenv("BETA_ALLELE_COLUMN", unset = "other_allele")
if (!beta_col %in% c("effect_allele", "other_allele")) stop("BETA_ALLELE_COLUMN must be effect_allele or other_allele")
non_beta_col <- setdiff(c("effect_allele", "other_allele"), beta_col)
message("Beta allele column: ", beta_col)
beta_allele <- toupper(ss[[beta_col]])
non_beta_allele <- toupper(ss[[non_beta_col]])

beta_is_alt <- beta_allele == alt &
  non_beta_allele == ref
beta_is_ref <- beta_allele == ref &
  non_beta_allele == alt

if (any(!(beta_is_alt | beta_is_ref))) {
  bad <- which(!(beta_is_alt | beta_is_ref))[[1]]
  stop(
    "Could not align SAIGE alleles at ",
    ss$variant_id[[bad]]
  )
}

# bcftools DS is ALT dosage. Convert each column to beta-allele dosage.
if (any(beta_is_ref)) {
  G[, beta_is_ref] <- 2 - G[, beta_is_ref, drop = FALSE]
}

dosage_af <- colMeans(G) / 2
saige_af <- ss$effect_allele_frequency
frequency_difference <- dosage_af - saige_af
maximum_frequency_difference <- max(abs(frequency_difference))

if (maximum_frequency_difference > 1e-5) {
  stop(
    "Dosage and SAIGE frequencies differ unexpectedly; maximum=",
    maximum_frequency_difference
  )
}

# Raw signed LD and covariate-residualised signed LD.
raw_validation <- validate_ld(
  cor(G),
  "Exact-sample raw"
)

G_residual <- qr.resid(X_qr, G)
if (any(!is.finite(G_residual))) {
  stop("Non-finite residualised dosages")
}

residual_sd <- apply(G_residual, 2, sd)
if (any(!is.finite(residual_sd)) ||
    any(residual_sd <= 1e-10)) {
  stop("Zero or invalid residualised dosage variance")
}

cov_validation <- validate_ld(
  cor(G_residual),
  "Exact-sample covariate-residualised"
)

R_raw <- raw_validation$R
R_cov <- cov_validation$R
z <- ss$beta / ss$standard_error

raw_diagnostic <- run_diagnostic(
  z,
  R_raw,
  n_gwas,
  "exact-sample raw LD"
)
cov_diagnostic <- run_diagnostic(
  z,
  R_cov,
  n_gwas,
  "exact-sample covariate-residualised LD"
)

lead_index <- which(ss$rs_id == lead_rs_id)
if (length(lead_index) != 1L) {
  stop(
    "Expected one ", lead_rs_id,
    " row; found ", length(lead_index)
  )
}

attach_variant_fields <- function(table) {
  table[, variant_id := ss$variant_id]
  table[, rs_id := ss$rs_id]
  table[, p_value := ss$p_value]
  setcolorder(
    table,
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
  table
}

raw_table <- attach_variant_fields(
  copy(raw_diagnostic$conditional)
)
cov_table <- attach_variant_fields(
  copy(cov_diagnostic$conditional)
)

write_ld <- function(R, stem) {
  fwrite(
    as.data.table(R),
    file.path(outdir, paste0(stem, ".tsv")),
    sep = "\t",
    col.names = FALSE
  )
  writeLines(
    ss$variant_id,
    file.path(
      outdir,
      paste0(stem, ".variant_order.txt")
    )
  )
}

write_ld(
  R_raw,
  paste0(LOCUS, "_exact_sample_raw_signed_ld")
)
write_ld(
  R_cov,
  paste0(LOCUS, "_exact_sample_covariate_residualised_signed_ld")
)

variant_audit <- data.table(
  variant_id = ss$variant_id,
  rs_id = ss$rs_id,
  ref = ref,
  alt = alt,
  saige_beta_allele = beta_allele,
  saige_non_beta_allele = non_beta_allele,
  beta_allele_is_alt = beta_is_alt,
  saige_beta_frequency = saige_af,
  exact_dosage_beta_frequency = dosage_af,
  frequency_difference = frequency_difference,
  residualised_dosage_sd = residual_sd,
  beta = ss$beta,
  standard_error = ss$standard_error,
  p_value = ss$p_value
)

fwrite(
  variant_audit,
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_variant_audit.tsv")
  ),
  sep = "\t"
)
fwrite(
  raw_table,
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_raw_kriging.tsv")
  ),
  sep = "\t"
)
fwrite(
  cov_table,
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_covariate_residualised_kriging.tsv")
  ),
  sep = "\t"
)
fwrite(
  raw_table[possible_mismatch == TRUE],
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_raw_flagged.tsv")
  ),
  sep = "\t"
)
fwrite(
  cov_table[possible_mismatch == TRUE],
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_covariate_residualised_flagged.tsv")
  ),
  sep = "\t"
)

save_diagnostic_plot <- function(
    diagnostic,
    filename_stem,
    title,
    subtitle) {
  plot_object <- diagnostic$kriging$plot +
    labs(
      title = title,
      subtitle = subtitle
    ) +
    theme_classic(base_size = 12)

  ggsave(
    file.path(outdir, paste0(filename_stem, ".pdf")),
    plot = plot_object,
    width = 7,
    height = 6,
    units = "in"
  )
  ggsave(
    file.path(outdir, paste0(filename_stem, ".png")),
    plot = plot_object,
    width = 7,
    height = 6,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

save_diagnostic_plot(
  raw_diagnostic,
  paste0(LOCUS, "_exact_sample_raw_kriging"),
  paste0(TITLE, " exact-sample dosage LD audit"),
  paste0(
    "n=", n_gwas,
    "; estimate_s_rss=",
    format(raw_diagnostic$s, digits = 5)
  )
)
save_diagnostic_plot(
  cov_diagnostic,
  paste0(LOCUS, "_exact_sample_covariate_residualised_kriging"),
  paste0(TITLE, " covariate-residualised LD audit"),
  paste0(
    "n=", n_gwas,
    "; estimate_s_rss=",
    format(cov_diagnostic$s, digits = 5)
  )
)

metrics <- data.table(
  ld_source = c(
    "exact_sample_raw",
    "exact_sample_covariate_residualised"
  ),
  gwas_n = n_gwas,
  variants = target_p,
  estimate_s_rss = c(
    raw_diagnostic$s,
    cov_diagnostic$s
  ),
  lead_abs_z_std_diff = abs(c(
    raw_table$z_std_diff[[lead_index]],
    cov_table$z_std_diff[[lead_index]]
  )),
  lead_logLR = c(
    raw_table$logLR[[lead_index]],
    cov_table$logLR[[lead_index]]
  ),
  kriging_flags = c(
    raw_table[possible_mismatch == TRUE, .N],
    cov_table[possible_mismatch == TRUE, .N]
  ),
  maximum_logLR = c(
    max(raw_table$logLR, na.rm = TRUE),
    max(cov_table$logLR, na.rm = TRUE)
  ),
  minimum_eigenvalue = c(
    raw_validation$minimum_eigenvalue,
    cov_validation$minimum_eigenvalue
  ),
  maximum_asymmetry = c(
    raw_validation$maximum_asymmetry,
    cov_validation$maximum_asymmetry
  ),
  maximum_diagonal_deviation = c(
    raw_validation$maximum_diagonal_deviation,
    cov_validation$maximum_diagonal_deviation
  ),
  near_perfect_pairs = c(
    raw_validation$near_perfect_pairs,
    cov_validation$near_perfect_pairs
  )
)

fwrite(
  metrics,
  file.path(outdir, paste0(LOCUS, "_exact_sample_ld_metrics.tsv")),
  sep = "\t"
)

key_rs_ids <- c(
  "rs10743448",
  "rs10842093",
  "rs75354144",
  "rs80184703",
  "rs7316156"
)
key_index <- match(key_rs_ids, ss$rs_id)
key_present <- !is.na(key_index)

if (any(key_present)) {
  key_index <- key_index[key_present]
  key_rs_ids <- key_rs_ids[key_present]
  key_ld <- data.table(
    lead_rs_id = lead_rs_id,
    rs_id = key_rs_ids,
    raw_r = R_raw[lead_index, key_index],
    raw_r2 = R_raw[lead_index, key_index]^2,
    residualised_r = R_cov[lead_index, key_index],
    residualised_r2 = R_cov[lead_index, key_index]^2
  )
  fwrite(
    key_ld,
    file.path(
      outdir,
      paste0(LOCUS, "_exact_sample_key_signed_ld.tsv")
    ),
    sep = "\t"
  )
}

report <- capture.output({
  cat(
    paste0(TITLE, " exact-sample LD and consistency audit\n\n")
  )
  cat("SAIGE samples:", length(model_ids), "\n")
  cat("Covariate columns:", ncol(X), "\n")
  cat(
    "Covariates:",
    paste(colnames(X), collapse = ", "),
    "\n"
  )
  cat("Covariate-matrix rank:", X_qr$rank, "\n")
  cat("Variants:", ncol(G), "\n")
  cat(
    "Maximum absolute SAIGE-dosage frequency difference:",
    format(maximum_frequency_difference, scientific = TRUE),
    "\n\n"
  )
  print(metrics)
  cat("\nLead-variant raw diagnostic:\n")
  print(raw_table[lead_index])
  cat("\nLead-variant covariate-residualised diagnostic:\n")
  print(cov_table[lead_index])
  cat("\nDecision boundary:\n")
  cat(
    "No posterior fine-mapping model is fitted by this script. ",
    "Apply scripts/06_make_decision.py to the aggregate metrics.\n",
    sep = ""
  )
})

writeLines(
  report,
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_ld_audit_report.txt")
  )
)
cat(paste(report, collapse = "\n"), "\n")

writeLines(
  capture.output(sessionInfo()),
  file.path(
    outdir,
    paste0(LOCUS, "_exact_sample_ld_sessionInfo.txt")
  )
)

