#!/usr/bin/env Rscript
# Step 'coloc-generic': reusable Bayesian colocalisation (coloc.abf) of one GWAS table with one
# QTL table, with column names given on the command line (run with --help for the options).
# Priors default to p1 = p2 = 1e-4, p12 = 1e-5. The reported analyses use run_chr12_coloc_exact.R.

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

parse_args <- function(args) {
  if (length(args) == 0L || any(args %in% c("-h", "--help"))) {
    cat(paste(
      "Usage: Rscript scripts/03_coloc_generic.R",
      "--gwas GWAS.tsv --qtl QTL.tsv --out-prefix PREFIX --analysis LABEL",
      "--g-snp COL --g-beta COL --g-varbeta COL --g-maf COL",
      "--q-snp COL --q-beta COL --q-varbeta COL --q-maf COL",
      "[--gwas-n N] [--qtl-n N] [--gwas-case-fraction S]",
      "[--p1 1e-4] [--p2 1e-4] [--p12 1e-5]\n"
    ))
    quit(status = 0L)
  }
  if (length(args) %% 2L != 0L) {
    stop("Every command-line option must have a value")
  }
  keys <- sub("^--", "", args[seq.int(1L, length(args), by = 2L)])
  values <- args[seq.int(2L, length(args), by = 2L)]
  if (any(!startsWith(args[seq.int(1L, length(args), by = 2L)], "--"))) {
    stop("Options must use the --name value form")
  }
  result <- as.list(values)
  names(result) <- keys
  result
}

required_options <- c(
  "gwas", "qtl", "out-prefix", "analysis",
  "g-snp", "g-beta", "g-varbeta", "g-maf",
  "q-snp", "q-beta", "q-varbeta", "q-maf"
)

validate_columns <- function(table, columns, label) {
  missing <- setdiff(columns, names(table))
  if (length(missing) > 0L) {
    stop(sprintf("%s is missing columns: %s", label, paste(missing, collapse = ", ")))
  }
}

prepare_trait <- function(table, snp_col, beta_col, varbeta_col, maf_col, label) {
  validate_columns(table, c(snp_col, beta_col, varbeta_col, maf_col), label)
  result <- data.table(
    snp = as.character(table[[snp_col]]),
    beta = as.numeric(table[[beta_col]]),
    varbeta = as.numeric(table[[varbeta_col]]),
    MAF = as.numeric(table[[maf_col]])
  )
  result <- result[complete.cases(result)]
  if (anyDuplicated(result$snp)) {
    duplicates <- unique(result$snp[duplicated(result$snp)])
    stop(sprintf(
      "%s contains duplicate SNP identifiers (first examples: %s)",
      label,
      paste(head(duplicates, 5L), collapse = ", ")
    ))
  }
  if (any(result$varbeta <= 0)) stop(sprintf("%s contains varbeta <= 0", label))
  if (any(result$MAF <= 0 | result$MAF > 0.5)) {
    stop(sprintf("%s MAF values must be >0 and <=0.5", label))
  }
  result
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
missing_options <- setdiff(required_options, names(args))
if (length(missing_options) > 0L) {
  stop(sprintf("Missing required options: %s", paste(missing_options, collapse = ", ")))
}

gwas <- fread(args[["gwas"]])
qtl <- fread(args[["qtl"]])
gwas_prepared <- prepare_trait(
  gwas,
  args[["g-snp"]],
  args[["g-beta"]],
  args[["g-varbeta"]],
  args[["g-maf"]],
  "GWAS"
)
qtl_prepared <- prepare_trait(
  qtl,
  args[["q-snp"]],
  args[["q-beta"]],
  args[["q-varbeta"]],
  args[["q-maf"]],
  "QTL"
)

merged <- merge(
  gwas_prepared,
  qtl_prepared,
  by = "snp",
  suffixes = c("_gwas", "_qtl"),
  all = FALSE
)
if (nrow(merged) < 50L) {
  stop(sprintf(
    "Fewer than 50 complete, unique overlapping variants (%d found)",
    nrow(merged)
  ))
}

dataset_gwas <- list(
  snp = merged$snp,
  beta = merged$beta_gwas,
  varbeta = merged$varbeta_gwas,
  MAF = merged$MAF_gwas,
  type = "cc"
)
dataset_qtl <- list(
  snp = merged$snp,
  beta = merged$beta_qtl,
  varbeta = merged$varbeta_qtl,
  MAF = merged$MAF_qtl,
  type = "quant"
)

if ("gwas-n" %in% names(args)) dataset_gwas$N <- as.numeric(args[["gwas-n"]])
if ("qtl-n" %in% names(args)) dataset_qtl$N <- as.numeric(args[["qtl-n"]])
if ("gwas-case-fraction" %in% names(args)) {
  case_fraction <- as.numeric(args[["gwas-case-fraction"]])
  if (!is.finite(case_fraction) || case_fraction <= 0 || case_fraction >= 1) {
    stop("--gwas-case-fraction must be between 0 and 1")
  }
  dataset_gwas$s <- case_fraction
}

p1 <- if ("p1" %in% names(args)) as.numeric(args[["p1"]]) else 1e-4
p2 <- if ("p2" %in% names(args)) as.numeric(args[["p2"]]) else 1e-4
p12 <- if ("p12" %in% names(args)) as.numeric(args[["p12"]]) else 1e-5
if (any(!is.finite(c(p1, p2, p12))) || any(c(p1, p2, p12) <= 0)) {
  stop("Colocalisation priors must be finite and >0")
}

result <- coloc.abf(dataset_gwas, dataset_qtl, p1 = p1, p2 = p2, p12 = p12)
out_prefix <- args[["out-prefix"]]
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

summary <- data.table(
  ANALYSIS = args[["analysis"]],
  N_OVERLAP = nrow(merged),
  GWAS_N = ifelse(is.null(dataset_gwas$N), NA_real_, dataset_gwas$N),
  QTL_N = ifelse(is.null(dataset_qtl$N), NA_real_, dataset_qtl$N),
  GWAS_CASE_FRACTION = ifelse(is.null(dataset_gwas$s), NA_real_, dataset_gwas$s),
  P1 = p1,
  P2 = p2,
  P12 = p12,
  PP_H0 = as.numeric(result$summary[["PP.H0.abf"]]),
  PP_H1 = as.numeric(result$summary[["PP.H1.abf"]]),
  PP_H2 = as.numeric(result$summary[["PP.H2.abf"]]),
  PP_H3 = as.numeric(result$summary[["PP.H3.abf"]]),
  PP_H4 = as.numeric(result$summary[["PP.H4.abf"]])
)

fwrite(summary, paste0(out_prefix, "_summary.tsv"), sep = "\t")
fwrite(as.data.table(result$results), paste0(out_prefix, "_variant_posteriors.tsv"), sep = "\t")
