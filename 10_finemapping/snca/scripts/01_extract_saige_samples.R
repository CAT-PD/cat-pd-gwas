#!/usr/bin/env Rscript

# Recover the exact analysis sample set from the fitted SAIGE null model.
# Participant identifiers are written only to the configured private directory.

options(stringsAsFactors = FALSE)
LOCUS <- Sys.getenv("LOCUS_LABEL", unset = "chr12")
TITLE <- Sys.getenv("LOCUS_TITLE", unset = "Chromosome 12")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 6L) {
  stop(
    "Usage: 01_extract_saige_samples.R ",
    "NULL_MODEL VCF_SAMPLE_LIST EXACT_SAMPLE_OUTPUT ",
    "EXCLUDED_OUTPUT REPORT_OUTPUT EXPECTED_N"
  )
}

null_file <- args[[1]]
vcf_sample_file <- args[[2]]
exact_file <- args[[3]]
excluded_file <- args[[4]]
report_file <- args[[5]]
expected_n <- as.integer(args[[6]])

if (!file.exists(null_file)) {
  stop("Null-model file is unreadable: ", null_file)
}
if (!file.exists(vcf_sample_file)) {
  stop("VCF sample list is unreadable: ", vcf_sample_file)
}
if (!is.finite(expected_n) || expected_n <= 1L) {
  stop("Invalid expected sample size")
}

vcf_ids <- scan(
  vcf_sample_file,
  what = character(),
  quiet = TRUE
)

if (anyDuplicated(vcf_ids)) {
  stop("Duplicate sample identifiers in VCF")
}

env <- new.env(parent = emptyenv())
loaded_objects <- load(null_file, envir = env)

candidates <- loaded_objects[
  vapply(
    loaded_objects,
    function(name) {
      object <- env[[name]]
      is.list(object) &&
        !is.null(object$sampleID) &&
        !is.null(object$X)
    },
    logical(1)
  )
]

if (length(candidates) != 1L) {
  stop(
    "Expected one SAIGE model object with sampleID and X; found: ",
    paste(candidates, collapse = ", ")
  )
}

model_name <- candidates[[1]]
model <- env[[model_name]]
sample_ids <- as.character(model$sampleID)
X <- as.matrix(model$X)

if (length(sample_ids) != expected_n) {
  stop(
    "Expected ", expected_n,
    " model sample IDs; found ", length(sample_ids)
  )
}
if (length(unique(sample_ids)) != expected_n) {
  stop("Duplicate identifiers in SAIGE null-model sampleID")
}
if (nrow(X) != expected_n) {
  stop(
    "Expected ", expected_n,
    " covariate-matrix rows; found ", nrow(X)
  )
}
if (!all(is.finite(X))) {
  stop("SAIGE null-model covariate design contains non-finite values")
}
if (qr(X)$rank != ncol(X)) {
  stop("SAIGE null-model covariate design is not full rank")
}
if (!all(sample_ids %in% vcf_ids)) {
  missing <- sample_ids[!(sample_ids %in% vcf_ids)]
  stop(
    "SAIGE model samples absent from VCF; first missing: ",
    missing[[1]]
  )
}

excluded <- vcf_ids[!(vcf_ids %in% sample_ids)]

dir.create(dirname(exact_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(report_file), recursive = TRUE, showWarnings = FALSE)
writeLines(sample_ids, exact_file)
writeLines(excluded, excluded_file)

trait_type <- if (!is.null(model$traitType)) {
  as.character(model$traitType)
} else {
  "not recorded"
}

report <- c(
  paste0(TITLE, " SAIGE null-model sample extraction"),
  "",
  paste0("Loaded objects: ", paste(loaded_objects, collapse = ", ")),
  paste0("Selected model object: ", model_name),
  paste0("VCF samples: ", length(vcf_ids)),
  paste0("Exact retained samples: ", length(sample_ids)),
  paste0("VCF samples excluded by SAIGE model: ", length(excluded)),
  paste0("Trait type: ", trait_type),
  paste0(
    "Covariate design dimensions: ",
    nrow(X), " x ", ncol(X)
  ),
  paste0("Covariate design rank: ", qr(X)$rank),
  paste0(
    "Covariate columns: ",
    paste(colnames(X), collapse = ", ")
  ),
  "",
  paste0("PASS: exact ", expected_n, "-person SAIGE sample set recovered"),
  "Participant identifiers are retained only in the private output directory."
)

writeLines(report, report_file)
cat(paste(report, collapse = "\n"), "\n")

