#!/usr/bin/env Rscript

# CAT-PD beta-beta replication lookup: publication analysis
#
# Studies:
#   Nalls 2019 (European ancestry)
#   Foo 2020 (East Asian ancestry)
#   Kim 2024 (multi-ancestry)
#   Loesch 2021 (Latino ancestry)
#
# This script does not choose allele orientation empirically. CAT-PD beta
# allele semantics must be established independently from the raw SAIGE output
# or the conversion code and declared in config.R.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop(
    "Usage: Rscript CATPD_beta_beta.R /path/to/config.R",
    call. = FALSE
  )
}

CONFIG_FILE <- normalizePath(args[[1L]], mustWork = TRUE)
source(CONFIG_FILE, local = .GlobalEnv)

required_config <- c(
  "ANALYSIS_DIR",
  "CATPD_FILE",
  "CATPD_BETA_ALLELE_MODE",
  "NALLS_INDEX_FILE",
  "FOO_INDEX_FILE",
  "KIM_INDEX_FILE",
  "LOESCH_INDEX_FILE",
  "LEONARD_INDEX_FILE",
  "GENOME_BUILD",
  "EXCLUDE_PALINDROMIC",
  "COMPUTE_CATPD_MD5"
)

missing_config <- required_config[
  !vapply(required_config, exists, logical(1L), inherits = TRUE)
]
if (length(missing_config) > 0L) {
  stop(
    "Missing configuration value(s): ",
    paste(missing_config, collapse = ", "),
    call. = FALSE
  )
}

env_beta_mode <- Sys.getenv("CATPD_BETA_ALLELE_MODE", unset = "")
if (nzchar(env_beta_mode)) {
  CATPD_BETA_ALLELE_MODE <- env_beta_mode
}

valid_beta_modes <- c("labelled_effect", "labelled_other")
if (!CATPD_BETA_ALLELE_MODE %in% valid_beta_modes) {
  stop(
    paste0(
      "CATPD_BETA_ALLELE_MODE is unresolved. Establish from the raw SAIGE ",
      "output whether beta belongs to effect_allele or other_allele, then ",
      "set it to 'labelled_effect' or 'labelled_other'. Do not select the ",
      "mode from the observed concordance."
    ),
    call. = FALSE
  )
}

if (!isTRUE(EXCLUDE_PALINDROMIC)) {
  stop(
    paste0(
      "The analysis requires EXCLUDE_PALINDROMIC <- TRUE because the Nalls, Foo ",
      "and Loesch reference inputs do not contain sufficient information ",
      "to resolve A/T and C/G strand ambiguity safely."
    ),
    call. = FALSE
  )
}

required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing R package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE, scipen = 999)

INPUT_DIR <- file.path(ANALYSIS_DIR, "reference_inputs")
OUTPUT_DIR <- file.path(ANALYSIS_DIR, "outputs")
LOG_DIR <- file.path(ANALYSIS_DIR, "logs")
AUDIT_DIR <- file.path(ANALYSIS_DIR, "harmonisation_checks")
CODE_SNAPSHOT_DIR <- file.path(ANALYSIS_DIR, "code_snapshot")

for (path in c(
  ANALYSIS_DIR,
  INPUT_DIR,
  OUTPUT_DIR,
  LOG_DIR,
  AUDIT_DIR,
  CODE_SNAPSHOT_DIR
)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

input_paths <- c(
  CATPD_FILE,
  NALLS_INDEX_FILE,
  FOO_INDEX_FILE,
  KIM_INDEX_FILE,
  LOESCH_INDEX_FILE
)
missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
  stop(
    "Input file(s) not found:\n",
    paste(missing_inputs, collapse = "\n"),
    call. = FALSE
  )
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
SCRIPT_FILE <- if (length(script_arg) == 1L) {
  normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
} else {
  NA_character_
}

timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
cat("============================================================\n")
cat("CAT-PD beta-beta replication lookup\n")
cat("Started: ", timestamp, "\n", sep = "")
cat("Genome build: ", GENOME_BUILD, "\n", sep = "")
cat("CAT-PD beta allele mode: ", CATPD_BETA_ALLELE_MODE, "\n", sep = "")
cat("Palindromic policy: exclude all A/T and C/G variants\n")
cat("============================================================\n\n")

normalise_chr <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^chr", "", x, ignore.case = TRUE)
  suppressWarnings(as.integer(x))
}

normalise_allele <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[x %in% c("", ".", "NA", "N/A")] <- NA_character_
  x
}

reverse_complement_one <- function(allele) {
  if (is.na(allele) || !grepl("^[ACGT]+$", allele)) {
    return(NA_character_)
  }
  bases <- strsplit(chartr("ACGT", "TGCA", allele), "", fixed = TRUE)[[1L]]
  paste(rev(bases), collapse = "")
}

reverse_complement <- function(x) {
  vapply(x, reverse_complement_one, character(1L), USE.NAMES = FALSE)
}

is_palindromic_pair <- function(a1, a2) {
  a1 <- normalise_allele(a1)
  a2 <- normalise_allele(a2)
  single_snp <- !is.na(a1) & !is.na(a2) &
    nchar(a1) == 1L & nchar(a2) == 1L
  pair <- paste0(pmin(a1, a2), pmax(a1, a2))
  single_snp & pair %in% c("AT", "CG")
}

safe_md5 <- function(path, calculate = TRUE) {
  if (!calculate || is.na(path) || !file.exists(path)) {
    return(NA_character_)
  }
  unname(tools::md5sum(path))
}

snapshot_input <- function(source, destination_name) {
  destination <- file.path(INPUT_DIR, destination_name)
  source_md5 <- safe_md5(source)

  if (file.exists(destination)) {
    destination_md5 <- safe_md5(destination)
    if (!identical(source_md5, destination_md5)) {
      stop(
        paste0(
          "Frozen input already exists but differs from the source:\n",
          destination,
          "\nUse a new output directory rather than overwriting a frozen input."
        ),
        call. = FALSE
      )
    }
  } else {
    copied <- file.copy(source, destination, overwrite = FALSE)
    if (!copied) {
      stop("Could not snapshot input: ", source, call. = FALSE)
    }
  }
  normalizePath(destination, mustWork = TRUE)
}

# Freeze the small reference sets. The large CAT-PD file remains in place and
# is recorded in the manifest.
NALLS_SNAPSHOT <- snapshot_input(
  NALLS_INDEX_FILE,
  "nalls2019_index_historical.tsv"
)
FOO_SNAPSHOT <- snapshot_input(
  FOO_INDEX_FILE,
  "foo2020_index_historical.tsv"
)
KIM_SNAPSHOT <- snapshot_input(
  KIM_INDEX_FILE,
  "kim2024_index_historical_30.tsv"
)
LOESCH_SNAPSHOT <- snapshot_input(
  LOESCH_INDEX_FILE,
  "loesch2021_index_historical.tsv"
)
LEONARD_SNAPSHOT <- snapshot_input(
  LEONARD_INDEX_FILE,
  "leonard2025_index.tsv"
)

if (!is.na(SCRIPT_FILE)) {
  file.copy(
    SCRIPT_FILE,
    file.path(CODE_SNAPSHOT_DIR, basename(SCRIPT_FILE)),
    overwrite = TRUE
  )
}
file.copy(
  CONFIG_FILE,
  file.path(CODE_SNAPSHOT_DIR, "config_used.R"),
  overwrite = TRUE
)

cat("Loading CAT-PD SAIGE summary statistics...\n")
cat_raw <- fread(CATPD_FILE, showProgress = FALSE)

required_cat_columns <- c(
  "chromosome",
  "base_pair_location",
  "effect_allele",
  "other_allele",
  "beta",
  "standard_error",
  "p_value",
  "rs_id",
  "effect_allele_frequency"
)
missing_cat_columns <- setdiff(required_cat_columns, names(cat_raw))
if (length(missing_cat_columns) > 0L) {
  stop(
    "CAT-PD file is missing column(s): ",
    paste(missing_cat_columns, collapse = ", "),
    call. = FALSE
  )
}

cat_dt <- data.table(
  cat_row_id = seq_len(nrow(cat_raw)),
  cat_chr = normalise_chr(cat_raw$chromosome),
  cat_pos = suppressWarnings(as.integer(cat_raw$base_pair_location)),
  cat_labeled_effect_allele = normalise_allele(cat_raw$effect_allele),
  cat_labeled_other_allele = normalise_allele(cat_raw$other_allele),
  cat_beta = suppressWarnings(as.numeric(cat_raw$beta)),
  cat_se = suppressWarnings(as.numeric(cat_raw$standard_error)),
  cat_p = suppressWarnings(as.numeric(cat_raw$p_value)),
  cat_rs_id = trimws(as.character(cat_raw$rs_id)),
  cat_labeled_effect_eaf = suppressWarnings(
    as.numeric(cat_raw$effect_allele_frequency)
  )
)
rm(cat_raw)
invisible(gc())

cat_dt[
  cat_rs_id %in% c("", ".", "NA", "N/A"),
  cat_rs_id := NA_character_
]
cat_dt[, key := paste0(cat_chr, ":", cat_pos)]

if (CATPD_BETA_ALLELE_MODE == "labelled_effect") {
  cat_dt[, `:=`(
    cat_beta_allele = cat_labeled_effect_allele,
    cat_non_beta_allele = cat_labeled_other_allele,
    cat_beta_allele_frequency = cat_labeled_effect_eaf
  )]
} else {
  cat_dt[, `:=`(
    cat_beta_allele = cat_labeled_other_allele,
    cat_non_beta_allele = cat_labeled_effect_allele,
    cat_beta_allele_frequency = ifelse(
      is.na(cat_labeled_effect_eaf),
      NA_real_,
      1 - cat_labeled_effect_eaf
    )
  )]
}

cat_dt[, records_at_position := .N, by = key]
cat_dt[, records_for_rsid := .N, by = cat_rs_id]
cat_dt[is.na(cat_rs_id), records_for_rsid := NA_integer_]

cat_key_map <- cat_dt[records_at_position == 1L]
cat_rsid_map <- cat_dt[
  !is.na(cat_rs_id) & records_for_rsid == 1L
]

cat_columns_to_attach <- c(
  "cat_chr",
  "cat_pos",
  "cat_labeled_effect_allele",
  "cat_labeled_other_allele",
  "cat_beta_allele",
  "cat_non_beta_allele",
  "cat_beta",
  "cat_se",
  "cat_p",
  "cat_rs_id",
  "cat_labeled_effect_eaf",
  "cat_beta_allele_frequency"
)

read_three_column_reference <- function(
  file,
  study_id,
  expected_n
) {
  x <- fread(
    file,
    header = FALSE,
    fill = TRUE,
    blank.lines.skip = TRUE,
    showProgress = FALSE
  )
  if (ncol(x) != 3L) {
    stop(
      study_id,
      " reference must have exactly three columns: CHR:POS, allele, beta.",
      call. = FALSE
    )
  }
  setnames(x, c("source_chrpos", "ref_ea", "ref_beta"))
  x[, source_chrpos := trimws(as.character(source_chrpos))]
  split_position <- tstrsplit(
    sub("^chr", "", x$source_chrpos, ignore.case = TRUE),
    ":",
    fixed = TRUE,
    keep = 1:2
  )
  x[, `:=`(
    ref_chr = normalise_chr(split_position[[1L]]),
    ref_pos = suppressWarnings(as.integer(split_position[[2L]])),
    ref_ea = normalise_allele(ref_ea),
    ref_oa = NA_character_,
    ref_beta = suppressWarnings(as.numeric(ref_beta)),
    ref_se = NA_real_,
    ref_p = NA_real_,
    ref_eaf = NA_real_,
    ref_rs_id = NA_character_
  )]
  x[, key := paste0(ref_chr, ":", ref_pos)]
  x[, ref_order := seq_len(.N)]

  if (nrow(x) != expected_n) {
    stop(
      sprintf(
        "%s reference contains %d rows; expected %d.",
        study_id,
        nrow(x),
        expected_n
      ),
      call. = FALSE
    )
  }
  if (anyNA(x$ref_chr) || anyNA(x$ref_pos) ||
      anyNA(x$ref_ea) || anyNA(x$ref_beta)) {
    stop(study_id, " reference contains unparseable values.", call. = FALSE)
  }
  if (anyDuplicated(x$key)) {
    stop(study_id, " reference contains duplicate positions.", call. = FALSE)
  }
  x
}

read_kim_reference <- function(file) {
  x <- fread(file, showProgress = FALSE)
  required <- c(
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta_fe",
    "standard_error_fe",
    "p_value_fe",
    "effect_allele_frequency",
    "rs_id"
  )
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    stop(
      paste0(
        "Kim index table must contain fixed-effect fields. Missing: ",
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (nrow(x) != 30L) {
    stop(
      "Kim historical index table contains ",
      nrow(x),
      " rows; expected exactly 30.",
      call. = FALSE
    )
  }

  out <- data.table(
    source_chrpos = paste0(x$chromosome, ":", x$base_pair_location),
    ref_chr = normalise_chr(x$chromosome),
    ref_pos = suppressWarnings(as.integer(x$base_pair_location)),
    ref_rs_id_original = trimws(as.character(x$rs_id)),
    ref_rs_id = sub(":.*$", "", trimws(as.character(x$rs_id))),
    ref_ea = normalise_allele(x$effect_allele),
    ref_oa = normalise_allele(x$other_allele),
    ref_beta = suppressWarnings(as.numeric(x$beta_fe)),
    ref_se = suppressWarnings(as.numeric(x$standard_error_fe)),
    ref_p = suppressWarnings(as.numeric(x$p_value_fe)),
    ref_eaf = suppressWarnings(as.numeric(x$effect_allele_frequency))
  )
  out[
    ref_rs_id %in% c("", ".", "NA", "N/A"),
    ref_rs_id := NA_character_
  ]
  out[, key := paste0(ref_chr, ":", ref_pos)]
  out[, ref_order := seq_len(.N)]

  if (anyNA(out$ref_chr) || anyNA(out$ref_pos) ||
      anyNA(out$ref_ea) || anyNA(out$ref_oa) ||
      anyNA(out$ref_beta) || anyNA(out$ref_p)) {
    stop("Kim reference contains unparseable required values.", call. = FALSE)
  }
  nonmissing_rsid <- out$ref_rs_id[!is.na(out$ref_rs_id)]
  if (anyDuplicated(nonmissing_rsid)) {
    stop("Kim reference contains duplicate rsIDs.", call. = FALSE)
  }
  out
}

attach_catpd_by_position <- function(ref) {
  out <- copy(ref)
  idx <- match(out$key, cat_key_map$key)
  selected <- cat_key_map[idx]

  for (column in cat_columns_to_attach) {
    out[[column]] <- selected[[column]]
  }

  count_map <- cat_dt[, .(catpd_records_at_position = .N), by = key]
  out[, catpd_records_at_position :=
    count_map$catpd_records_at_position[
      match(key, count_map$key)
    ]]
  out[is.na(catpd_records_at_position), catpd_records_at_position := 0L]
  out[, found_in_catpd := !is.na(cat_chr)]
  out[, match_method := ifelse(
    found_in_catpd,
    "exact_GRCh38_position",
    ifelse(
      catpd_records_at_position > 1L,
      "unresolved_multiallelic_position",
      "not_found"
    )
  )]
  setorder(out, ref_order)
  out
}

attach_catpd_kim <- function(ref) {
  out <- copy(ref)

  rs_idx <- match(out$ref_rs_id, cat_rsid_map$cat_rs_id)
  selected_row <- cat_rsid_map$cat_row_id[rs_idx]
  method <- ifelse(!is.na(selected_row), "rs_id", NA_character_)

  unmatched <- which(is.na(selected_row))
  if (length(unmatched) > 0L) {
    key_idx <- match(out$key[unmatched], cat_key_map$key)
    fallback_rows <- cat_key_map$cat_row_id[key_idx]
    has_fallback <- !is.na(fallback_rows)
    selected_row[unmatched[has_fallback]] <- fallback_rows[has_fallback]
    method[unmatched[has_fallback]] <- "exact_GRCh38_position_fallback"
  }

  selected <- cat_dt[match(selected_row, cat_row_id)]
  for (column in cat_columns_to_attach) {
    out[[column]] <- selected[[column]]
  }

  out[, found_in_catpd := !is.na(cat_chr)]
  out[, match_method := ifelse(found_in_catpd, method, "not_found")]
  setorder(out, ref_order)
  out
}

harmonise_single_allele_reference <- function(dt) {
  out <- copy(dt)
  out[, ref_ea_complement := reverse_complement(ref_ea)]
  out[, palindromic := is_palindromic_pair(
    cat_beta_allele,
    cat_non_beta_allele
  )]

  out[, `:=`(
    match_direct = !is.na(ref_ea) & ref_ea == cat_beta_allele,
    match_swapped = !is.na(ref_ea) & ref_ea == cat_non_beta_allele,
    match_strand_direct =
      !is.na(ref_ea_complement) &
      ref_ea_complement == cat_beta_allele,
    match_strand_swapped =
      !is.na(ref_ea_complement) &
      ref_ea_complement == cat_non_beta_allele
  )]

  out[, n_orientation_matches :=
    as.integer(match_direct) +
    as.integer(match_swapped) +
    as.integer(match_strand_direct) +
    as.integer(match_strand_swapped)]

  out[, harmonisation_status := "not_found"]
  out[
    found_in_catpd & (is.na(ref_beta) | is.na(cat_beta)),
    harmonisation_status := "missing_beta"
  ]
  out[
    found_in_catpd & !is.na(ref_beta) & !is.na(cat_beta) & palindromic,
    harmonisation_status := "excluded_palindromic"
  ]

  eligible <- out$found_in_catpd &
    !is.na(out$ref_beta) &
    !is.na(out$cat_beta) &
    !out$palindromic

  out[
    eligible & n_orientation_matches == 0L,
    harmonisation_status := "allele_mismatch"
  ]
  out[
    eligible & n_orientation_matches > 1L,
    harmonisation_status := "ambiguous_orientation"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_direct,
    harmonisation_status := "direct"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_swapped,
    harmonisation_status := "swapped"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_strand_direct,
    harmonisation_status := "strand_direct"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_strand_swapped,
    harmonisation_status := "strand_swapped"
  ]

  out[, ref_beta_harmonised := NA_real_]
  out[
    harmonisation_status %in% c("direct", "strand_direct"),
    ref_beta_harmonised := ref_beta
  ]
  out[
    harmonisation_status %in% c("swapped", "strand_swapped"),
    ref_beta_harmonised := -ref_beta
  ]
  out[, flip_applied := harmonisation_status %in%
    c("swapped", "strand_swapped")]
  out
}

harmonise_two_allele_reference <- function(dt) {
  out <- copy(dt)
  out[, `:=`(
    ref_ea_complement = reverse_complement(ref_ea),
    ref_oa_complement = reverse_complement(ref_oa),
    palindromic = is_palindromic_pair(ref_ea, ref_oa)
  )]

  out[, `:=`(
    match_direct =
      ref_ea == cat_beta_allele &
      ref_oa == cat_non_beta_allele,
    match_swapped =
      ref_ea == cat_non_beta_allele &
      ref_oa == cat_beta_allele,
    match_strand_direct =
      ref_ea_complement == cat_beta_allele &
      ref_oa_complement == cat_non_beta_allele,
    match_strand_swapped =
      ref_ea_complement == cat_non_beta_allele &
      ref_oa_complement == cat_beta_allele
  )]

  for (column in c(
    "match_direct",
    "match_swapped",
    "match_strand_direct",
    "match_strand_swapped"
  )) {
    set(out, which(is.na(out[[column]])), column, FALSE)
  }

  out[, n_orientation_matches :=
    as.integer(match_direct) +
    as.integer(match_swapped) +
    as.integer(match_strand_direct) +
    as.integer(match_strand_swapped)]

  out[, harmonisation_status := "not_found"]
  out[
    found_in_catpd & (is.na(ref_beta) | is.na(cat_beta)),
    harmonisation_status := "missing_beta"
  ]
  out[
    found_in_catpd & !is.na(ref_beta) & !is.na(cat_beta) & palindromic,
    harmonisation_status := "excluded_palindromic"
  ]

  eligible <- out$found_in_catpd &
    !is.na(out$ref_beta) &
    !is.na(out$cat_beta) &
    !out$palindromic

  out[
    eligible & n_orientation_matches == 0L,
    harmonisation_status := "allele_mismatch"
  ]
  out[
    eligible & n_orientation_matches > 1L,
    harmonisation_status := "ambiguous_orientation"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_direct,
    harmonisation_status := "direct"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_swapped,
    harmonisation_status := "swapped"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_strand_direct,
    harmonisation_status := "strand_direct"
  ]
  out[
    eligible & n_orientation_matches == 1L & match_strand_swapped,
    harmonisation_status := "strand_swapped"
  ]

  out[, ref_beta_harmonised := NA_real_]
  out[
    harmonisation_status %in% c("direct", "strand_direct"),
    ref_beta_harmonised := ref_beta
  ]
  out[
    harmonisation_status %in% c("swapped", "strand_swapped"),
    ref_beta_harmonised := -ref_beta
  ]
  out[, flip_applied := harmonisation_status %in%
    c("swapped", "strand_swapped")]
  out
}

add_analysis_flags <- function(dt) {
  out <- copy(dt)
  out[, evaluable :=
    !is.na(ref_beta_harmonised) &
    !is.na(cat_beta) &
    is.finite(ref_beta_harmonised) &
    is.finite(cat_beta) &
    ref_beta_harmonised != 0 &
    cat_beta != 0]
  out[, concordant := as.logical(NA)]
  out[
    evaluable == TRUE,
    concordant := sign(ref_beta_harmonised) == sign(cat_beta)
  ]
  out[, nominal_any_direction := evaluable & !is.na(cat_p) & cat_p < 0.05]
  out[, nominal_concordant :=
    nominal_any_direction & !is.na(concordant) & concordant]
  out
}

calculate_summary <- function(dt, study_name, study_id) {
  eval <- dt[evaluable == TRUE]
  n_index <- nrow(dt)
  n_found <- sum(dt$found_in_catpd, na.rm = TRUE)
  n_evaluable <- nrow(eval)
  n_concordant <- sum(eval$concordant, na.rm = TRUE)

  concordance_percent <- if (n_evaluable > 0L) {
    100 * n_concordant / n_evaluable
  } else {
    NA_real_
  }
  binomial_p <- if (n_evaluable > 0L) {
    binom.test(
      n_concordant,
      n_evaluable,
      p = 0.5,
      alternative = "greater"
    )$p.value
  } else {
    NA_real_
  }
  pearson_r <- if (n_evaluable >= 3L) {
    cor(eval$ref_beta_harmonised, eval$cat_beta, method = "pearson")
  } else {
    NA_real_
  }
  pearson_p <- if (n_evaluable >= 3L) {
    cor.test(
      eval$ref_beta_harmonised,
      eval$cat_beta,
      method = "pearson"
    )$p.value
  } else {
    NA_real_
  }

  bonferroni_threshold <- if (n_evaluable > 0L) {
    0.05 / n_evaluable
  } else {
    NA_real_
  }
  n_nominal_any <- sum(eval$cat_p < 0.05, na.rm = TRUE)
  n_nominal_concordant <- sum(
    eval$cat_p < 0.05 & eval$concordant,
    na.rm = TRUE
  )
  n_bonferroni_any <- if (!is.na(bonferroni_threshold)) {
    sum(eval$cat_p < bonferroni_threshold, na.rm = TRUE)
  } else {
    NA_integer_
  }
  n_bonferroni_concordant <- if (!is.na(bonferroni_threshold)) {
    sum(
      eval$cat_p < bonferroni_threshold & eval$concordant,
      na.rm = TRUE
    )
  } else {
    NA_integer_
  }

  data.table(
    study_id = study_id,
    study = study_name,
    n_index = n_index,
    n_found = n_found,
    n_evaluable = n_evaluable,
    n_excluded_palindromic =
      sum(dt$harmonisation_status == "excluded_palindromic"),
    n_allele_mismatch =
      sum(dt$harmonisation_status == "allele_mismatch"),
    n_concordant = n_concordant,
    concordance_percent = concordance_percent,
    binomial_p_one_sided = binomial_p,
    pearson_r = pearson_r,
    pearson_p = pearson_p,
    n_nominal_any_direction = n_nominal_any,
    n_nominal_concordant = n_nominal_concordant,
    bonferroni_threshold = bonferroni_threshold,
    n_bonferroni_any_direction = n_bonferroni_any,
    n_bonferroni_concordant = n_bonferroni_concordant,
    catpd_beta_allele_mode = CATPD_BETA_ALLELE_MODE,
    genome_build = GENOME_BUILD
  )
}

make_plot <- function(dt, summary_row, study_name, study_id) {
  eval <- dt[evaluable == TRUE]
  if (nrow(eval) < 3L) {
    warning("Not enough evaluable variants to plot ", study_name)
    return(invisible(NULL))
  }

  annotation <- sprintf(
    paste0(
      "r = %.3f\n",
      "%d/%d concordant (%.1f%%)\n",
      "one-sided binomial p = %.2e"
    ),
    summary_row$pearson_r,
    summary_row$n_concordant,
    summary_row$n_evaluable,
    summary_row$concordance_percent,
    summary_row$binomial_p_one_sided
  )

  plot_object <- ggplot(
    eval,
    aes(x = ref_beta_harmonised, y = cat_beta)
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.4
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dotted",
      colour = "firebrick",
      linewidth = 0.6
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      colour = "navy",
      fill = "lightblue",
      alpha = 0.25,
      linewidth = 0.7
    ) +
    geom_point(
      aes(colour = concordant),
      size = 2.3,
      alpha = 0.85
    ) +
    scale_colour_manual(
      values = c("TRUE" = "#2166AC", "FALSE" = "#B2182B"),
      labels = c("TRUE" = "Concordant", "FALSE" = "Discordant"),
      name = NULL
    ) +
    annotate(
      "text",
      x = Inf,
      y = -Inf,
      hjust = 1.05,
      vjust = -0.25,
      label = annotation,
      size = 3.3
    ) +
    labs(
      x = paste0(study_name, " beta (harmonised to CAT-PD beta allele)"),
      y = "CAT-PD SAIGE beta",
      title = paste0("Effect-size comparison: CAT-PD vs ", study_name)
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(OUTPUT_DIR, paste0("beta_beta_", study_id, ".png")),
    plot_object,
    width = 6.5,
    height = 6.0,
    dpi = 300
  )
  ggsave(
    file.path(OUTPUT_DIR, paste0("beta_beta_", study_id, ".pdf")),
    plot_object,
    width = 6.5,
    height = 6.0
  )
}

write_study_outputs <- function(dt, summary_row, study_name, study_id) {
  fwrite(
    dt,
    file.path(OUTPUT_DIR, paste0(study_id, "_full_lookup.tsv")),
    sep = "\t",
    na = "NA"
  )
  fwrite(
    dt[evaluable == TRUE],
    file.path(OUTPUT_DIR, paste0(study_id, "_evaluable.tsv")),
    sep = "\t",
    na = "NA"
  )
  fwrite(
    summary_row,
    file.path(OUTPUT_DIR, paste0(study_id, "_summary.tsv")),
    sep = "\t",
    na = "NA"
  )

  text_file <- file.path(
    OUTPUT_DIR,
    paste0(study_id, "_summary.txt")
  )
  con <- file(text_file, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(c(
    paste0("CAT-PD vs ", study_name, ""),
    paste0("CAT-PD beta allele mode: ", CATPD_BETA_ALLELE_MODE),
    paste0("Index variants: ", summary_row$n_index),
    paste0("Found in CAT-PD: ", summary_row$n_found),
    paste0("Evaluable after harmonisation: ", summary_row$n_evaluable),
    paste0(
      "Excluded palindromic: ",
      summary_row$n_excluded_palindromic
    ),
    paste0("Allele mismatches: ", summary_row$n_allele_mismatch),
    sprintf(
      "Directional concordance: %d/%d (%.1f%%)",
      summary_row$n_concordant,
      summary_row$n_evaluable,
      summary_row$concordance_percent
    ),
    sprintf(
      "One-sided binomial p: %.6g",
      summary_row$binomial_p_one_sided
    ),
    sprintf("Pearson r: %.6f", summary_row$pearson_r),
    sprintf("Pearson p: %.6g", summary_row$pearson_p),
    paste0(
      "CAT-PD nominal p<0.05, any direction: ",
      summary_row$n_nominal_any_direction
    ),
    paste0(
      "CAT-PD nominal p<0.05, concordant: ",
      summary_row$n_nominal_concordant
    ),
    sprintf(
      "Bonferroni threshold: %.6g",
      summary_row$bonferroni_threshold
    ),
    paste0(
      "Bonferroni significant, any direction: ",
      summary_row$n_bonferroni_any_direction
    ),
    paste0(
      "Bonferroni significant, concordant: ",
      summary_row$n_bonferroni_concordant
    )
  ), con = con)

  make_plot(dt, summary_row, study_name, study_id)
}

run_single_allele_study <- function(
  file,
  study_name,
  study_id,
  expected_n
) {
  cat("\nProcessing ", study_name, "...\n", sep = "")
  ref <- read_three_column_reference(file, study_id, expected_n)
  lookup <- attach_catpd_by_position(ref)
  lookup <- harmonise_single_allele_reference(lookup)
  lookup <- add_analysis_flags(lookup)
  summary_row <- calculate_summary(lookup, study_name, study_id)
  write_study_outputs(lookup, summary_row, study_name, study_id)
  print(summary_row)
  list(lookup = lookup, summary = summary_row)
}

run_kim_study <- function(file) {
  study_name <- "Kim 2024 (multi-ancestry)"
  study_id <- "kim2024"
  cat("\nProcessing ", study_name, "...\n", sep = "")
  ref <- read_kim_reference(file)
  lookup <- attach_catpd_kim(ref)
  lookup <- harmonise_two_allele_reference(lookup)
  lookup <- add_analysis_flags(lookup)
  summary_row <- calculate_summary(lookup, study_name, study_id)
  write_study_outputs(lookup, summary_row, study_name, study_id)
  print(summary_row)
  list(lookup = lookup, summary = summary_row)
}

nalls_result <- run_single_allele_study(
  NALLS_SNAPSHOT,
  "Nalls 2019 (European ancestry)",
  "nalls2019",
  90L
)
foo_result <- run_single_allele_study(
  FOO_SNAPSHOT,
  "Foo 2020 (East Asian ancestry)",
  "foo2020",
  65L
)
kim_result <- run_kim_study(KIM_SNAPSHOT)
leonard_result <- run_single_allele_study(
  LEONARD_SNAPSHOT,
  "Leonard 2025 (European ancestry)",
  "leonard2025",
  157L
)
loesch_result <- run_single_allele_study(
  LOESCH_SNAPSHOT,
  "Loesch 2021 (Latino ancestry)",
  "loesch2021",
  69L
)

combined_summary <- rbindlist(list(
  leonard_result$summary,
  nalls_result$summary,
  foo_result$summary,
  kim_result$summary,
  loesch_result$summary
), use.names = TRUE, fill = TRUE)

fwrite(
  combined_summary,
  file.path(OUTPUT_DIR, "replication_combined_summary.tsv"),
  sep = "\t",
  na = "NA"
)

status_count <- function(lookup, study_label) {
  counts <- lookup[, .N, by = harmonisation_status]
  counts[, study := study_label]
  counts[, .(study, harmonisation_status, N)]
}

status_tables <- rbindlist(list(
  status_count(nalls_result$lookup, "Nalls 2019"),
  status_count(foo_result$lookup, "Foo 2020"),
  status_count(kim_result$lookup, "Kim 2024"),
  status_count(loesch_result$lookup, "Loesch 2021")
), use.names = TRUE)

fwrite(
  status_tables,
  file.path(AUDIT_DIR, "harmonisation_status_counts.tsv"),
  sep = "\t",
  na = "NA"
)

manifest_paths <- c(
  CATPD_FILE,
  NALLS_SNAPSHOT,
  FOO_SNAPSHOT,
  KIM_SNAPSHOT,
  LOESCH_SNAPSHOT,
  CONFIG_FILE,
  SCRIPT_FILE
)
manifest_paths <- manifest_paths[
  !is.na(manifest_paths) & file.exists(manifest_paths)
]

manifest <- data.table(
  role = c(
    "CAT-PD SAIGE summary statistics",
    "Nalls index snapshot",
    "Foo index snapshot",
    "Kim index snapshot",
    "Loesch index snapshot",
    "Configuration",
    if (!is.na(SCRIPT_FILE)) "R script" else NULL
  ),
  path = normalizePath(manifest_paths, mustWork = TRUE),
  size_bytes = file.info(manifest_paths)$size,
  modified_time = format(
    file.info(manifest_paths)$mtime,
    "%Y-%m-%d %H:%M:%S %Z"
  )
)
manifest[, md5 := vapply(
  seq_len(.N),
  function(i) {
    calculate <- role[[i]] != "CAT-PD SAIGE summary statistics" ||
      isTRUE(COMPUTE_CATPD_MD5)
    safe_md5(path[[i]], calculate = calculate)
  },
  character(1L)
)]

fwrite(
  manifest,
  file.path(LOG_DIR, "input_and_code_manifest.tsv"),
  sep = "\t",
  na = "NA"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "R_sessionInfo.txt")
)

run_metadata <- c(
  paste0("started=", timestamp),
  paste0("finished=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("genome_build=", GENOME_BUILD),
  paste0("catpd_beta_allele_mode=", CATPD_BETA_ALLELE_MODE),
  "palindromic_policy=exclude_all_AT_and_CG",
  paste0("catpd_file=", normalizePath(CATPD_FILE, mustWork = TRUE)),
  paste0("config_file=", CONFIG_FILE)
)
writeLines(run_metadata, file.path(LOG_DIR, "run_metadata.txt"))

cat("\n============================================================\n")
cat("Analysis completed successfully.\n")
cat("Combined summary:\n")
print(combined_summary)
cat("\nOutputs: ", OUTPUT_DIR, "\n", sep = "")
cat("Audit: ", AUDIT_DIR, "\n", sep = "")
cat("Logs: ", LOG_DIR, "\n", sep = "")
cat("============================================================\n")

