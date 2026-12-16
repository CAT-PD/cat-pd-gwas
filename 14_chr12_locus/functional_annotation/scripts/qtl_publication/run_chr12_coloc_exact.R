# Reported colocalisation analyses (step 'coloc'): coloc.abf of the CAT-PD SAIGE association at
# chromosome 12 with four brain QTL datasets (GTEx v8 amygdala ETNK1 and cortex LINC02955 eQTL,
# BrainSeq ST8SIA1 sQTL, CommonMind DLPFC LINC02955 sQTL). Variants are matched on
# chromosome:position and allele pair; GWAS case fraction from 2328 cases and 3931 controls.
# Output: QTL_DIR/coloc_results/ (per-comparison results and chr12_coloc_summary.tsv).
library(data.table)
library(coloc)

work <- Sys.getenv("QTL_DIR", unset = "output/QTL_lookup")

gwas_file <- file.path(work, "chr12_GWAS_for_QTL.tsv")

gtex_file <- file.path(
  work,
  "GTEx_v8/results/GTEx_brain_chr12_eQTL_labelled.tsv"
)

brainseq_file <- file.path(
  work,
  "eQTL_Catalogue/brain_sQTL/regional/BrainSeq_brain_QTD000055.chr12.tsv"
)

commonmind_file <- file.path(
  work,
  "eQTL_Catalogue/brain_sQTL/regional/CommonMind_DLPFC_naive_QTD000079.chr12.tsv"
)

outdir <- file.path(work, "coloc_results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

n_cases <- 2328
n_controls <- 3931
n_total <- n_cases + n_controls
case_fraction <- n_cases / n_total

cat("GWAS cases:", n_cases, "\n")
cat("GWAS controls:", n_controls, "\n")
cat("GWAS total:", n_total, "\n")
cat("GWAS case fraction:", case_fraction, "\n")

gwas <- fread(gwas_file)

required_gwas <- c(
  "CHR", "POS", "EA", "OA",
  "GWAS_BETA", "GWAS_SE", "GWAS_P",
  "VARIANT_ID", "RSID", "EAF", "N"
)

missing_gwas <- setdiff(required_gwas, names(gwas))

if (length(missing_gwas) > 0) {
  stop(
    "Missing GWAS columns: ",
    paste(missing_gwas, collapse = ", ")
  )
}

gwas[, CHR := as.character(CHR)]
gwas[, POS := as.integer(POS)]
gwas[, GWAS_BETA := as.numeric(GWAS_BETA)]
gwas[, GWAS_SE := as.numeric(GWAS_SE)]
gwas[, GWAS_P := as.numeric(GWAS_P)]
gwas[, EAF := as.numeric(EAF)]

gwas <- gwas[
  CHR == "12" &
  POS >= 22000000 &
  POS <= 23500000 &
  is.finite(GWAS_BETA) &
  is.finite(GWAS_SE) &
  GWAS_SE > 0 &
  is.finite(EAF) &
  EAF > 0 &
  EAF < 1
]

gwas[, SNP_KEY := paste(
  CHR,
  POS,
  pmin(EA, OA),
  pmax(EA, OA),
  sep = ":"
)]

if (anyDuplicated(gwas$SNP_KEY)) {
  stop("Duplicated GWAS SNP_KEY values detected")
}

run_coloc <- function(
  qtl,
  label,
  qtl_n = NULL
) {
  qtl[, CHR := as.character(CHR)]
  qtl[, POS := as.integer(POS)]
  qtl[, QTL_BETA := as.numeric(QTL_BETA)]
  qtl[, QTL_SE := as.numeric(QTL_SE)]
  qtl[, QTL_P := as.numeric(QTL_P)]
  qtl[, QTL_MAF := as.numeric(QTL_MAF)]

  qtl <- qtl[
    CHR == "12" &
    POS >= 22000000 &
    POS <= 23500000 &
    is.finite(QTL_BETA) &
    is.finite(QTL_SE) &
    QTL_SE > 0 &
    is.finite(QTL_MAF) &
    QTL_MAF > 0 &
    QTL_MAF < 1
  ]

  qtl[, SNP_KEY := paste(
    CHR,
    POS,
    pmin(REF, ALT),
    pmax(REF, ALT),
    sep = ":"
  )]

  # A molecular-trait file can contain repeated representations of
  # the same coordinate/allele combination. Retain the row with the
  # smallest QTL P value for each SNP_KEY.
  setorder(qtl, SNP_KEY, QTL_P)
  qtl <- qtl[!duplicated(SNP_KEY)]

  merged <- merge(
    gwas,
    qtl,
    by = "SNP_KEY",
    suffixes = c("_GWAS", "_QTL")
  )

  # Defensive check after merging.
  setorder(merged, SNP_KEY, QTL_P)
  merged <- merged[!duplicated(SNP_KEY)]

  if (nrow(merged) < 100) {
    stop(
      label,
      ": fewer than 100 overlapping variants: ",
      nrow(merged)
    )
  }

  qtl_sample_size <- qtl_n

  if (is.null(qtl_sample_size)) {
    if ("AN" %in% names(merged)) {
      qtl_sample_size <- round(
        median(as.numeric(merged$AN), na.rm = TRUE) / 2
      )
    } else {
      stop(label, ": QTL sample size could not be inferred")
    }
  }

  dataset1 <- list(
    beta = merged$GWAS_BETA,
    varbeta = merged$GWAS_SE^2,
    snp = merged$SNP_KEY,
    position = merged$POS_GWAS,
    MAF = pmin(merged$EAF, 1 - merged$EAF),
    N = n_total,
    type = "cc",
    s = case_fraction
  )

  dataset2 <- list(
    beta = merged$QTL_BETA,
    varbeta = merged$QTL_SE^2,
    snp = merged$SNP_KEY,
    position = merged$POS_QTL,
    MAF = merged$QTL_MAF,
    N = qtl_sample_size,
    type = "quant"
  )

  check_dataset(dataset1)
  check_dataset(dataset2)

  result <- coloc.abf(
    dataset1 = dataset1,
    dataset2 = dataset2,
    p1 = 1e-4,
    p2 = 1e-4,
    p12 = 1e-5
  )

  summary_row <- data.table(
    ANALYSIS = label,
    N_OVERLAP = nrow(merged),
    QTL_N = qtl_sample_size,
    PP_H0 = unname(result$summary["PP.H0.abf"]),
    PP_H1 = unname(result$summary["PP.H1.abf"]),
    PP_H2 = unname(result$summary["PP.H2.abf"]),
    PP_H3 = unname(result$summary["PP.H3.abf"]),
    PP_H4 = unname(result$summary["PP.H4.abf"])
  )

  fwrite(
    merged,
    file.path(
      outdir,
      paste0(label, "_harmonised_input.tsv")
    ),
    sep = "\t"
  )

  fwrite(
    as.data.table(result$results),
    file.path(
      outdir,
      paste0(label, "_variant_posteriors.tsv")
    ),
    sep = "\t"
  )

  return(summary_row)
}

gtex <- fread(gtex_file)

gtex_etnk1 <- gtex[
  TISSUE == "Brain_Amygdala" &
  sub("\\..*$", "", GENE_ID) == "ENSG00000139163"
]

gtex_linc <- gtex[
  TISSUE == "Brain_Cortex" &
  sub("\\..*$", "", GENE_ID) == "ENSG00000256995"
]

sqtl_columns <- c(
  "MOLECULAR_TRAIT_ID",
  "CHR",
  "POS",
  "REF",
  "ALT",
  "VARIANT_ID",
  "MA_SAMPLES",
  "QTL_MAF",
  "QTL_P",
  "QTL_BETA",
  "QTL_SE",
  "VARIANT_TYPE",
  "AC",
  "AN",
  "IMPUTATION_R2",
  "MOLECULAR_TRAIT_OBJECT_ID",
  "GENE_ID",
  "MEDIAN_TPM",
  "RSID"
)

brainseq <- fread(
  brainseq_file,
  header = FALSE,
  col.names = sqtl_columns
)

commonmind <- fread(
  commonmind_file,
  header = FALSE,
  col.names = sqtl_columns
)

brainseq_trait <- brainseq[
  MOLECULAR_TRAIT_ID ==
    "12:22287293:22333997:clu_47464_-"
]

commonmind_trait <- commonmind[
  MOLECULAR_TRAIT_ID ==
    "12:23057897:23126603:clu_15062_+"
]

results <- rbindlist(list(
  run_coloc(
    copy(gtex_etnk1),
    "GTEx_ETNK1_Brain_Amygdala"
  ),
  run_coloc(
    copy(gtex_linc),
    "GTEx_LINC02955_Brain_Cortex"
  ),
  run_coloc(
    copy(brainseq_trait),
    "BrainSeq_ST8SIA1_sQTL"
  ),
  run_coloc(
    copy(commonmind_trait),
    "CommonMind_LINC02955_sQTL"
  )
))

fwrite(
  results,
  file.path(outdir, "chr12_coloc_summary.tsv"),
  sep = "\t"
)

print(results)

cat(
  "\nSaved summary:",
  file.path(outdir, "chr12_coloc_summary.tsv"),
  "\n"
)
