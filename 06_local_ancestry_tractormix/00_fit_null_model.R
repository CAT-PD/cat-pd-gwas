## fit_null_model.R — bundled with the lagwas package.
## Filled in by lagwas.subcmd.model via str.format().
##
## Auto-detects dense vs sparse GRM (genetic relationship matrix):
##   - If <grm_prefix>.grm.bin exists → load dense triangular binary
##   - Else if <grm_prefix>.grm.sp  exists → load sparse (i j value text)
##
## Placeholders: 16 CATPD_R12_unrelated covariate_tractor.txt IID
##               DISEASE SEX + AGE + GCTA_PC1 + GCTA_PC2 + GCTA_PC3 + GCTA_PC4 + GCTA_PC5 + GCTA_PC6 + GCTA_PC7 + GCTA_PC8 + GCTA_PC9 + GCTA_PC10 binomial /path/to/project/analysis/TRACTORMIX_conditional/Model_Null.rds

suppressPackageStartupMessages({
    library(GMMAT)
    library(Matrix)
    library(data.table)
})

# set compute resources
Sys.setenv(OMP_NUM_THREADS      = 16)
Sys.setenv(OPENBLAS_NUM_THREADS = 16)
Sys.setenv(MKL_NUM_THREADS      = 16)

# set paths
grm_prefix <- "/path/to/cohort_data/CATPD_GWAS/ANALYSIS/LAGWAS/CATPD_R12_unrelated"
dense_path  <- paste0(grm_prefix, ".grm.bin")
sparse_path <- paste0(grm_prefix, ".grm.sp")
id_path     <- paste0(grm_prefix, ".grm.id")


## ---------------------------------------------------------------------------
## Load the genetic relationship matrix (GRM) produced by GCTA.
## Sample order is defined by the .grm.id file; the GRM rows/cols follow it.
## Prefers the dense binary GRM; falls back to the sparse GRM if absent.
## ---------------------------------------------------------------------------

cat("Loading GRM ids:", id_path, "\n")
grm_ids <- fread(id_path, header = FALSE)
ids <- as.character(grm_ids$V2) # V2 = IID
n   <- length(ids)
cat("  N samples in GRM:", n, "\n")

## --- Dense GRM (GCTA .grm.bin) ---------------------------------------------
if (file.exists(dense_path)) {
    cat("Loading DENSE GRM:", dense_path, "\n")
    grm_bin <- readBin(dense_path, what = numeric(),
                       n = n * (n + 1) / 2, size = 4)
    GRM <- matrix(0, n, n)
    k <- 1
    for (i in 1:n) {
        GRM[i, 1:i] <- grm_bin[k:(k + i - 1)]
        GRM[1:i, i] <- grm_bin[k:(k + i - 1)]
        k <- k + i
    }
    rownames(GRM) <- ids; colnames(GRM) <- ids
    cat("Dense GRM dim:", dim(GRM), "\n")

## --- Sparse GRM (GCTA sparse text format) ----------------------------------
} else if (file.exists(sparse_path)) {
    cat("Loading SPARSE GRM:", sparse_path, "\n")
    ## gcta64 sparse GRM format is 3-column: i j value (1-indexed,
    ## diagonal + lower triangle only).
    sp <- fread(sparse_path, header = FALSE,
                col.names = c("i", "j", "x"))
    GRM <- sparseMatrix(
        i         = sp$i,
        j         = sp$j,
        x         = sp$x,
        dims      = c(n, n),
        symmetric = TRUE,
        dimnames  = list(ids, ids)
    )
    cat("Sparse GRM dim:", dim(GRM),
        "non-zeros:", length(GRM@x), "\n")
        
## --- Neither file found ----------------------------------------------------
} else {
    stop(sprintf("Neither %s nor %s exists. Did `lagwas prepare --gcta` run?",
                 dense_path, sparse_path))
}

cat("Loading covariates:", "/path/to/cohort_data/CATPD_GWAS/ANALYSIS/LAGWAS/covariate_tractor.txt", "\n")
df <- as.data.frame(fread("/path/to/cohort_data/CATPD_GWAS/ANALYSIS/LAGWAS/covariate_tractor.txt", header = TRUE))

## Validate that the user-supplied --id-col actually exists
id_col_name <- "IID"
if (!(id_col_name %in% colnames(df))) {
    cat("\n[lagwas model] ERROR: id-col '", id_col_name,
        "' not found in covariate file.\n", sep = "")
    cat("Columns present: ",
        paste(colnames(df), collapse = ", "), "\n", sep = "")
    cat("Pass the right one via --id-col (common choices: ID, IID, FID).\n")
    stop("id-col mismatch")
}

## Validate phenotype + covariates exist too — saves a lot of time
needed <- c("DISEASE", strsplit("SEX + AGE + GCTA_PC1 + GCTA_PC2 + GCTA_PC3 + GCTA_PC4 + GCTA_PC5 + GCTA_PC6 + GCTA_PC7 + GCTA_PC8 + GCTA_PC9 + GCTA_PC10", " *\\+ *")[[1]])
needed <- needed[needed != "1"]
missing <- setdiff(needed, colnames(df))
if (length(missing) > 0) {
    cat("\n[lagwas model] ERROR: missing column(s) in covariate file: ",
        paste(missing, collapse = ", "), "\n", sep = "")
    cat("Columns present: ",
        paste(colnames(df), collapse = ", "), "\n", sep = "")
    stop("covariate column mismatch")
}

df[[id_col_name]] <- as.character(df[[id_col_name]])

common_ids <- intersect(df[[id_col_name]], ids)
cat("Samples in covar :", nrow(df), "\n")
cat("Samples in GRM   :", length(ids), "\n")
cat("Overlap          :", length(common_ids), "\n")

if (length(common_ids) == 0) {
    stop("No overlap between covar IDs and GRM IDs. Check --id-col and that ",
         "the covar file uses the same sample IDs as the GRM .grm.id file.")
}

df  <- df[match(common_ids, df[[id_col_name]]), ]
GRM <- GRM[common_ids, common_ids]
stopifnot(all(df[[id_col_name]] == rownames(GRM)))

## ── Phenotype coding (binomial only) ──────────────────────────────
## GMMAT expects 0/1 for binomial. Plink uses 1=control, 2=case.
## Mode is set by --pheno-coding: "plink", "01", or "auto".
pheno_coding <- "plink"
family_name  <- "binomial"

if (family_name == "binomial") {
    pheno_vec <- df[["DISEASE"]]
    uniq <- sort(unique(pheno_vec[!is.na(pheno_vec)]))
    cat("Phenotype unique values (non-NA):",
        paste(uniq, collapse = ", "), "\n")

    do_recode <- FALSE
    if (pheno_coding == "plink") {
        do_recode <- TRUE
    } else if (pheno_coding == "01") {
        do_recode <- FALSE
    } else {   # auto
        if (identical(uniq, c(1, 2))) {
            cat("[lagwas model] Auto-detected plink coding (1/2). Recoding to 0/1.\n")
            do_recode <- TRUE
        } else if (identical(uniq, c(0, 1)) || identical(uniq, c(0)) || identical(uniq, c(1))) {
            cat("[lagwas model] Auto-detected 0/1 coding. Using as-is.\n")
            do_recode <- FALSE
        } else {
            stop("Cannot auto-detect phenotype coding. Unique values: ",
                 paste(uniq, collapse = ", "),
                 ". Pass --pheno-coding plink|01 explicitly.")
        }
    }

    if (do_recode) {
        ## 1 → 0 (control), 2 → 1 (case). Anything else → NA.
        recoded <- ifelse(pheno_vec == 1, 0,
                   ifelse(pheno_vec == 2, 1, NA))
        n_dropped <- sum(is.na(recoded)) - sum(is.na(pheno_vec))
        if (n_dropped > 0) {
            cat("[lagwas model] WARN: ", n_dropped,
                " phenotype value(s) outside {1,2} set to NA.\n", sep = "")
        }
        df[["DISEASE"]] <- recoded
        cat("Recoded phenotype distribution: ",
            "controls=", sum(recoded == 0, na.rm = TRUE),
            " cases=",    sum(recoded == 1, na.rm = TRUE),
            " NA=",       sum(is.na(recoded)), "\n", sep = "")
    }
}

cat("Phenotype mean (DISEASE):", mean(df[["DISEASE"]], na.rm = TRUE), "\n")

cat("Fitting null model with formula: DISEASE ~ SEX + AGE + GCTA_PC1 + GCTA_PC2 + GCTA_PC3 + GCTA_PC4 + GCTA_PC5 + GCTA_PC6 + GCTA_PC7 + GCTA_PC8 + GCTA_PC9 + GCTA_PC10\n")
cat("GRM class:", class(GRM)[1], "\n")
formula_str <- as.formula("DISEASE ~ SEX + AGE + GCTA_PC1 + GCTA_PC2 + GCTA_PC3 + GCTA_PC4 + GCTA_PC5 + GCTA_PC6 + GCTA_PC7 + GCTA_PC8 + GCTA_PC9 + GCTA_PC10")

Model_Null <- glmmkin(
    fixed   = formula_str,
    data    = df,
    id      = "IID",
    kins    = GRM,
    family  = binomial(),
    verbose = TRUE
)

cat("Fixed-effect coefficients:\n")
print(Model_Null$coefficients)

saveRDS(Model_Null, "/path/to/project/analysis/TRACTORMIX_conditional/Model_Null.rds")
cat("Saved null model to: /path/to/project/analysis/TRACTORMIX_conditional/Model_Null.rds\n")
