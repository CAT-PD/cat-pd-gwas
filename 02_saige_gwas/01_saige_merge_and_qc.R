
suppressPackageStartupMessages(library(data.table))
# Merge SAIGE step 2 output, export in GWAS Catalog format, genomic inflation and lead loci.
# Usage: Rscript 01_saige_merge_and_qc.R <step2_dir> <out_dir>
args <- commandArgs(TRUE); STEP2_DIR <- args[1]; OUT_MERGE_DIR <- args[2]
keep <- c("CHR","POS","MarkerID","Allele1","Allele2","AF_Allele2","BETA","SE","p.value","N_case","N_ctrl")
cat("Reading SAIGE step 2 output...\n")
d <- rbindlist(lapply(1:22, function(c) fread(file.path(STEP2_DIR, sprintf("chr%d_CATPD.txt", c)), select = keep)))
d[, CHR := as.integer(sub("chr", "", CHR))]

# ---- GWAS Catalog file: SAIGE BETA and AF refer to Allele2 (ALT) ------------
gc <- d[, .(chromosome = CHR, base_pair_location = POS, effect_allele = Allele2, other_allele = Allele1,
            beta = BETA, standard_error = SE, effect_allele_frequency = AF_Allele2, p_value = p.value,
            variant_id = paste(CHR, POS, Allele1, Allele2, sep = ":"), rs_id = MarkerID, n = N_case + N_ctrl)]
fwrite(gc, file.path(OUT_MERGE_DIR, "SAIGE.GWASCatalog.tsv.gz"), sep = "\t")
cat("Variants:", nrow(d), "\n")

# ---- Genomic inflation, overall and by ALT-allele frequency -----------------
lam <- function(p) round(median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1), 3)
d[, AF_bin := cut(AF_Allele2, c(0,.01,.05,.15,.3,.5,.7,.85,.95,.99,1), include.lowest = TRUE)]
cat("\n=== Genomic inflation (lambda_GC), overall:", lam(d$p.value), "===\n")
print(d[, .(n = .N, lambda = lam(p.value)), by = AF_bin][order(AF_bin)])

# ---- Loci: greedy +/-500 kb around the strongest variants -------------------
loci <- function(x, thr) { s <- x[p.value < thr][order(p.value)]; out <- list()
  while (nrow(s)) { l <- s[1]; out[[length(out) + 1]] <- l; s <- s[!(CHR == l$CHR & abs(POS - l$POS) < 5e5)] }
  rbindlist(out) }
cols <- c("CHR","POS","MarkerID","Allele1","Allele2","AF_Allele2","BETA","SE","p.value")
L <- loci(d, 5e-8)
cat("\n=== Genome-wide significant loci (P<5e-8; lead per 1 Mb window) ===\n")
if (nrow(L)) print(L[, cols, with = FALSE], digits = 3) else cat("none\n")
fwrite(L[, cols, with = FALSE], file.path(OUT_MERGE_DIR, "06_loci.tsv"), sep = "\t")
S <- loci(d, 1e-6)
fwrite(S[, cols, with = FALSE], file.path(OUT_MERGE_DIR, "06_suggestive_loci_p1e-6.tsv"), sep = "\t")
cat("\nSuggestive loci (P<1e-6):", nrow(S), "- written to 06_suggestive_loci_p1e-6.tsv\n")
