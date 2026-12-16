# STEP 00 (sample-identity check) - Do the ATT pfile genotypes belong to the right people?
# Compares each person's ATT-pfile genotypes with EVERY person's imputed dosage and
# reports whether their best match is themselves (correct) or someone else (sample swap).
suppressPackageStartupMessages(library(data.table))
LOCAL_ANCESTRY_DIR <- "/path/to/project/Post_GWAS/GWAS_analysis/09_local_ancestry"
setwd(LOCAL_ANCESTRY_DIR)
ga <- fread("att_gt.txt", header = FALSE);  sa <- readLines("att_samples.txt")
gv <- fread("vcf_ds.txt", header = FALSE);  sv <- readLines("vcf_samples.txt")
cat("Example IDs  ATT:", head(sa, 3), " | VCF:", head(sv, 3), "\n")

ka <- paste(ga$V1, ga$V2, ga$V3); kv <- paste(gv$V1, gv$V2, gv$V3)
common <- intersect(ka, kv)
att_alt_counts <- as.matrix(ga[match(common, ka), -(1:3)])
att_alt_counts <- matrix(sapply(strsplit(att_alt_counts, "[/|]"), function(z) if (any(z == ".")) NA else sum(z == "1")), nrow(att_alt_counts))
vcf_dosage <- matrix(as.numeric(as.matrix(gv[match(common, kv), -(1:3)])), length(common))
cat("Variants compared:", length(common), "\n")

# map ATT IDs to VCF IDs (exact, else strip FID_ prefix, else strip from both)
strip <- function(x) sub("^[^_]*_", "", x)
m <- match(sa, sv)
if (mean(is.na(m)) > 0.5) m <- match(strip(sa), sv)
if (mean(is.na(m)) > 0.5) m <- match(strip(sa), strip(sv))
cat("ATT samples matched to VCF:", sum(!is.na(m)), "of", length(sa), "\n")

ok <- which(!is.na(m))
self_r <- sapply(ok, function(j) cor(att_alt_counts[, j], vcf_dosage[, m[j]], use = "complete.obs"))
cat(sprintf("Own-sample correlation: median %.3f; persons with r < 0.8: %d\n",
            median(self_r), sum(self_r < 0.8)))

low <- ok[self_r < 0.8]
if (length(low)) {
  Vs <- scale(vcf_dosage); res <- rbindlist(lapply(low, function(j) {
    a <- att_alt_counts[, j]; keep <- !is.na(a)
    r <- as.vector(cor(a[keep], vcf_dosage[keep, ]))
    best <- which.max(r)
    data.table(ATT_id = sa[j], self_VCF_id = sv[m[j]], r_self = round(r[m[j]], 3),
               best_VCF_id = sv[best], r_best = round(r[best], 3))
  }))
  res[, verdict := ifelse(best_VCF_id == self_VCF_id, "own sample (data quality, not swap)",
                   ifelse(r_best > 0.95, "MATCHES ANOTHER PERSON (sample swap)", "no clear match"))]
  cat("\nVerdict for persons with r < 0.8:\n"); print(res[, .N, by = verdict])
  cat("\nFirst 10:\n"); print(head(res, 10))
  fwrite(res, "09b_att_identity_check.tsv", sep = "\t")
}
cat("\nHOW TO READ: if most low-r persons 'MATCH ANOTHER PERSON', genotypes and IDs are\n",
    "shuffled in the ATT pfile -> ATT and the PLINK conditional analysis would be affected.\n",
    "If their best match is themselves, it is a genotype-calling difference, not a swap.\n")
