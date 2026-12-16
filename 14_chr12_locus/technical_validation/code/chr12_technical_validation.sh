#!/usr/bin/env bash
# Technical checks of the chromosome 12 association (rs10743448, rs78334131):
#  1 WGS association (independent genotyping technology), allele frequencies and HWE in controls
#  2 concordance of array-imputed dosages with WGS genotypes in the same participants
#  3 chip (Sentrix barcode) structure: case/control imbalance and association adjusted for chip
#  4 risk-allele frequencies in cases and controls by country
# Only summary results are written. Usage: bash chr12_technical_validation.sh
set -euo pipefail
OUT=/path/to/project/analysis/chr12_technical_validation; mkdir -p $OUT; cd $OUT
W=/path/to/cohort_data/CAT-PD/DATA/WGS/GP2R12; KEY=$W/wgs_master_key_GP2_Release12.txt
M=/path/to/cohort_data/GWAS_FILES/apr5/input/meta
I=/path/to/cohort_data/CAT-PD/DATA/CATPD_Central_Asia_Transcaucasia_idats/IMPUTED_GENOTOOLS_Sept_2025/GP2R12
RS=/path/to/cohort_data/miniconda3/envs/tractormix/bin/Rscript
REG="--chr 12 --from-bp 23030100 --to-bp 23030920 --set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 100 missing"
echo "== 1. WGS: extract region and test association"
awk 'BEGIN{OFS="\t"} NR==1{$1="IID"; print "#FID", $0; next} {print $1, $0}' $M/WGS_CATPD_covariate_for_plink.cov > wgs_cov.txt
WC=$OUT/wgs_cov.txt
plink2 --pfile $W/plink_pfiles/chr12 $REG --keep <(awk 'NR>1{print $1, $1}' $M/WGS_CATPD_covariate_for_plink.cov) \
  --pheno $WC --pheno-name DISEASE \
  --covar $WC --covar-name SEX,AGE,PC1-PC10 --covar-variance-standardize \
  --glm hide-covar firth-fallback cols=+a1freq,+a1freqcc,+a1countcc,+ci --geno-counts --missing variant-only \
  --export A --out wgs > /dev/null
plink2 --pfile $W/plink_pfiles/chr12 $REG --keep <(awk 'NR>1 && $3==1{print $1, $1}' $M/WGS_CATPD_covariate_for_plink.cov) --hardy midp --out wgs_controls > /dev/null
echo "== 2-4. imputed dosages (three strata; files are not indexed, so each takes a few minutes)"
for s in CAS EUR MDE; do
  plink2 --vcf $I/$s/unzipped/chr12.dose.vcf.gz dosage=DS $REG --export A --out imp_$s > /dev/null && echo "  $s done"
done
$RS - <<'RCODE'
suppressPackageStartupMessages(library(data.table))
M <- "/path/to/cohort_data/GWAS_FILES/apr5/input/meta"; KEY <- "/path/to/cohort_data/CAT-PD/DATA/WGS/GP2R12/wgs_master_key_GP2_Release12.txt"
risk <- function(raw) {            # risk-allele (C) dosage for each variant, from a PLINK .raw file
  d <- fread(raw); v <- grep("(^|:)(23030918|23030103):", names(d), value = TRUE); out <- data.table(IID = as.character(d$IID))
  for (x in v) { pos <- if (grepl("23030918", x)) "rs10743448" else "rs78334131"; a <- sub(".*_", "", x)
    set(out, j = pos, value = if (a == "C") d[[x]] else 2 - d[[x]]) }
  out }
arr <- function(id) sub("^.*?([0-9]{12}_R[0-9]{2}C[0-9]{2}).*$", "\\1", id)
fit <- function(d, v, extra = "") tryCatch(fit0(d, v, extra), error = function(e) paste("not estimable:", conditionMessage(e)))
fit0 <- function(d, v, extra = "") { f <- as.formula(paste("y ~", v, "+ SEX + AGE +", paste0("PC", 1:10, collapse = "+"), extra))
  m <- suppressWarnings(glm(f, binomial, data = d)); s <- summary(m)$coefficients[v, ]
  sprintf("OR %.2f (%.2f-%.2f), P = %.2g, n = %d (%d cases)", exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), s[4], nobs(m), sum(m$y)) }
cat("\n=== 1. WGS association (risk allele C), plink2 glm and logistic regression ===\n")
for (f in list.files(".", "^wgs\\.DISEASE\\.glm")) print(fread(f)[grepl("23030918|23030103", ID)])
wc <- fread(file.path(M, "WGS_CATPD_covariate_for_plink.cov")); setnames(wc, 1, "IID"); wg <- risk("wgs.raw")
wd <- merge(wc, wg, by = "IID"); wd[, y := DISEASE - 1]
for (v in c("rs10743448", "rs78334131")) cat(v, ":", fit(wd, v), "\n")
cat("\nHWE in WGS controls:\n"); print(fread("wgs_controls.hardy"))
cat("\nWGS call rate:\n"); print(fread("wgs.vmiss")[, .(ID, MISSING_CT, OBS_CT, F_MISS)])
cat("\n=== 2. imputed (array) vs WGS genotypes in the same participants ===\n")
im <- rbindlist(lapply(c("CAS", "EUR", "MDE"), function(s) risk(paste0("imp_", s, ".raw"))[, stratum := s]))
im[, IID := arr(IID)]
k <- fread(KEY, sep = "\t", fill = TRUE)[!is.na(SentrixBarcode_A) & SentrixPosition_A != ""]
k[, array := paste0(format(as.numeric(SentrixBarcode_A), scientific = FALSE, trim = TRUE), "_", SentrixPosition_A)]
k <- unique(k[, .(GP2ID, array)])
cmp <- merge(merge(im, k, by.x = "IID", by.y = "array"), wg, by.x = "GP2ID", by.y = "IID", suffixes = c("_imp", "_wgs"))
for (v in c("rs10743448", "rs78334131")) for (s in c("CAS", "EUR", "MDE", "all")) {
  x <- if (s == "all") cmp else cmp[stratum == s]; a <- x[[paste0(v, "_imp")]]; b <- x[[paste0(v, "_wgs")]]; ok <- is.finite(a) & is.finite(b)
  cat(sprintf("%-11s %-4s n=%5d  r2(dosage, WGS)=%.3f  best-guess concordance=%.4f  discordant genotypes=%d\n", v, s, sum(ok),
              cor(a[ok], b[ok])^2, mean(round(a[ok]) == b[ok]), sum(round(a[ok]) != b[ok]))) }
cat("\n=== 3. chip (Sentrix barcode) structure in the GWAS sample ===\n")
gc <- fread(file.path(M, "CATPD_covariate_for_plink.cov")); setnames(gc, 1, "IID"); gc[, IID := as.character(IID)]
d <- merge(gc, unique(im[, .(IID, rs10743448, rs78334131, stratum)], by = "IID"), by = "IID"); d[, y := DISEASE - 1]
d[, chip := sub("_.*", "", IID)]
cs <- d[, .(n = .N, cases = sum(y)), by = chip][, frac := cases / n]
cat(sprintf("chips: %d | median samples/chip: %.0f | chips with only cases: %d (%d samples) | only controls: %d (%d samples)\n",
            nrow(cs), median(cs$n), sum(cs$frac == 1), sum(cs[frac == 1]$n), sum(cs$frac == 0), sum(cs[frac == 0]$n)))
for (v in c("rs10743448", "rs78334131")) {
  cat(v, "| GWAS covariates            :", fit(d, v), "\n")
  cat(v, "| + chip fixed effects       :", fit(d, v, "+ factor(chip)"), "\n")
  cat(v, "| mixed chips only (0<frac<1):", fit(d[chip %in% cs[frac > 0 & frac < 1]$chip], v, "+ factor(chip)"), "\n") }
cat("\n=== 4. risk-allele (C) frequency by country, cases and controls ===\n")
pop <- fread(file.path(M, "CATPD_covariate_for_qc.pop")); setnames(pop, c("IID", "country"))
d <- merge(d, pop, by = "IID")
print(d[, .(n = .N, RAF_rs10743448_controls = round(mean(rs10743448[y == 0], na.rm = TRUE) / 2, 4), RAF_rs10743448_cases = round(mean(rs10743448[y == 1], na.rm = TRUE) / 2, 4),
            RAF_rs78334131_controls = round(mean(rs78334131[y == 0], na.rm = TRUE) / 2, 4), RAF_rs78334131_cases = round(mean(rs78334131[y == 1], na.rm = TRUE) / 2, 4)), by = country][order(-n)])
cat("\nper-country association (rs10743448):\n")
for (cn in unique(d$country)) cat(sprintf("  %s: %s\n", cn, fit(d[country == cn], "rs10743448")))
RCODE
