#!/usr/bin/env Rscript
# Write the CAT-PD summary statistics in GWAS Catalog format (GRCh38) to one folder:
#   SAIGE, ATT (no quantile normalisation), METAL (CAS+MDE), GWAMA fixed and random (CAS+MDE+EUR).
# Columns: chromosome base_pair_location effect_allele other_allele beta standard_error
#          effect_allele_frequency p_value variant_id rsid n (+ method-specific extras).
# Usage: Rscript 00_make_sumstats.R <out_dir>   (normally via 00_run_make_sumstats.sh)

suppressPackageStartupMessages(library(data.table)); setDTthreads(8)
OUT <- commandArgs(TRUE)[1]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ------set file paths--------
B <- "/path/to/project/Post_GWAS"; A <- file.path(B, "GWAS_analysis"); M <- file.path(A, "15_metal_gwama")
PV <- "/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS"; PLINK2 <- Sys.getenv("PLINK2", "plink2")
cols <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
          "effect_allele_frequency", "p_value", "variant_id", "rsid", "n")
LEADS <- c("4:89704960", "12:23030918", "12:23030103", "1:210708067")
check <- function(d, name) {
  k <- d[paste(chromosome, base_pair_location, sep = ":") %in% LEADS, .(chromosome, base_pair_location, effect_allele, other_allele, beta = signif(beta, 4), p_value = signif(p_value, 3))]
  cat(sprintf("\n== %s: %s variants\n", name, format(nrow(d), big.mark = ","))); print(k)
}
write_ss <- function(d, file) { setcolorder(d, intersect(c(cols, setdiff(names(d), cols)), names(d)))
  setorder(d, chromosome, base_pair_location); fwrite(d, file.path(OUT, file), sep = "\t", na = "NA", quote = FALSE, compress = "gzip"); cat("written:", file, "\n") }

# rsID lookup from the SAIGE export (variant_id = chr:pos:ref:alt)
cat("Reading SAIGE...\n")
saige <- fread(cmd = paste("zcat", file.path(B, "Sumstats/CATPD_SAIGE.GWASCatalog.tsv.gz")))
rs <- unique(saige[, .(variant_id, rsid = rs_id)], by = "variant_id")

## 1. SAIGE (already GWAS Catalog format; harmonise column names only)
s <- copy(saige); setnames(s, "rs_id", "rsid"); check(s, "SAIGE"); write_ss(s, "CATPD_SAIGE.GWASCatalog.tsv.gz"); rm(s, saige); invisible(gc())

## 2. ATT: positions, alleles and ALT frequency from the analysed pfiles; beta refers to ALT
cat("\nReading ATT...\n")
att <- fread(cmd = paste("zcat", file.path(A, "12_att/ATT_allchr_callrate95.tsv.gz")))
nm <- names(att); idc <- intersect(c("snp", "SNP", "ID"), nm)[1]
bc <- intersect(c("G_BETA", "BETA", "beta"), nm)[1]; sc <- intersect(c("G_SE", "SE", "se"), nm)[1]
pc <- intersect(c("P", "p", "p_value"), nm)[1]; ncl <- intersect(c("N", "n"), nm)[1]
cat("ATT columns used:", idc, bc, sc, pc, ncl, "\n")
att <- att[!get(idc) %in% c(".", "")]   # variants without an identifier cannot be mapped to a position by ID (426 excluded)
pv <- rbindlist(lapply(1:22, function(k) {
  pre <- file.path(PV, sprintf("chr%d.unrelated", k)); fq <- file.path(OUT, sprintf(".att_chr%d", k))
  system2(PLINK2, c("--pfile", pre, "--freq", "--out", fq, "--silent"))
  x <- fread(paste0(fq, ".afreq")); setnames(x, sub("^#", "", names(x)))
  p <- fread(paste0(pre, ".pvar"), skip = "#CHROM", select = 1:5); setnames(p, c("CHROM", "POS", "ID", "REF", "ALT"))
  p <- merge(p, x[, .(ID, ALT_FREQS)], by = "ID"); unlink(list.files(OUT, sprintf("^\\.att_chr%d\\.", k), full.names = TRUE, all.files = TRUE)); p }))
a <- merge(att[, .(ID = get(idc), beta = get(bc), standard_error = get(sc), p_value = get(pc), n = get(ncl))], unique(pv, by = "ID"), by = "ID")
a <- a[, .(chromosome = as.integer(sub("^chr", "", CHROM)), base_pair_location = POS, effect_allele = ALT, other_allele = REF,
           beta, standard_error, effect_allele_frequency = ALT_FREQS, p_value,
           variant_id = paste(sub("^chr", "", CHROM), POS, REF, ALT, sep = ":"), rsid = ifelse(grepl("^rs", ID), ID, NA_character_), n)]
cat("ATT rows:", nrow(att), "| with pfile positions:", nrow(a), "\n"); check(a, "ATT"); write_ss(a, "CATPD_ATT.GWASCatalog.tsv.gz"); rm(att, a, pv); invisible(gc())

## 3. METAL (CAS+MDE). MarkerName = chr:pos:ref:alt; Allele1 is the effect allele (upper-cased)
cat("\nReading METAL...\n")
mt <- fread(file.path(M, "METAL_CAS_MDE_1.tbl")); setnames(mt, gsub("-", "_", names(mt)))
fq <- intersect(c("Freq1", "FREQ1"), names(mt))[1]
m <- mt[, .(variant_id = MarkerName, effect_allele = toupper(Allele1), other_allele = toupper(Allele2), beta = Effect,
            standard_error = StdErr, effect_allele_frequency = if (!is.na(fq)) get(fq) else NA_real_, p_value = P_value,
            direction_CAS_MDE = Direction)]
for (x in intersect(c("HetISq", "HetPVal"), names(mt))) m[, (x) := mt[[x]]]
m[, c("chromosome", "base_pair_location") := tstrsplit(variant_id, ":", keep = 1:2, type.convert = TRUE)]
m <- merge(m, rs, by = "variant_id", all.x = TRUE); m[, n := NA_integer_]
check(m, "METAL CAS+MDE"); write_ss(m, "CATPD_METAL_CAS_MDE.GWASCatalog.tsv.gz"); rm(mt, m); invisible(gc())

## 4. GWAMA fixed and random (CAS+MDE+EUR). reference_allele is the effect allele; beta = ln(OR)
for (mod in c("Fixed", "Random")) {
  cat("\nReading GWAMA", mod, "...\n")
  g <- fread(file.path(M, sprintf("GWAMA_%s_CAS_MDE_EUR.out", mod))); setnames(g, gsub("[-]", "_", names(g)))
  g <- g[, .(variant_id = rs_number, effect_allele = reference_allele, other_allele, beta = log(OR),
             standard_error = (log(OR_95U) - log(OR_95L)) / (2 * qnorm(0.975)), effect_allele_frequency = eaf,
             p_value = p_value, n = n_samples, n_studies, direction_CAS_MDE_EUR = effects, i2, heterogeneity_p_value = q_p_value)]
  g[, c("chromosome", "base_pair_location") := tstrsplit(variant_id, ":", keep = 1:2, type.convert = TRUE)]
  g <- merge(g, rs, by = "variant_id", all.x = TRUE)
  check(g, paste("GWAMA", mod)); write_ss(g, sprintf("CATPD_GWAMA_%s_CAS_MDE_EUR.GWASCatalog.tsv.gz", tolower(mod))); rm(g); invisible(gc())
}
cat("\nDone.\n")
