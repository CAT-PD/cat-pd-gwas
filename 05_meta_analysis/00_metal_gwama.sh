#!/usr/bin/env bash
# =============================================================================
# meta-analyses with alleles aligned to PLINK's A1/OMITTED
#   (a) METAL fixed effects (SCHEME STDERR): CAS + MDE
#   (b) GWAMA fixed and random effects:      CAS + MDE + EUR   (no -gc)
# Usage:  METAL=/path/to/metal GWAMA=/path/to/GWAMA bash 00_metal_gwama.sh
# Output: $W  (inputs, METAL .tbl, GWAMA .out, 15_summary.txt)
# =============================================================================
set -euo pipefail
S=/path/to/cohort_data/CATPD_GWAS/subset_gwas
W=/path/to/project/Post_GWAS/GWAS_analysis/15_metal_gwama
METAL=${METAL:-$(command -v metal || true)}
GWAMA=${GWAMA:-$(command -v GWAMA || true)}
[ -x "$METAL" ] || { echo "METAL not found - set METAL=/path/to/metal"; exit 1; }
[ -x "$GWAMA" ] || { echo "GWAMA not found - set GWAMA=/path/to/GWAMA"; exit 1; }
mkdir -p $W; cd $W
echo "[$(date '+%T')] METAL: $METAL | GWAMA: $GWAMA"

# ---- 1. Harmonised inputs: effect allele = A1 (the allele BETA refers to) ----
/usr/bin/Rscript - "$S" "$W" <<'RS'
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); S <- a[1]; W <- a[2]
for (anc in c("CAS","MDE","EUR")) {
  d <- fread(file.path(S, anc, paste0(anc, "_all_chr.DISEASE.glm.logistic.hybrid")))
  if ("TEST" %in% names(d)) d <- d[TEST == "ADD"]
  if ("ERRCODE" %in% names(d)) d <- d[ERRCODE == "." | is.na(ERRCODE)]
  se <- intersect(c("SE","LOG(OR)_SE"), names(d))[1]
  if (!"BETA" %in% names(d)) d[, BETA := log(OR)]
  d <- d[is.finite(BETA) & is.finite(get(se)) & get(se) > 0]
  m <- d[, .(MARKER = ID, EA = A1, NEA = OMITTED, BETA, SE = get(se), EAF = A1_FREQ, N = OBS_CT, P)]
  fwrite(m, file.path(W, paste0(anc, "_metal_input.tsv")), sep = "\t")
  g <- m[, .(MARKERNAME = MARKER, EA, NEA, OR = exp(BETA), OR_95L = exp(BETA - 1.959964 * SE),
             OR_95U = exp(BETA + 1.959964 * SE), EAF, N)]
  fwrite(g, file.path(W, paste0(anc, "_gwama_input.txt")), sep = "\t")
  cat(sprintf("%s: %d variants | %.1f%% with A1 = REF (now handled correctly)\n", anc, nrow(m),
      100 * mean(m$EA == sub("^[^:]*:[^:]*:([^:]*):.*$", "\\1", m$MARKER))))
}
RS

# ---- 2. METAL, CAS + MDE, fixed effects -------------------------------------

# create METAL command file and run
cat > metal_CAS_MDE.txt <<MT
SCHEME STDERR
AVERAGEFREQ ON
MINMAXFREQ ON
SEPARATOR TAB
MARKER MARKER
ALLELE EA NEA
EFFECT BETA
STDERR SE
FREQ EAF
PVALUE P
WEIGHT N
PROCESS $W/CAS_metal_input.tsv
PROCESS $W/MDE_metal_input.tsv
OUTFILE $W/METAL_CAS_MDE_ .tbl
ANALYZE HETEROGENEITY
QUIT
MT
echo "[$(date '+%T')] running METAL (CAS + MDE)"
"$METAL" metal_CAS_MDE.txt > metal_CAS_MDE.log 2>&1

# ---- 3. GWAMA, CAS + MDE + EUR, fixed and random (no genomic control) -------
printf "%s\n" $W/CAS_gwama_input.txt $W/MDE_gwama_input.txt $W/EUR_gwama_input.txt > gwama_inputs.txt
echo "[$(date '+%T')] running GWAMA fixed"
"$GWAMA" -i gwama_inputs.txt -o $W/GWAMA_Fixed_CAS_MDE_EUR > gwama_fixed.log 2>&1
echo "[$(date '+%T')] running GWAMA random"
"$GWAMA" -i gwama_inputs.txt -r -o $W/GWAMA_Random_CAS_MDE_EUR > gwama_random.log 2>&1

# ---- 4. Summary -------------------------------------------------------------
/usr/bin/Rscript - "$W" <<'RS' | tee 15_summary.txt
suppressPackageStartupMessages(library(data.table))
W <- commandArgs(TRUE)[1]
lam <- function(p) round(median(qchisq(p[is.finite(p) & p > 0], 1, lower.tail = FALSE)) / qchisq(.5, 1), 3)
loci <- function(d, thr) { s <- d[P < thr][order(P)]; out <- list()
  while (nrow(s)) { l <- s[1]; out[[length(out)+1]] <- l; s <- s[!(CHR == l$CHR & abs(POS - l$POS) < 5e5)] }
  rbindlist(out) }
key <- c(89704960, 23030918, 23030103, 210708067)
show <- function(name, d) {
  d[, c("CHR","POS") := tstrsplit(MarkerName, ":", keep = 1:2)][, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]
  cat(sprintf("\n================ %s: %d variants | lambda %.3f ================\n", name, nrow(d), lam(d$P)))
  cat("Genome-wide significant loci (lead per 1 Mb):\n"); print(loci(d, 5e-8), digits = 3)
  cat("Suggestive loci (P < 1e-6):\n"); print(loci(d, 1e-6), digits = 3)
  cat("Key variants:\n"); print(d[POS %in% key], digits = 3)
}
m <- fread(file.path(W, "METAL_CAS_MDE_1.tbl"))
show("METAL fixed, CAS+MDE",
     m[, .(MarkerName, EA = toupper(Allele1), NEA = toupper(Allele2), EAF = Freq1, BETA = Effect, SE = StdErr,
           P = `P-value`, Direction, HetISq, HetPVal)])
for (t in c("Fixed","Random")) {
  g <- fread(file.path(W, sprintf("GWAMA_%s_CAS_MDE_EUR.out", t)))
  show(sprintf("GWAMA %s, CAS+MDE+EUR", tolower(t)),
       g[, .(MarkerName = rs_number, EA = reference_allele, NEA = other_allele, EAF = eaf, OR,
             P = `p-value`, Direction = effects, I2 = i2, Q_P = `q_p-value`, k = n_studies)])
}
RS
echo "[$(date '+%F %T')] ALL DONE"
