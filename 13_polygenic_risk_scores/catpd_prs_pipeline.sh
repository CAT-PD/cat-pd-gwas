#!/usr/bin/env bash
#===============================================================================
# Polygenic risk score analysis — CAT-PD cohort
#
# Computes and evaluates polygenic risk scores for Parkinson's disease using
# published genome-wide significant index variants from two discovery GWAS,
# in the full CAT-PD cohort and in Central Asian and Middle Eastern subsets.
#
# Pipeline:
#   1. Build the list of target variant positions from the score files
#   2. Extract those positions from the imputed VCFs (targeted, index-based)
#   3. Concatenate and import as PLINK2 dosages, restricted to unrelated samples
#   4. Compute weighted scores for the full cohort and each ancestry subset
#   5. Fit logistic models, compare discrimination, generate tables and figures
#
# Requirements: bcftools >=1.15, PLINK v2.00a6 or later, R >=4.2 with
#               tidyverse, patchwork, pROC, fmsb, broom
#
# Usage: bash catpd_prs_pipeline.sh
#
#===============================================================================
# NOTES ON METHODOLOGICAL CHOICES
#
# No minor allele frequency filter is applied. The scores are built from a fixed
# list of previously published index variants, so there is no multiple-testing
# rationale for frequency filtering, and several risk variants of large effect
# (including in the GBA1 region) fall below conventional MAF thresholds in this
# cohort. Variant quality is instead controlled by the imputation R2 threshold
# and by genotype missingness.
#
# Imputed allele dosages are used rather than hard calls, which preserves
# imputation uncertainty in the weighted sum.
#
# Score files contain no header line; --score is therefore called without the
# 'header' modifier, and target positions are derived from the full variant list.
#
# The covariate-only (null) model and both polygenic score models are fitted in
# an identical set of participants, so that incremental AUC and Nagelkerke R2
# are directly comparable between the two scores.
#===============================================================================

set -euo pipefail

#--- CONFIGURATION -------------------------------------------------------------

# Directory containing per-chromosome imputed VCFs (chr1.dose.vcf.gz ...),
# each with a tabix (.tbi) or CSI (.csi) index
VCF_DIR="/path/to/imputed_vcfs"

# Score files: whitespace-delimited, no header, three columns —
#   variant ID (chr:pos:ref:alt), effect allele, weight (log odds ratio)
SCORE_NALLS="/path/to/score_files/Nalls_2019_EUR.txt"
SCORE_LEONARD="/path/to/score_files/Leonard_2025_EUR.txt"

# One sample ID per line (or PLINK .keep format), retained after relatedness
# filtering (GCTA GRM on LD-pruned variants; window 200, step 50, r2 0.2)
KEEP_UNRELATED="/path/to/input/CATPD_unrelated.keep"

# Covariate file: whitespace-delimited with a header containing
#   IID, SEX, DISEASE (0/1), AGE_AAO, GCTA_PC1 ... GCTA_PC10
COVAR="/path/to/input/CATPD_covariate.cov"

# Sample ID lists defining the ancestry subsets (one IID per line)
KEEP_CAS="/path/to/keep_files/CAS.keep"
KEEP_MDE="/path/to/keep_files/MDE.keep"

# Output directory
WORK="./prs_analysis"

# Analysis parameters
INFO_MIN=0.30        # minimum imputation R2 for a variant to be scored
# No genotype-missingness filter: with imputed dosages PLINK2 hard-calls
# before computing missingness, which spuriously flags well-imputed variants.
# Variant quality is controlled by the imputation R2 threshold above.
PREVALENCE=0.005     # assumed population prevalence, for liability-scale R2
N_BOOT=1000          # bootstrap replicates for the difference in incremental R2
SEED=42

RSCRIPT="Rscript"

#--- SETUP ---------------------------------------------------------------------

mkdir -p "$WORK"/{VCF,GENO,SCORES,RESULTS,FIGURES}
cd "$WORK"

echo "=== Software versions ==="
bcftools --version | head -1
plink2 --version
$RSCRIPT --version 2>&1 | head -1
echo

#--- STEP 1: target variant positions ------------------------------------------
# Variant IDs are chr:pos:ref:alt. Both score files are pooled so the VCFs are
# read once. Positions are unique-sorted for bcftools region extraction.

# NOTE: awk reads both score files directly rather than via cat. The files may
# lack a trailing newline, in which case cat would merge the last line of the
# first file with the first line of the second and silently lose one variant.
echo "=== Step 1: building target position list ==="
awk -F: '{print $1"\t"$2}' "$SCORE_NALLS" "$SCORE_LEONARD" \
  | sort -u -k1,1V -k2,2n > VCF/targets.tsv

echo "Nalls variants:   $(awk 'END{print NR}' "$SCORE_NALLS")"
echo "Leonard variants: $(awk 'END{print NR}' "$SCORE_LEONARD")"
echo "Unique positions: $(wc -l < VCF/targets.tsv)"
echo

#--- STEP 2: targeted extraction from the imputed VCFs -------------------------
# Index-based random access; the full VCFs are never decompressed end to end.

echo "=== Step 2: extracting target positions ==="
for c in $(seq 1 22); do
  bcftools view -R VCF/targets.tsv -Oz -o "VCF/chr${c}.sub.vcf.gz" \
    "${VCF_DIR}/chr${c}.dose.vcf.gz"
  echo "chr${c}: $(bcftools view -H "VCF/chr${c}.sub.vcf.gz" | wc -l) variants"
done
echo

#--- STEP 3: merge, filter on imputation quality, import as dosages ------------
# INFO fields are stripped after the R2 filter is applied: long INFO strings
# trigger a known assertion failure in some PLINK2 builds.

echo "=== Step 3: merging and importing ==="
ls -v VCF/chr*.sub.vcf.gz > VCF/concat.list

bcftools concat -f VCF/concat.list -Ou \
  | bcftools view -i "INFO/R2 >= ${INFO_MIN}" -Ou \
  | bcftools annotate -x INFO -Oz -o VCF/all_targets.vcf.gz
bcftools index -f VCF/all_targets.vcf.gz

echo "Variants passing R2 >= ${INFO_MIN}: $(bcftools view -H VCF/all_targets.vcf.gz | wc -l)"

plink2 --vcf VCF/all_targets.vcf.gz dosage=DS \
  --const-fid \
  --set-all-var-ids 'chr@:#:$r:$a' --new-id-max-allele-len 10000 missing \
  --keep "$KEEP_UNRELATED" \
  --make-pgen --out GENO/catpd_prs_targets

sed -i 's/^0_//' GENO/catpd_prs_targets.psam   # strip the dummy family ID

echo "Variants retained: $(grep -vc '^#' GENO/catpd_prs_targets.pvar)"
echo "Samples retained:  $(grep -vc '^#' GENO/catpd_prs_targets.psam)"
echo

#--- STEP 4: score computation -------------------------------------------------
# Mean weighted allele dosage. Columns: 1 = variant ID, 2 = effect allele,
# 3 = weight. No 'header' modifier: the score files have no header line.

echo "=== Step 4: computing scores ==="
score_one () {                      # $1 score file, $2 output tag, $3 keep file
  local keep_arg=()
  [ -n "${3:-}" ] && keep_arg=(--keep "$3")
  plink2 --pfile GENO/catpd_prs_targets \
         "${keep_arg[@]}" \
         --score "$1" 1 2 3 \
         --out "SCORES/$2"
}

score_one "$SCORE_NALLS"   "nalls_full"   ""
score_one "$SCORE_NALLS"   "nalls_cas"    "$KEEP_CAS"
score_one "$SCORE_NALLS"   "nalls_mde"    "$KEEP_MDE"
score_one "$SCORE_LEONARD" "leonard_full" ""
score_one "$SCORE_LEONARD" "leonard_cas"  "$KEEP_CAS"
score_one "$SCORE_LEONARD" "leonard_mde"  "$KEEP_MDE"

echo "--- variants contributing to each score ---"
grep -h -H "variants processed" SCORES/*.log

echo "--- variants in the score files but not scored ---"
grep -v '^#' GENO/catpd_prs_targets.pvar | awk '{print $3}' | sort > /tmp/scored.$$
for f in "$SCORE_NALLS" "$SCORE_LEONARD"; do
  echo "== $(basename "$f")"
  awk '{print $1}' "$f" | sort | comm -23 - /tmp/scored.$$
done
rm -f /tmp/scored.$$
echo

#--- STEP 5: statistical analysis and figures ----------------------------------

echo "=== Stratum sizes ==="
n_full=$(grep -vc "^#" GENO/catpd_prs_targets.psam)
n_cas=$(wc -l < "$KEEP_CAS"); n_mde=$(wc -l < "$KEEP_MDE")
echo "full=$n_full  CAS=$n_cas  MDE=$n_mde  neither=$((n_full - n_cas - n_mde))"

echo "=== Step 5: models, tests and figures ==="

$RSCRIPT --vanilla - <<RSCRIPT_END
suppressPackageStartupMessages({
  library(tidyverse); library(patchwork); library(fmsb); library(pROC); library(broom)
})

COVAR      <- "${COVAR}"
PREVALENCE <- ${PREVALENCE}
N_BOOT     <- ${N_BOOT}
set.seed(${SEED})

PCS <- paste0("GCTA_PC", 1:10)
AGE <- "AGE_AAO"

STRATA <- list(
  Full          = c(n = "nalls_full", l = "leonard_full"),
  CentralAsian  = c(n = "nalls_cas",  l = "leonard_cas"),
  MiddleEastern = c(n = "nalls_mde",  l = "leonard_mde"))

pheno <- read_table(COVAR, show_col_types = FALSE)

## read a PLINK2 .sscore file (SCORE1_AVG = mean weighted allele dosage)
read_score <- function(tag, colname) {
  x <- read_table(file.path("SCORES", paste0(tag, ".sscore")), show_col_types = FALSE)
  names(x)[names(x) == "#IID"] <- "IID"
  x %>% select(IID, SCORE1_AVG) %>% rename(!!colname := SCORE1_AVG)
}

## number of variants contributing, read from the PLINK log so that figure
## labels cannot drift from the analysis
n_variants <- function(tag) {
  l <- grep("variants processed", readLines(file.path("SCORES", paste0(tag, ".log"))),
            value = TRUE)
  if (!length(l)) NA_integer_ else as.integer(sub("\\\\D*(\\\\d+).*", "\\\\1", l[1]))
}

## observed-scale to liability-scale R2 (Lee et al., Genet Epidemiol 2012)
r2_liability <- function(r2_obs, k, p) {
  z <- dnorm(qnorm(k, lower.tail = FALSE))
  r2_obs * (k * (1 - k))^2 / (z^2 * p * (1 - p))
}

col_case <- "#5BBCD6"; col_ctrl <- "#B09FCA"   # density panel: case/control
col_nalls <- "#C97B3C"; col_leonard <- "#2E5E4E"  # score colours: ochre, dark green
col_null <- "grey60"                              # covariate-only model
base_theme <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(size = 17, face = "bold"),
        axis.title = element_text(size = 16), axis.text = element_text(size = 15),
        legend.text = element_text(size = 15), strip.text = element_text(size = 16),
        strip.background = element_blank(), plot.margin = margin(10, 15, 10, 15))

analyse <- function(tags, label) {

  ## both scores and the covariates joined on IID; complete cases only, so all
  ## three models below are fitted in an identical set of participants
  d <- read_score(tags["n"], "SCORE_NALLS") %>%
       inner_join(read_score(tags["l"], "SCORE_LEONARD"), by = "IID") %>%
       inner_join(pheno, by = "IID") %>%
       filter(if_all(all_of(c("DISEASE", AGE, "SEX", PCS)), ~ !is.na(.)))

  ## standardised within stratum: OR per SD is internal to each stratum
  d\$Z_NALLS   <- as.numeric(scale(d\$SCORE_NALLS))
  d\$Z_LEONARD <- as.numeric(scale(d\$SCORE_LEONARD))

  kN <- n_variants(tags["n"]); kL <- n_variants(tags["l"])
  lab_n <- sprintf("Nalls 2019\\n(%d variants)", kN)
  lab_l <- sprintf("Leonard 2025\\n(%d variants)", kL)
  n_case <- sum(d\$DISEASE == 1); p_case <- n_case / nrow(d)

  cat("\\n\\n========== ", label, " ==========\\n")
  cat(sprintf("N = %d (%d cases, %d controls; %.1f%% cases)\\n",
              nrow(d), n_case, nrow(d) - n_case, 100 * p_case))
  cat(sprintf("Variants scored: Nalls %d, Leonard %d\\n", kN, kL))

  rhs <- paste(c("SEX", AGE, PCS), collapse = " + ")
  m_null    <- glm(as.formula(paste("DISEASE ~", rhs)),               d, family = binomial)
  m_nalls   <- glm(as.formula(paste("DISEASE ~ Z_NALLS +", rhs)),     d, family = binomial)
  m_leonard <- glm(as.formula(paste("DISEASE ~ Z_LEONARD +", rhs)),   d, family = binomial)

  roc_null    <- suppressMessages(roc(d\$DISEASE, fitted(m_null)))
  roc_nalls   <- suppressMessages(roc(d\$DISEASE, fitted(m_nalls)))
  roc_leonard <- suppressMessages(roc(d\$DISEASE, fitted(m_leonard)))

  r2_null    <- NagelkerkeR2(m_null)\$R2
  r2_nalls   <- NagelkerkeR2(m_nalls)\$R2
  r2_leonard <- NagelkerkeR2(m_leonard)\$R2

  or_n <- tidy(m_nalls,   conf.int = TRUE, exponentiate = TRUE) %>% filter(term == "Z_NALLS")
  or_l <- tidy(m_leonard, conf.int = TRUE, exponentiate = TRUE) %>% filter(term == "Z_LEONARD")

  ## diagnostic: discrimination achieved by the covariates alone. A high value
  ## for the principal components indicates case-control differences in
  ## population structure, which constrains interpretation of incremental AUC.
  auc_of <- function(f) {
    m <- glm(as.formula(paste("DISEASE ~", f)), d, family = binomial)
    as.numeric(auc(suppressMessages(roc(d\$DISEASE, fitted(m)))))
  }
  cat(sprintf("Covariate diagnostics: sex+age AUC %.3f, PCs alone AUC %.3f\\n",
              auc_of(paste("SEX +", AGE)), auc_of(paste(PCS, collapse = " + "))))

  results <- tibble(
    stratum   = label,
    model     = c("Covariates only",
                  sprintf("Nalls 2019 (%d variants)", kN),
                  sprintf("Leonard 2025 (%d variants)", kL)),
    N = nrow(d), cases = n_case, controls = nrow(d) - n_case,
    OR_per_SD = c(NA, or_n\$estimate,  or_l\$estimate),
    CI_lower  = c(NA, or_n\$conf.low,  or_l\$conf.low),
    CI_upper  = c(NA, or_n\$conf.high, or_l\$conf.high),
    P_value   = c(NA, or_n\$p.value,   or_l\$p.value),
    AUC       = as.numeric(c(auc(roc_null), auc(roc_nalls), auc(roc_leonard))),
    Nagelkerke_R2 = c(r2_null, r2_nalls, r2_leonard),
    delta_R2      = c(NA, r2_nalls - r2_null, r2_leonard - r2_null),
    delta_R2_liability = c(NA,
      r2_liability(r2_nalls   - r2_null, PREVALENCE, p_case),
      r2_liability(r2_leonard - r2_null, PREVALENCE, p_case)))
  print(as.data.frame(results), digits = 4)

  ## DeLong tests, paired (same individuals, same outcome)
  cat("\\nDeLong tests:\\n")
  cat(sprintf("  covariates vs Nalls   : p = %.3g\\n",
              roc.test(roc_null, roc_nalls,   method = "delong", paired = TRUE)\$p.value))
  cat(sprintf("  covariates vs Leonard : p = %.3g\\n",
              roc.test(roc_null, roc_leonard, method = "delong", paired = TRUE)\$p.value))
  cat(sprintf("  Nalls vs Leonard      : p = %.3g\\n",
              roc.test(roc_nalls, roc_leonard, method = "delong", paired = TRUE)\$p.value))

  ## bootstrap CI for the difference in incremental Nagelkerke R2
  boot <- replicate(N_BOOT, {
    b <- d[sample.int(nrow(d), replace = TRUE), ]
    out <- try({
      b0 <- glm(as.formula(paste("DISEASE ~", rhs)),             b, family = binomial)
      bn <- glm(as.formula(paste("DISEASE ~ Z_NALLS +", rhs)),   b, family = binomial)
      bl <- glm(as.formula(paste("DISEASE ~ Z_LEONARD +", rhs)), b, family = binomial)
      (NagelkerkeR2(bn)\$R2 - NagelkerkeR2(b0)\$R2) -
      (NagelkerkeR2(bl)\$R2 - NagelkerkeR2(b0)\$R2)
    }, silent = TRUE)
    if (inherits(out, "try-error")) NA_real_ else out
  })
  ci <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)
  cat(sprintf("Difference in incremental R2 (Nalls - Leonard): %+.4f (95%% CI %.4f to %.4f)\\n",
              (r2_nalls - r2_null) - (r2_leonard - r2_null), ci[1], ci[2]))

  ## ---- figure: PRS distribution, ROC curves, OR per SD, incremental R2 ----
  dist_df <- bind_rows(
    tibble(Z = d\$Z_LEONARD, DISEASE = d\$DISEASE, PRS = "Leonard 2025"),
    tibble(Z = d\$Z_NALLS,   DISEASE = d\$DISEASE, PRS = "Nalls 2019"))
  roc_df <- bind_rows(
    tibble(sp = rev(roc_leonard\$specificities), se = rev(roc_leonard\$sensitivities),
           m = sprintf("Leonard 2025 (AUC=%.3f)", auc(roc_leonard))),
    tibble(sp = rev(roc_nalls\$specificities),   se = rev(roc_nalls\$sensitivities),
           m = sprintf("Nalls 2019 (AUC=%.3f)",   auc(roc_nalls))),
    tibble(sp = rev(roc_null\$specificities),    se = rev(roc_null\$sensitivities),
           m = sprintf("Covariates only (AUC=%.3f)", auc(roc_null))))
  or_df <- bind_rows(or_l %>% mutate(PRS = lab_l), or_n %>% mutate(PRS = lab_n))
  r2_df <- tibble(PRS = c(lab_n, lab_l),
                  D = c(r2_nalls - r2_null, r2_leonard - r2_null))

  ## colours keyed by name, so each score keeps one colour across all panels
  roc_labs <- c(sprintf("Covariates only (AUC=%.3f)", auc(roc_null)),
                sprintf("Leonard 2025 (AUC=%.3f)", auc(roc_leonard)),
                sprintf("Nalls 2019 (AUC=%.3f)", auc(roc_nalls)))
  roc_cols <- setNames(c(col_null, col_leonard, col_nalls), roc_labs)
  prs_cols <- setNames(c(col_nalls, col_leonard), c(lab_n, lab_l))

  p1 <- ggplot(dist_df, aes(Z, fill = factor(DISEASE))) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c(col_ctrl, col_case), labels = c("Control", "Case")) +
    facet_wrap(~PRS) +
    labs(title = "PRS distribution", x = "PRS (Z-score)", y = "Density", fill = NULL) +
    base_theme
  p2 <- ggplot(roc_df, aes(1 - sp, se, colour = m)) +
    geom_line(linewidth = 0.6) +
    geom_abline(linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    scale_colour_manual(values = roc_cols) +
    labs(title = "ROC curves", x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
    base_theme + theme(legend.position = c(0.62, 0.15))
  p3 <- ggplot(or_df, aes(PRS, estimate, ymin = conf.low, ymax = conf.high, colour = PRS)) +
    geom_pointrange(size = 0.4, linewidth = 0.6) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    scale_colour_manual(values = prs_cols) +
    labs(title = "OR per SD", x = NULL, y = "Odds ratio") +
    base_theme + theme(legend.position = "none")
  p4 <- ggplot(r2_df, aes(PRS, D, fill = PRS)) +
    geom_col(width = 0.4) +
    geom_text(aes(label = sprintf("%.4f", D)), vjust = -0.5, size = 5) +
    scale_fill_manual(values = prs_cols) +
    labs(title = "PRS contribution (\\u0394Nagelkerke R\\u00b2)",
         x = NULL, y = "\\u0394R\\u00b2") +
    base_theme + theme(legend.position = "none")

  ggsave(file.path("FIGURES", paste0(label, "_prs.png")),
         p1 / (p2 | p3 | p4) + plot_layout(heights = c(1, 1.2)) + plot_annotation(tag_levels = "A"),
         width = 20, height = 14, dpi = 300)

  results
}

all_results <- imap(STRATA, ~ analyse(.x, .y)) %>% bind_rows()
write_csv(all_results, "RESULTS/prs_performance_all_strata.csv")

cat("\\n\\nResults written to RESULTS/ and FIGURES/\\n\\n")
sessionInfo()
RSCRIPT_END

echo
echo "=== Complete ==="
echo "  scores   : $WORK/SCORES/*.sscore"
echo "  results  : $WORK/RESULTS/prs_performance_all_strata.csv"
echo "  figures  : $WORK/FIGURES/*.png"

#--- STEP 6: sensitivity analysis excluding strand-ambiguous variants ----------
# A/T and C/G variants are the only ones for which a strand difference between
# the score file and the target data would produce a matching variant ID while
# inverting the effect allele. Excluding them tests whether such an error could
# have influenced the results.

echo "=== Step 6: strand-ambiguous sensitivity analysis ==="
mkdir -p SENSITIVITY

grep -v '^#' GENO/catpd_prs_targets.pvar | \
  awk '{a=toupper($4); b=toupper($5);
        if((a=="A"&&b=="T")||(a=="T"&&b=="A")||(a=="C"&&b=="G")||(a=="G"&&b=="C")) print $3}' \
  > SENSITIVITY/ambiguous.ids
echo "strand-ambiguous variants: $(wc -l < SENSITIVITY/ambiguous.ids) of $(grep -vc '^#' GENO/catpd_prs_targets.pvar)"

for pair in "$SCORE_NALLS:nalls" "$SCORE_LEONARD:leonard"; do
  sf=${pair%:*}; tag=${pair##*:}
  plink2 --pfile GENO/catpd_prs_targets --exclude SENSITIVITY/ambiguous.ids \
         --score "$sf" 1 2 3 --out SENSITIVITY/${tag}_full
  for sub in CAS:"$KEEP_CAS" MDE:"$KEEP_MDE"; do
    plink2 --pfile GENO/catpd_prs_targets --exclude SENSITIVITY/ambiguous.ids \
           --keep "${sub##*:}" --score "$sf" 1 2 3 --out SENSITIVITY/${tag}_${sub%%:*}
  done
done
grep -h -H "variants processed" SENSITIVITY/*.log

COVAR_PATH="$COVAR" export COVAR_PATH
$RSCRIPT --vanilla - <<'RS_END'
suppressPackageStartupMessages({library(tidyverse); library(fmsb); library(pROC)})
COV <- Sys.getenv("COVAR_PATH")
PCS <- paste0("GCTA_PC",1:10); AGE <- "AGE_AAO"
pheno <- read_table(COV, show_col_types=FALSE)
rd <- function(p,n){x<-read_table(p,show_col_types=FALSE); names(x)[1]<-"IID"
  x %>% select(IID,SCORE1_AVG) %>% rename(!!n:=SCORE1_AVG)}

## correlation with the primary scores
for (t in c("nalls","leonard")) {
  a <- rd(file.path("SCORES", paste0(t,"_full.sscore")), "primary")
  b <- rd(file.path("SENSITIVITY", paste0(t,"_full.sscore")), "reduced")
  d <- inner_join(a,b,by="IID")
  cat(sprintf("%s: r = %.4f (n=%d)\n", t, cor(d$primary,d$reduced), nrow(d)))
}

## refit in each stratum
for (s in list(c("Full","nalls_full","leonard_full"),
               c("CentralAsian","nalls_CAS","leonard_CAS"),
               c("MiddleEastern","nalls_MDE","leonard_MDE"))) {
  d <- rd(file.path("SENSITIVITY", paste0(s[2],".sscore")),"N") %>%
       inner_join(rd(file.path("SENSITIVITY", paste0(s[3],".sscore")),"L"),by="IID") %>%
       inner_join(pheno,by="IID") %>%
       filter(if_all(all_of(c("DISEASE",AGE,"SEX",PCS)), ~ !is.na(.)))
  d$ZN <- as.numeric(scale(d$N)); d$ZL <- as.numeric(scale(d$L))
  rhs <- paste(c("SEX",AGE,PCS), collapse=" + ")
  m0 <- glm(as.formula(paste("DISEASE ~",rhs)),d,family=binomial)
  mn <- glm(as.formula(paste("DISEASE ~ ZN +",rhs)),d,family=binomial)
  ml <- glm(as.formula(paste("DISEASE ~ ZL +",rhs)),d,family=binomial)
  rn<-suppressMessages(roc(d$DISEASE,fitted(mn))); rl<-suppressMessages(roc(d$DISEASE,fitted(ml)))
  R0<-NagelkerkeR2(m0)$R2
  cat(sprintf("\n== %s (N=%d) ==\n", s[1], nrow(d)))
  cat(sprintf("  Nalls  : OR %.3f  AUC %.3f  dR2 %.4f\n",
      exp(coef(mn)["ZN"]), auc(rn), NagelkerkeR2(mn)$R2-R0))
  cat(sprintf("  Leonard: OR %.3f  AUC %.3f  dR2 %.4f\n",
      exp(coef(ml)["ZL"]), auc(rl), NagelkerkeR2(ml)$R2-R0))
  cat(sprintf("  Nalls vs Leonard DeLong p = %.3g\n",
      roc.test(rn,rl,method="delong",paired=TRUE)$p.value))
}
sessionInfo()
RS_END
