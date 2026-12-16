#!/usr/bin/env Rscript
#===============================================================================
# Main-text Figure (PRS panels): Leonard 2025 score, full CAT-PD cohort only.
# Uses the score files produced by catpd_prs_pipeline.sh (no re-scoring) and the
# same models, colours and theme as Step 5 of that pipeline.
#
# Usage (from the pipeline working directory, i.e. the folder containing SCORES/):
#   Rscript plot_prs_leonard.R /path/to/CATPD_covariate.cov
# Output: FIGURES/PRS_Leonard_full_cohort.png (+ .pdf) and a check of the numbers
#         against RESULTS/prs_performance_all_strata.csv
#===============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(patchwork); library(fmsb); library(pROC); library(broom)
})
# ---- settings ---------------------------------------------------------------------------
args  <- commandArgs(TRUE)
COVAR <- if (length(args)) args[1] else stop("give the covariate file path")
TAG   <- "leonard_full"
PCS <- paste0("GCTA_PC", 1:10); AGE <- "AGE_AAO"   # covariates: sex, age, PC1-10 (as in the pipeline)

# colours and theme shared with the pipeline figures
col_case <- "#5BBCD6"; col_ctrl <- "#B09FCA"; col_leonard <- "#2E5E4E"; col_null <- "grey60"
base_theme <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(size = 17, face = "bold"),
        axis.title = element_text(size = 16), axis.text = element_text(size = 15),
        legend.text = element_text(size = 15), strip.text = element_text(size = 16),
        strip.background = element_blank(), plot.margin = margin(10, 15, 10, 15))

# ---- data ------------------------------------------------------------------------------
# PLINK --score output (average score per participant) and the number of score variants used,
# read from the scoring log; joined to the covariates, keeping participants with complete data.
# The score is standardised (Z) so that odds ratios are per standard deviation.
x <- read_table(file.path("SCORES", paste0(TAG, ".sscore")), show_col_types = FALSE)
names(x)[names(x) == "#IID"] <- "IID"
k <- as.integer(sub("\\D*(\\d+).*", "\\1",
       grep("variants processed", readLines(file.path("SCORES", paste0(TAG, ".log"))), value = TRUE)[1]))
d <- x %>% select(IID, SCORE1_AVG) %>%
  inner_join(read_table(COVAR, show_col_types = FALSE), by = "IID") %>%
  filter(if_all(all_of(c("DISEASE", AGE, "SEX", PCS)), ~ !is.na(.)))
d$Z <- as.numeric(scale(d$SCORE1_AVG))

# ---- models ----------------------------------------------------------------------------
# m0: covariates only; m1: covariates + PRS. Reported: OR per SD of the PRS (m1), AUC of each model
# with the paired DeLong test of the difference, and the gain in Nagelkerke R2 (m1 - m0).
rhs  <- paste(c("SEX", AGE, PCS), collapse = " + ")
m0   <- glm(as.formula(paste("DISEASE ~", rhs)),       d, family = binomial)
m1   <- glm(as.formula(paste("DISEASE ~ Z +", rhs)),   d, family = binomial)
r0   <- suppressMessages(roc(d$DISEASE, fitted(m0))); r1 <- suppressMessages(roc(d$DISEASE, fitted(m1)))
or1  <- tidy(m1, conf.int = TRUE, exponentiate = TRUE) %>% filter(term == "Z")
dR2  <- NagelkerkeR2(m1)$R2 - NagelkerkeR2(m0)$R2
pDL  <- roc.test(r0, r1, method = "delong", paired = TRUE)$p.value
lab  <- sprintf("Leonard 2025\n(%d variants)", k)

cat(sprintf("N = %d (%d cases) | OR per SD %.2f (%.2f-%.2f), p = %.2g | AUC %.3f -> %.3f (DeLong p = %.2g) | dR2 %.4f\n",
            nrow(d), sum(d$DISEASE == 1), or1$estimate, or1$conf.low, or1$conf.high, or1$p.value,
            auc(r0), auc(r1), pDL, dR2))
# Consistency check: the numbers must match those reported by the pipeline for the full cohort
ref <- "RESULTS/prs_performance_all_strata.csv"
if (file.exists(ref)) {
  r <- read_csv(ref, show_col_types = FALSE) %>% filter(stratum == "Full", grepl("Leonard", model))
  cat(sprintf("Reported in prs_performance_all_strata.csv: OR %.2f, AUC %.3f, dR2 %.4f  -> %s\n",
              r$OR_per_SD, r$AUC, r$delta_R2,
              ifelse(abs(r$OR_per_SD - or1$estimate) < 1e-6 & abs(r$delta_R2 - dR2) < 1e-6, "MATCH", "MISMATCH - check inputs")))
}

# ---- figure panels ---------------------------------------------------------------------
# G: score distribution in cases and controls; H: ROC curves of m0 and m1;
# I: OR per SD with 95% CI; J: gain in Nagelkerke R2
roc_df <- bind_rows(
  tibble(sp = rev(r1$specificities), se = rev(r1$sensitivities), m = sprintf("+ Leonard 2025 (AUC=%.3f)", auc(r1))),
  tibble(sp = rev(r0$specificities), se = rev(r0$sensitivities), m = sprintf("Covariates only (AUC=%.3f)", auc(r0))))
roc_cols <- setNames(c(col_leonard, col_null), unique(roc_df$m))

p1 <- ggplot(d, aes(Z, fill = factor(DISEASE))) + geom_density(alpha = 0.5) +
  scale_fill_manual(values = c(col_ctrl, col_case), labels = c("Control", "Case")) +
  labs(title = "PRS distribution (Leonard 2025)", x = "PRS (Z-score)", y = "Density", fill = NULL) + base_theme
p2 <- ggplot(roc_df, aes(1 - sp, se, colour = m)) + geom_path(linewidth = 0.6) +
  geom_abline(linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = roc_cols) +
  labs(title = "ROC curves", x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
  base_theme + theme(legend.position = c(0.66, 0.14), legend.background = element_blank())
p3 <- ggplot(or1 %>% mutate(PRS = lab), aes(PRS, estimate, ymin = conf.low, ymax = conf.high)) +
  geom_pointrange(colour = col_leonard, size = 0.5, linewidth = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  labs(title = "OR per SD", x = NULL, y = "Odds ratio") + base_theme
p4 <- ggplot(tibble(PRS = lab, D = dR2), aes(PRS, D)) + geom_col(width = 0.35, fill = col_leonard) +
  geom_text(aes(label = sprintf("%.4f", D)), vjust = -0.5, size = 5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "PRS contribution (\u0394Nagelkerke R\u00b2)", x = NULL, y = "\u0394R\u00b2") + base_theme

# ---- assemble and save (panel letters G-J follow the main-text figure) -------------------
dir.create("FIGURES", showWarnings = FALSE)
fig <- p1 / (p2 + p3 + p4 + plot_layout(widths = c(1.5, 0.8, 0.8))) + plot_layout(heights = c(1, 1.2)) + plot_annotation(tag_levels = list(c("G","H","I","J"))) & theme(plot.tag = element_text(face = "bold", size = 25))
ggsave("FIGURES/PRS_Leonard_full_cohort.png", fig, width = 20, height = 14, dpi = 300)
ggsave("FIGURES/PRS_Leonard_full_cohort.pdf", fig, width = 20, height = 14, device = cairo_pdf)
cat("Saved FIGURES/PRS_Leonard_full_cohort.png and .pdf\n")
