# Zoomed regional plots (chr12:22.3-23.1 Mb) of the chromosome 12 association for SAIGE, ATT and
# the TRACTOR-Mix EUR, SAS and EAS tracts; dashed lines mark rs78334131 and rs10743448.
# Step 'regional-plots'.
library(data.table)
library(ggplot2)

methods <- c("SAIGE","ATT","TRACTOR_EUR","TRACTOR_SAS","TRACTOR_EAS")
sumstats_dir <- Sys.getenv(
  "SUMSTATS_EXTRACT_DIR",
  unset = "output/02_sumstats_extract"
)
plot_dir <- Sys.getenv(
  "REGIONAL_PLOT_DIR",
  unset = "output/03_regional_plots"
)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

for (m in methods) {
  f <- file.path(
    sumstats_dir,
    paste0(m, "_chr12_22000000_23500000.tsv")
  )
  d <- fread(f)

  d <- d[base_pair_location >= 22300000 & base_pair_location <= 23100000]
  d[, logp := -log10(p_value)]

  p <- ggplot(d, aes(base_pair_location/1e6, logp)) +
    geom_point(size=1) +
    geom_vline(xintercept=23030103/1e6, linetype=2) +
    geom_vline(xintercept=23030918/1e6, linetype=3) +
    geom_hline(yintercept=-log10(5e-8), linetype=2) +
    theme_bw() +
    xlab("Chr12 position (Mb)") +
    ylab("-log10(P)") +
    ggtitle(paste0(m, " left-focused chr12 plot"))

  ggsave(
    file.path(
      plot_dir,
      paste0(m, "_chr12_left_focus_22.3_23.1Mb.png")
    ),
    p, width=10, height=5
  )
  ggsave(
    file.path(
      plot_dir,
      paste0(m, "_chr12_left_focus_22.3_23.1Mb.pdf")
    ),
    p, width=10, height=5
  )
}
