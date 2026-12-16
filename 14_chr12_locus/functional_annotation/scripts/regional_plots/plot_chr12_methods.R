# Regional plots (chr12:22.0-23.5 Mb) of the chromosome 12 association for each analysis
# (SAIGE, ATT and TRACTOR-Mix tracts); dashed lines mark rs78334131 and rs10743448.
# Step 'regional-plots'.
library(data.table)
library(ggplot2)

methods <- c("SAIGE","ATT","TRACTOR_EUR","TRACTOR_SAS","TRACTOR_EAS","TRACTOR_AFR","TRACTOR_AJ")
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

  d[, logp := -log10(p_value)]
  d[, highlight := "Other"]
  d[rs_id == "rs78334131", highlight := "rs78334131"]
  d[rs_id == "rs10743448", highlight := "rs10743448"]

  p <- ggplot(d, aes(base_pair_location/1e6, logp)) +
    geom_point(size=0.8) +
    geom_vline(xintercept=23030103/1e6, linetype=2) +
    geom_vline(xintercept=23030918/1e6, linetype=3) +
    geom_hline(yintercept=-log10(5e-8), linetype=2) +
    theme_bw() +
    xlab("Chr12 position (Mb)") +
    ylab("-log10(P)") +
    ggtitle(paste0(m, " chr12:22.0-23.5 Mb"))

  ggsave(
    file.path(plot_dir, paste0(m, "_chr12_22.0_23.5Mb.png")),
    p, width=10, height=5
  )
  ggsave(
    file.path(plot_dir, paste0(m, "_chr12_22.0_23.5Mb.pdf")),
    p, width=10, height=5
  )
}
