# Regional plot (chr12:22.0-23.5 Mb) of the SAIGE association, coloured by LD (r2) with rs78334131
# in CAT-PD (LD from make_CATPD_LD_for_plot.sh). Step 'regional-plots'.
library(data.table)
library(ggplot2)

sumstats_file <- Sys.getenv(
  "SAIGE_REGIONAL_SUMSTATS",
  unset = "output/02_sumstats_extract/SAIGE_chr12_22000000_23500000.tsv"
)
ld_file <- Sys.getenv(
  "LD_PLOT_INPUT",
  unset = "output/04_ld/rs78334131_LD_for_plot.tsv"
)
plot_dir <- Sys.getenv(
  "REGIONAL_PLOT_DIR",
  unset = "output/03_regional_plots"
)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

sumstats <- fread(sumstats_file)
ld <- fread(ld_file)

sumstats[, variant_chr := paste0("chr", variant_id)]
sumstats[, logp := -log10(p_value)]

d <- merge(sumstats, ld, by.x="variant_chr", by.y="variant_id", all.x=TRUE)
d[is.na(r2), r2 := 0]

d[, ld_bin := cut(
  r2,
  breaks=c(-0.001,0.1,0.2,0.4,0.6,0.8,1.01),
  labels=c("<0.1","0.1-0.2","0.2-0.4","0.4-0.6","0.6-0.8",">=0.8")
)]

lead <- d[rs_id=="rs78334131"]

p <- ggplot(d, aes(x=base_pair_location/1e6, y=logp, colour=ld_bin)) +
  geom_point(size=1.4, alpha=0.85) +
  geom_point(data=lead, aes(x=base_pair_location/1e6, y=logp),
             colour="purple", size=3) +
  geom_text(data=lead, aes(label=rs_id),
            vjust=-1, colour="black", size=3) +
  geom_hline(yintercept=-log10(5e-8), linetype=2) +
  scale_colour_manual(
    values=c(
      "<0.1"="grey70",
      "0.1-0.2"="skyblue",
      "0.2-0.4"="dodgerblue",
      "0.4-0.6"="gold",
      "0.6-0.8"="orange",
      ">=0.8"="red"
    ),
    name=expression(r^2~"to rs78334131")
  ) +
  labs(
    title="SAIGE chr12 locus with CATPD LD reference",
    x="Chr12 position (Mb)",
    y=expression(-log[10](P))
  ) +
  theme_bw(base_size=12)

ggsave(file.path(plot_dir, "SAIGE_chr12_CATPD_LD_locuszoom_22.0_23.5Mb.png"),
       p, width=9, height=5, dpi=300)

ggsave(file.path(plot_dir, "SAIGE_chr12_CATPD_LD_locuszoom_22.0_23.5Mb.pdf"),
       p, width=9, height=5)

# left-focused version
d2 <- d[base_pair_location >= 22300000 & base_pair_location <= 23100000]

p2 <- ggplot(d2, aes(x=base_pair_location/1e6, y=logp, colour=ld_bin)) +
  geom_point(size=1.6, alpha=0.9) +
  geom_point(data=lead, aes(x=base_pair_location/1e6, y=logp),
             colour="purple", size=3) +
  geom_text(data=lead, aes(label=rs_id),
            vjust=-1, colour="black", size=3) +
  geom_hline(yintercept=-log10(5e-8), linetype=2) +
  scale_colour_manual(
    values=c(
      "<0.1"="grey70",
      "0.1-0.2"="skyblue",
      "0.2-0.4"="dodgerblue",
      "0.4-0.6"="gold",
      "0.6-0.8"="orange",
      ">=0.8"="red"
    ),
    name=expression(r^2~"to rs78334131")
  ) +
  labs(
    title="SAIGE chr12 left-focused locus with CATPD LD",
    x="Chr12 position (Mb)",
    y=expression(-log[10](P))
  ) +
  theme_bw(base_size=12)

ggsave(file.path(plot_dir, "SAIGE_chr12_CATPD_LD_locuszoom_left_focus_22.3_23.1Mb.png"),
       p2, width=9, height=5, dpi=300)

ggsave(file.path(plot_dir, "SAIGE_chr12_CATPD_LD_locuszoom_left_focus_22.3_23.1Mb.pdf"),
       p2, width=9, height=5)
