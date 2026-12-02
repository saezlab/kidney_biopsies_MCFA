if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  x_label <- snakemake@params[["x_label"]]
  x_breaks <- unlist(snakemake@params[["x_breaks"]])
  aspect_ratio <- snakemake@params[["aspect_ratio"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv <- "results/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.csv"
  factor_name <- "Factor4"
  x_label <- "Median UMIs\nper nucleus"
  x_breaks <- c(2000, 4000, 6000)
  aspect_ratio <- 1
  width <- 3.9
  height <- 6
  plot_out <- "plots/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.pdf"
}

# Supplementary Fig 4f (formerly RebuttalOtherFactors f), drawn from suppfig4f_factor4_umi_data.R: Factor 4 score versus median UMIs per nucleus (nuclei passing QC).
# Statistics (Pearson r, BH-adjusted over the QC metrics) come from the QC association table.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2g", p))

# One row per sample with the test statistics (suppfig4f_factor4_umi_data.R)
df <- read_csv(csv, show_col_types = FALSE)
stats <- df %>% distinct(pearson_r, adjusted_p) %>%
  transmute(line = sprintf("r = %.2f\nadj. P = %s", pearson_r, fmt_p(adjusted_p)))

p <- ggplot(df, aes(value, score)) +
  geom_point(size = 1, colour = "grey20") +
  geom_text(data = stats, aes(label = line), x = -Inf, y = Inf, hjust = -0.03, vjust = 1.1,
            size = 7 / .pt, family = "Arial", lineheight = 0.9) +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12 + 0.13 * 2))) +
  labs(x = x_label, y = sprintf("%s score", sub("Factor", "Factor ", factor_name))) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 7), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(3, "mm")) +
  theme(aspect.ratio = aspect_ratio)

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
