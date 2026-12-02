if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  label_samples <- unlist(snakemake@params[["label_samples"]])
  aspect_ratio <- snakemake@params[["aspect_ratio"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv <- "results/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.csv"
  factor_name <- "Factor2"
  label_samples <- "K68"
  aspect_ratio <- 1
  width <- 4
  height <- 5.2
  plot_out <- "plots/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.pdf"
}

# Supplementary Fig 4d (formerly RebuttalOtherFactors d), drawn from suppfig4d_factor2_r2_data.R: factor score per sample versus the variance that factor explains in the sample,
# averaged over the views the sample has (K68 is quoted in R4-01).
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# One row per sample (suppfig4d_factor2_r2_data.R)
df <- read_csv(csv, show_col_types = FALSE)

factor_label <- sub("Factor", "Factor ", factor_name)
p <- ggplot(df, aes(score, r2)) +
  geom_point(size = 1, colour = "grey20") +
  geom_text(data = filter(df, Sample %in% label_samples), aes(label = Sample),
            size = 7 / .pt, family = "Arial", hjust = 1.25, vjust = 0.5) +
  labs(x = sprintf("%s score", factor_label),
       y = sprintf("%s R² (%%),\nmean over views", factor_label)) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7))

p <- p + theme(aspect.ratio = aspect_ratio)

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
