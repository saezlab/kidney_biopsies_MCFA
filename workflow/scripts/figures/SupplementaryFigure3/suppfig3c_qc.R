if (exists("snakemake")) {
  qc_csv <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  qc_csv <- "results/figures/SupplementaryFigure3/SuppFig3c_qc.csv"
  plot_out <- "plots/figures/SupplementaryFigure3/SuppFig3c_qc.pdf"
  width <- 17
  height <- 9
}

# Supplementary Fig 3c (formerly RebuttalPT c [F42]), drawn from suppfig3c_qc_data.R: nucleus quality metrics per level-2 cell type (summarize_metadata.R): median,
# quartiles and whiskers to the most extreme value within 1.5 x IQR, outliers omitted. Counts and genes
# on a zero-safe pseudo-log10 axis. The PT states are shaded as in panels a and b.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

order <- c("PT", "aPT", "aPT2", "TAL", "DCT", "CNT", "PC", "IC-A", "IC-B", "EC", "POD", "PEC", "MES", "VSM-P",
           "FIB", "Immune")
n_pt <- 3  # PT, aPT, aPT2: shaded as in panels a and b
qc <- read_csv(qc_csv, show_col_types = FALSE)

theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.title = element_text(size = 7))

metric_plot <- function(metric_id, y_label, log_axis = FALSE) {
  d <- qc %>% filter(metric == metric_id) %>% mutate(level2 = factor(level2, levels = order))
  p <- ggplot(d, aes(level2)) +
    annotate("rect", xmin = 0.5, xmax = n_pt + 0.5, ymin = -Inf, ymax = Inf, fill = "#F3EBE4") +
    geom_boxplot(aes(ymin = lower, lower = q1, middle = median, upper = q3, ymax = upper),
                 stat = "identity", fill = "#D1D1D1", linewidth = 0.25, width = 0.65) +
    labs(x = NULL, y = y_label) + theme_7pt
  if (log_axis) p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                                            breaks = c(300, 1000, 3000, 10000), labels = scales::label_comma())
  p
}

p <- (metric_plot("nCount_RNA", "UMIs per nucleus", TRUE) | metric_plot("nFeature_RNA", "Genes per nucleus", TRUE)) /
  (metric_plot("pct_counts_mt", "Mitochondrial counts (%)") | metric_plot("scDblFinder.score", "Doublet score"))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
