# Fig 5g: Factor 1 PT enrichment score in RelA KO vs NT bulk RNA-seq after injury, boxplot with
# jittered replicates and a two-sided Welch t-test, drawn from fig5g_rela_factor1_score_data.R.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
  y_label <- snakemake@params[["y_label"]]
} else {
  csv_path <- "results/figures/Figure5/Fig5g_rela_factor1_score.csv"
  pdf_path <- "plots/figures/Figure5/Fig5g_rela_factor1_score.pdf"
  png_path <- "plots/figures/Figure5/Fig5g_rela_factor1_score.png"
  y_label <- "Factor 1 PT Enrichment Score"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(readr)
})

df <- readr::read_csv(csv_path, show_col_types = FALSE)

set.seed(1)  # fixed horizontal jitter
p <- df %>%
  ggplot2::ggplot(ggplot2::aes(x = .data$condition, y = .data$act)) +
  ggplot2::geom_boxplot(outlier.shape = NA) +
  ggplot2::geom_jitter(height = 0, width = 0.12, size = 1) +
  # Two-sided Welch t-test, as in the original submission
  ggpubr::stat_compare_means(
    comparisons = list(c("KO", "NT")), method = "t.test",
    method.args = list(alternative = "two.sided", var.equal = FALSE),
    size = 8 / ggplot2::.pt
  ) +
  ggplot2::scale_x_discrete(limits = c("NT", "KO")) +
  # Headroom above the data for the p-value bracket
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
  ggplot2::labs(x = NULL, y = y_label) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    text = ggplot2::element_text(size = 8),
    axis.text = ggplot2::element_text(size = 8, colour = "black")
  )

if (!exists("snakemake")) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
}

ggplot2::ggsave(pdf_path, p, width = 5.5, height = 6, units = "cm")
ggplot2::ggsave(png_path, p, width = 5.5, height = 6, units = "cm", dpi = 300)
