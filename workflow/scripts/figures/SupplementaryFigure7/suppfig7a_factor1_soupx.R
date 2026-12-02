# Supplementary Fig 7a (formerly RebuttalAmbient1 a): paper-model Factor 1 score versus the SoupX contamination
# fraction per sample (Pearson r, BH-adjusted P as in Supp Fig 4b), drawn from suppfig7a_factor1_soupx_data.R.
if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.csv"
  plot_out <- "plots/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.pdf"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        strip.text = element_text(size = 7), strip.background = element_blank(), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2f", p))
corner <- function(label) {
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1, label = label, size = 7 / .pt,
           family = "Arial", lineheight = 0.9)
}
scatter_mm <- 28

obs <- read_csv(csv_in, show_col_types = FALSE)
qc <- obs %>% distinct(Correlation = pearson_r, Adjusted_P_value = adjusted_p)
p_a <- ggplot(obs, aes(soupx_rho, score)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.6, colour = "grey30") +
  corner(sprintf("n = %d\nr = %.2f\nadj. P = %s", nrow(obs), qc$Correlation, fmt_p(qc$Adjusted_P_value))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  scale_x_continuous(breaks = c(0.1, 0.2, 0.3)) +
  labs(x = "SoupX contamination fraction", y = "Factor 1 score") +
  theme_7pt
save_fixed(p_a + plot_layout(widths = unit(scatter_mm, "mm"), heights = unit(scatter_mm, "mm")), plot_out)
