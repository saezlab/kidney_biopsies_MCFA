if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure4/SuppFig4b_associations.csv"
  width <- 10.3
  height <- 9.5
  plot_path <- "plots/figures/SupplementaryFigure4/SuppFig4b_associations.pdf"
}

# Supplementary Fig 4b (formerly RebuttalOtherFactors b), drawn from suppfig4b_associations_data.R: Figure 2d
# associations (continuous and categorical metadata, composition) for all five factors, plus nuclei-level QC under
# the composition block (two columns: clinical | composition + QC).
# Pearson blocks share one colour scale; cells are square. Asterisks (adjusted P < 0.05) are
# explained in the figure legend.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

src <- read.csv(csv_in, check.names = FALSE, stringsAsFactors = FALSE)
block <- function(b) {
  df <- src %>% filter(block == b) %>% mutate(Factor = as.character(Factor))
  lv <- df %>% distinct(row_order, Metadata) %>% arrange(desc(row_order))
  df %>% mutate(Metadata = factor(Metadata, levels = lv$Metadata))
}
corr <- block("continuous")
anova <- block("categorical")
clr <- block("composition")
qc <- block("qc")

max_abs_r <- ceiling(10 * max(abs(c(corr$Correlation, clr$Correlation, qc$Correlation)), na.rm = TRUE)) / 10
correlation_scale <- scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "white", midpoint = 0,
                                          limits = c(-max_abs_r, max_abs_r), breaks = c(-0.5, 0, 0.5), name = "Pearson r")

tile_theme <- theme_minimal() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7, vjust = 0.8),
        panel.grid = element_blank(), legend.position = "bottom",
        legend.key.height = unit(2, "mm"), legend.key.width = unit(4, "mm"),
        legend.margin = margin(0, 2, 0, 2), plot.margin = margin(1, 1, 1, 1))

tiles <- function(df, fill, title, show_x = FALSE) {
  p <- ggplot(df, aes(Factor, Metadata, fill = .data[[fill]])) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(significant, "*", "")), size = 7 / .pt, vjust = 0.75, family = "Arial") +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = if (show_x) "Factor" else NULL, y = title) +
    tile_theme
  if (!show_x) p <- p + theme(axis.text.x = element_blank())
  p
}

p_anova <- tiles(anova, "F_statistic", "Categorical") +
  scale_fill_gradient(low = "white", high = "#5E3C99", breaks = scales::breaks_extended(n = 3), name = "F statistic")
p_clr <- tiles(clr, "Correlation", "Composition (CLR)", show_x = TRUE) + correlation_scale
p_corr <- tiles(corr, "Correlation", "Continuous", show_x = TRUE) + correlation_scale
p_qc <- tiles(qc, "Correlation", "QC") + correlation_scale

# One grid with a row per metadata row; factor labels sit at the top of each column so all
# columns share that gutter, and an aspect ratio of rows / factors keeps the cells square.
n_factors <- length(unique(corr$Factor))
square <- function(p, df) p + theme(aspect.ratio = nlevels(df$Metadata) / n_factors)
n <- c(corr = nlevels(corr$Metadata), anova = nlevels(anova$Metadata), clr = nlevels(clr$Metadata),
       qc = nlevels(qc$Metadata))
clinical <- c(area(1, 1, n[["corr"]], 1), area(n[["corr"]] + 1, 1, n[["corr"]] + n[["anova"]], 1))
n_rows <- max(n[["corr"]] + n[["anova"]], n[["clr"]] + n[["qc"]])
design <- c(clinical, area(1, 2, n[["clr"]], 2), area(n[["clr"]] + 1, 2, n[["clr"]] + n[["qc"]], 2))

p <- wrap_plots(square(p_corr, corr), square(p_anova, anova), square(p_clr, clr), square(p_qc, qc),
                design = design, heights = rep(1, n_rows)) +
  plot_layout(guides = "collect") &
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5, barwidth = unit(1.8, "cm"))) &
  theme(legend.position = "bottom", legend.box = "horizontal")

ggsave(plot_path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
