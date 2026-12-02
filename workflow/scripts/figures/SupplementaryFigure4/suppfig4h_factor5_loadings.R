if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  views <- unlist(snakemake@params[["views"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.csv"
  factor_name <- "Factor5"
  views <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  width <- 4.7
  height <- 6
  plot_out <- "plots/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.pdf"
}

# Supplementary Fig 4h (formerly RebuttalOtherFactors h), drawn from suppfig4h_factor5_loadings_data.R: loadings of a given list of genes (rows, in the given order) in every
# view (columns, in the given order), with loading as colour and mean log1p expression as size.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# One row per gene and view (suppfig4h_factor5_loadings_data.R)
src <- read_csv(csv_in, show_col_types = FALSE)
genes <- src %>% distinct(gene_row, gene) %>% arrange(gene_row) %>% pull(gene)
plot_df <- src %>% select(view, gene, Loading, centering_mean) %>%
  mutate(gene = factor(gene, levels = rev(genes)), view = factor(view, levels = views))
max_abs <- ceiling(2 * max(abs(plot_df$Loading))) / 2

p <- ggplot(plot_df, aes(view, gene)) +
  geom_point(aes(size = centering_mean, colour = Loading)) +
  scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-max_abs, max_abs), breaks = scales::breaks_extended(n = 3),
                         name = sprintf("%s loading", sub("Factor", "Factor ", factor_name))) +
  scale_size_continuous(range = c(0.3, 2.5), breaks = scales::breaks_extended(n = 3), name = "Mean\nlog1p") +
  guides(colour = guide_colourbar(title.position = "top", barwidth = unit(1.3, "cm"), barheight = unit(2, "mm"), order = 1),
         size = guide_legend(title.position = "top", order = 2)) +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(face = "italic"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        legend.key.size = unit(2.5, "mm"), legend.position = "bottom", legend.location = "plot", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.5, "mm"))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
