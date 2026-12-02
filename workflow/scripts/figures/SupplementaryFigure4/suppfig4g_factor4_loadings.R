if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  views <- unlist(snakemake@params[["views"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.csv"
  factor_name <- "Factor4"
  views <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  width <- 8
  height <- 6
  plot_out <- "plots/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.pdf"
}

# Supplementary Fig 4g (formerly RebuttalOtherFactors g), drawn from suppfig4g_factor4_loadings_data.R: loadings shared across views, the top_n most positive and most negative genes by mean loading
# over the views a gene is in (at least min_views), shown in every view as dots (colour: loading,
# size: mean log1p expression, as in Supplementary Fig 4h), with the gene class as a
# left strip.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

class_colours <- c("Nuclear speck (GO)" = "#CC79A7", "Antisense lncRNA" = "#E69F00",
                   "Ribosomal protein" = "#009E73", "Other" = "grey80")
class_labels <- c("Nuclear speck (GO)" = "Nuclear speck", "Antisense lncRNA" = "Antisense lncRNA",
                  "Ribosomal protein" = "Ribosomal", "Other" = "Other")

# One row per selected gene and view (suppfig4g_factor4_loadings_data.R); gene_row = row from the top
src <- read_csv(csv_in, show_col_types = FALSE)
genes <- src %>% distinct(gene_row, gene) %>% arrange(gene_row) %>% pull(gene)
plot_df <- src %>% select(view, gene, Loading, centering_mean) %>%
  mutate(gene = factor(gene, levels = rev(genes)), view = factor(view, levels = views))
gene_class <- src %>% distinct(gene, class) %>%
  mutate(gene = factor(gene, levels = rev(genes)), class = factor(class, levels = names(class_colours)))

max_abs <- ceiling(2 * max(abs(plot_df$Loading))) / 2
loading_scale <- scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                      limits = c(-max_abs, max_abs), breaks = scales::breaks_extended(n = 3),
                                      name = sprintf("%s loading", sub("Factor", "Factor ", factor_name)),
                                      guide = guide_colourbar(title.position = "top", direction = "horizontal",
                                                              barwidth = unit(1.6, "cm"), barheight = unit(2, "mm"),
                                                              order = 1))
base_theme <- theme_minimal() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), panel.grid = element_blank(),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        legend.key.size = unit(2.5, "mm"), plot.margin = margin(0, 1, 0, 1))

# Invisible tiles carry the gene-class legend, placed right of the dots (centred on them)
p_main <- ggplot(plot_df, aes(view, gene)) +
  geom_tile(data = gene_class, aes(x = factor(views[1], levels = views), y = gene, fill = class), alpha = 0,
            inherit.aes = FALSE) +
  scale_fill_manual(values = class_colours, labels = class_labels, drop = TRUE, name = NULL,
                    guide = guide_legend(position = "right", override.aes = list(alpha = 1), order = 3)) +
  geom_point(aes(size = centering_mean, colour = Loading)) +
  loading_scale +
  scale_size_continuous(range = c(0.3, 2.5), breaks = scales::breaks_extended(n = 3), name = "Mean\nlog1p",
                        guide = guide_legend(order = 3)) +
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), axis.text.y = element_blank())
p_class <- ggplot(gene_class, aes(1, gene, fill = class)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = class_colours, labels = class_labels, drop = TRUE, name = NULL,
                    guide = guide_legend(ncol = 1, order = 2)) +
  scale_x_continuous(expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = 0.6)) +
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(axis.text.x = element_blank(), axis.text.y = element_text(size = 6, face = "italic"))

# Gene-class legend right of the dots; loading and expression legends under them
p <- wrap_plots(p_class + theme(legend.position = "none"),
                p_main + theme(legend.position = "bottom", legend.box = "horizontal",
                               legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(2, "mm")),
                widths = c(1, length(views)))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
