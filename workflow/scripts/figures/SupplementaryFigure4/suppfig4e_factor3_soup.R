if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  views <- unlist(snakemake@params[["views"]])
  ncol <- snakemake@params[["ncol"]]
  aspect_ratio <- snakemake@params[["aspect_ratio"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.csv"
  factor_name <- "Factor3"
  views <- c("Immune", "EC", "POD", "Stromal")
  ncol <- 4
  aspect_ratio <- 1
  width <- 12.8
  height <- 5.2
  plot_out <- "plots/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.pdf"
}

# Supplementary Fig 4e (formerly RebuttalOtherFactors e), drawn from suppfig4e_factor3_soup_data.R: loading of each gene in a view versus its mean fraction of the SoupX
# soup (ambient RNA), coloured by level-1 marker status (marker of the view's own cell type, of
# another cell type, or neither). Markers are read from the existing Seurat level-1
# FindAllMarkers table, not retested. Labelled: contamination_gene in every view plus the view's
# own marker from view_markers (the markers used in h).
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
})

colours <- c("Marker of this cell type" = "#B2182B", "Marker of another cell type" = "#2166AC",
             "Not a marker" = "grey80")
# One row per view and gene, in drawing order (suppfig4e_factor3_soup_data.R)
df <- read_csv(csv_in, show_col_types = FALSE) %>%
  mutate(view = factor(view, levels = views), group = factor(group, levels = rev(names(colours))))
labelled <- df %>% filter(labelled)

p <- ggplot(df, aes(Loading, soup_mean, colour = group)) +
  geom_point(size = 0.4, stroke = 0) +
  geom_point(data = labelled, size = 1.2, stroke = 0.3, shape = 21, fill = NA, colour = "black") +
  geom_text_repel(data = labelled, aes(label = gene), size = 7 / .pt, family = "Arial", fontface = "italic",
                  colour = "black", bg.color = "white", bg.r = 0.2,
                  segment.size = 0.25, segment.colour = "black", min.segment.length = 0,
                  box.padding = 0.5, point.padding = 0.2, force = 3, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = colours, breaks = names(colours), name = NULL) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3)) +
  scale_y_log10(labels = function(x) format(x, scientific = TRUE, digits = 1)) +
  facet_wrap(~ view, ncol = ncol, scales = "free_x") +
  labs(x = sprintf("%s loading", sub("Factor", "Factor ", factor_name)),
       y = "Mean soup fraction") +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        strip.text = element_text(size = 7), strip.background = element_blank(),
        legend.text = element_text(size = 7), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(3, "mm"),
        panel.spacing.x = unit(2, "mm"))

p <- p + theme(aspect.ratio = aspect_ratio)

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
