if (exists("snakemake")) {
  expression_csv <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  panel_id <- snakemake@params[["panel"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  expression_csv <- "results/figures/SupplementaryFigure3/SuppFig3ab_markers.csv"
  plot_out <- "plots/figures/SupplementaryFigure3/SuppFig3a_pt_markers.pdf"
  panel_id <- "A"
  width <- 8.3
  height <- 7.5
}

# Supplementary Fig 3a,b (formerly RebuttalPT a, b [F41]), drawn from suppfig3ab_markers_data.R: dot plot of SCT expression per level-2 cell type for one gene panel of
# summarize_expression.R (A: PT identity and injury markers; B: top 10 aPT2 (formerly dPT) markers).
# Colour, mean log1p expression z-scored per gene across the 16 level-2 types; dot size, % of nuclei
# expressing. The PT states are shaded.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

order <- c("PT", "aPT", "aPT2", "TAL", "DCT", "CNT", "PC", "IC-A", "IC-B", "EC", "POD", "PEC", "MES", "VSM-P",
           "FIB", "Immune")
expression <- read_csv(expression_csv, show_col_types = FALSE)
# Symmetric colour limits shared by both gene panels
max_abs <- max(abs(expression$avg_exp_scaled))
d <- expression %>% filter(panel == panel_id)
genes <- d %>% arrange(gene_order) %>% distinct(gene) %>% pull(gene)
d <- d %>% mutate(gene = factor(gene, levels = genes), level2 = factor(level2, levels = rev(order)))

p <- ggplot(d, aes(gene, level2)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = length(order) - 2.5, ymax = length(order) + 0.5,
           fill = "#F3EBE4") +
  # Diverging blue-white-red (ColorBrewer RdBu ends), red = high; thin grey outline keeps
  # near-zero (white) dots visible
  geom_point(aes(size = pct_exp, fill = avg_exp_scaled), shape = 21, colour = "grey60", stroke = 0.15) +
  scale_radius(range = c(0, 2.5), name = "% expressing") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-max_abs, max_abs), breaks = c(-2, 0, 2), labels = c("\u22122", "0", "2"),
                       name = "Scaled expression") +
  guides(fill = guide_colourbar(order = 1, theme = theme(legend.key.width = unit(18, "mm"),
                                                         legend.key.height = unit(2, "mm"))),
         size = guide_legend(order = 2, nrow = 1)) +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7), legend.position = "bottom",
        legend.direction = "horizontal", legend.title.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), legend.key.size = unit(3, "mm"))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
