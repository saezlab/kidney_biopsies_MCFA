# Extended Data Fig 1d: level2 marker gene dot plot (dot size = % nuclei expressing, colour = scaled
# mean SCT expression), drawn from edfig1d_rna_level2_markers_data.R. The ggplot is built as
# Seurat::DotPlot (Seurat 5.4.0) builds it, with the additions below.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1d_rna_level2_markers.csv"
  plot_path <- "plots/figures/ExtendedDataFigure1/EDFig1d_rna_level2_markers.pdf"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
})

ordered_levels <- function(tbl, label, order) {
  lv <- dplyr::distinct(tbl, .data[[order]], .data[[label]]) %>% dplyr::arrange(.data[[order]])
  lv[[label]]
}

src <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
data.plot <- data.frame(
  avg.exp = src$avg_expression,
  pct.exp = src$pct_expressed,
  features.plot = factor(src$gene, levels = ordered_levels(src, "gene", "gene_order")),
  id = factor(src$level2, levels = ordered_levels(src, "level2", "level2_axis_order")),
  avg.exp.scaled = src$avg_expression_scaled,
  feature.groups = factor(src$level1, levels = ordered_levels(src, "level1", "level1_order"))
)

# Seurat::DotPlot(dot.scale = 5, cols = c("lightgrey", "darkblue"), feature groups from a named list)
p_dot <- ggplot(data = data.plot, mapping = aes(x = .data[["features.plot"]], y = .data[["id"]])) +
  geom_point(mapping = aes(size = .data[["pct.exp"]], color = .data[["avg.exp.scaled"]])) +
  scale_radius(range = c(0, 5), limits = c(NA, NA)) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  guides(size = guide_legend(title = "Percent Expressed")) +
  labs(x = "Features", y = "Identity") +
  theme_cowplot() +
  facet_grid(rows = ~feature.groups, scales = "free_x", space = "free_x", switch = "y") +
  theme(panel.spacing = unit(x = 1, units = "lines"), strip.background = element_blank()) +
  guides(color = guide_colorbar(title = "Average Expression"))

# Additions to the DotPlot
p_dot <- p_dot +
  Seurat::RotatedAxis() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(size = 8),
    axis.text.y = ggplot2::element_text(size = 9),
    axis.title.x = ggplot2::element_text(size = 10),
    axis.title.y = ggplot2::element_text(size = 10),
    strip.text = ggplot2::element_text(size = 10)
  )
max_abs <- max(abs(p_dot$data$avg.exp.scaled), na.rm = TRUE)
p_dot <- p_dot + ggplot2::scale_color_gradient(low = "lightgrey", high = "darkblue", limits = c(-max_abs, max_abs))

plot_width <- min(30, max(12, 0.35 * nlevels(data.plot$features.plot)))
plot_height <- max(8, 0.35 * nlevels(data.plot$id))
ggplot2::ggsave(
  filename = plot_path,
  plot = p_dot,
  width = plot_width,
  height = plot_height,
  units = "in"
)
