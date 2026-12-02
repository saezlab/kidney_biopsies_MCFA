# Fig 1g: snATAC-seq UMAP in the style of the RNA UMAP (Fig 1f), coloured and labelled by the
# shared level1 labels, drawn from the source data written by fig1g_atac_umap_data.R.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure1/Fig1g_atac_umap.csv"
  plot_path <- "plots/figures/Figure1/Fig1g_atac_umap.pdf"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ragg)
})

# Same colours as the level1 cell types of the RNA UMAP
point_colors <- c(
  "PT" = "#C05A3A",
  "TAL" = "#C2B35A",
  "DCT" = "#3F8D3A",
  "CNT_PC" = "#6BD868",
  "IC" = "#3D8F93",
  "Stromal" = "#7C55A5",
  "EC" = "#5E8FBA",
  "Immune" = "#C83FA8",
  "POD" = "#D8908C",
  "PEC" = "#E8B1AA"
)

# One row per nucleus
plot_df <- read.csv(csv_path) %>%
  dplyr::mutate(color_key = factor(level1, levels = names(point_colors)))

message("Plotted ATAC nuclei: ", nrow(plot_df))

pad <- function(r) r + c(-1, 1) * diff(r) * 0.04
x_limits <- pad(range(plot_df$umap_1))
y_limits <- pad(range(plot_df$umap_2))

tmp_png <- tempfile(fileext = ".png")
set.seed(1)  # fixed drawing order of the shuffled points
ragg::agg_png(tmp_png, width = 1800, height = 1500, units = "px", background = "transparent", res = 220)
print(
  ggplot(plot_df[sample(nrow(plot_df)), ], aes(umap_1, umap_2, color = color_key)) +
    geom_point(size = 0.3, alpha = 0.5) +
    scale_color_manual(values = point_colors, drop = FALSE) +
    coord_cartesian(xlim = x_limits, ylim = y_limits, expand = FALSE) +
    theme_void() +
    theme(legend.position = "none")
)
invisible(grDevices::dev.off())
point_raster <- png::readPNG(tmp_png)
unlink(tmp_png)

level1_labels <- plot_df %>%
  dplyr::group_by(label = level1) %>%
  dplyr::summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop")

label_layer <- function(data, fontface, size, color) {
  ggrepel::geom_text_repel(
    data = data, aes(x = umap_1, y = umap_2, label = label), inherit.aes = FALSE,
    fontface = fontface, size = size, color = color, min.segment.length = 0,
    box.padding = 0.25, point.padding = 0.1, segment.color = "grey60",
    segment.size = 0.2, max.overlaps = Inf, seed = 1
  )
}

p <- ggplot() +
  annotation_raster(as.raster(point_raster),
                    xmin = x_limits[1], xmax = x_limits[2], ymin = y_limits[1], ymax = y_limits[2]) +
  coord_cartesian(xlim = x_limits, ylim = y_limits, expand = FALSE) +
  labs(x = "UMAP1", y = "UMAP2") +
  theme_classic(base_size = 11) +
  theme(axis.ticks = element_blank(), axis.text = element_blank()) +
  label_layer(level1_labels, "bold", 4.2, "black")

ggsave(plot_path, p, width = 7.2, height = 7, useDingbats = FALSE)
