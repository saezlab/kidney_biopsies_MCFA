# Extended Data Fig 1i: GLUE co-embedding UMAP of snRNA-seq and snATAC-seq nuclei, both coloured by
# level 1, with one legend below the two panels; drawn from edfig1i_glue_coembedding_data.R. The point
# shuffle is seeded.
if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  level1_order <- unlist(snakemake@params[["level1_order"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv_in <- "results/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.csv"
  plot_out <- "plots/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.pdf"
  level1_order <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  width <- 17
  height <- 9.5
}

# RebuttalGlue a [F53]: GLUE co-embedding UMAP of snRNA-seq and snATAC-seq nuclei, both coloured by level 1
# in the colours of plot_glue_coembedding.py (Figure 1f/g), with one legend below the two panels.
# The points are rasterised: each panel's point layer is drawn to a 600 dpi PNG at the panel's
# aspect ratio and placed under vector axes and legends (rplot has no ggrastr).
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

level1_colours <- c(PT = "#C05A3A", TAL = "#C2B35A", DCT = "#3F8D3A", CNT_PC = "#6BD868", IC = "#3D8F93",
                    EC = "#5E8FBA", POD = "#D8908C", PEC = "#E8B1AA", Stromal = "#7C55A5", Immune = "#C83FA8")
level1_colours <- level1_colours[level1_order]

nuclei <- read_csv(csv_in, show_col_types = FALSE, col_types = cols(cluster = col_character()))
d <- nuclei
rna <- nuclei %>% filter(modality == "RNA") %>% transmute(UMAP1, UMAP2, label)
atac <- nuclei %>% filter(modality == "ATAC") %>% transmute(UMAP1, UMAP2, cluster, label)
message("RNA nuclei: ", nrow(rna), "; ATAC nuclei: ", nrow(atac))

xlim <- range(d$UMAP1)
ylim <- range(d$UMAP2)
aspect <- diff(ylim) / diff(xlim)

theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.title = element_text(size = 7),
        axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_line(linewidth = 0.3),
        plot.title = element_text(size = 7, hjust = 0.5), legend.text = element_text(size = 7),
        legend.title = element_blank(), legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0))

raster_panel <- function(df, title, point_size) {
  df <- df %>% mutate(label = factor(label, levels = names(level1_colours))) %>% sample_frac(1)
  png_path <- tempfile(fileext = ".png")
  points <- ggplot(df, aes(UMAP1, UMAP2, colour = label)) +
    geom_point(size = point_size, stroke = 0, shape = 16) +
    scale_colour_manual(values = level1_colours, guide = "none") +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) + scale_y_continuous(limits = ylim, expand = c(0, 0)) +
    theme_void()
  ragg::agg_png(png_path, width = 8, height = 8 * aspect, units = "cm", res = 600, background = "transparent")
  print(points)
  invisible(dev.off())
  img <- png::readPNG(png_path)
  keys <- data.frame(UMAP1 = xlim[1], UMAP2 = ylim[1], label = factor(names(level1_colours), levels = names(level1_colours)))
  ggplot(keys, aes(UMAP1, UMAP2, colour = label)) +
    annotation_raster(img, xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2]) +
    geom_point(size = 0, alpha = 0) +
    scale_colour_manual(values = level1_colours, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1), nrow = 1)) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = "UMAP1", y = "UMAP2", title = title) +
    theme_7pt
}

set.seed(1)  # fixed drawing order of the shuffled points
# Same point size in both modalities (about 0.75 pt across, as s = 0.6 in plot_glue_coembedding.py)
point_size <- 0.35
p <- (raster_panel(rna, sprintf("snRNA-seq (%s nuclei)", format(nrow(rna), big.mark = ",")), point_size) |
  raster_panel(atac, sprintf("snATAC-seq (%s nuclei)", format(nrow(atac), big.mark = ",")), point_size)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
