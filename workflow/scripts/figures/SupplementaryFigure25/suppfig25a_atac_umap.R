if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  atac_colours <- unlist(snakemake@params[["atac_colours"]])
  legend_position <- snakemake@params[["legend_position"]]
  legend_rows <- snakemake@params[["legend_rows"]]
  # Optional fixed size (cm) of the square plot area, so panels line up with other UMAPs regardless of legends
  panel_size_cm <- snakemake@params[["panel_size_cm"]]
  title <- snakemake@params[["title"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure25/SuppFig25a_atac_umap.csv"
  atac_colours <- c(pt_C1 = "#E69F00", pt_C2 = "#CC79A7", pt_C3 = "#0072B2", pt_C4 = "#56B4E9",
                    pt_C5 = "#666666", pt_C6 = "#D55E00")
  legend_position <- "bottom"
  legend_rows <- 3
  panel_size_cm <- 3.8
  title <- "snATAC-seq embedding\n "
  width <- 5.6
  height <- 7
  plot_out <- "plots/figures/SupplementaryFigure25/SuppFig25a_atac_umap.pdf"
}

# Supplementary Fig 25a (formerly RebuttalATACPT a), drawn from suppfig25a_atac_umap_data.R: the snATAC-seq PT clusters in the UMAP of all snATAC-seq nuclei (the embedding of Figure 1). All
# other nuclei are grey and the axes span all nuclei, so none are cropped. The points are rasterised as in Fig 1f.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

other_label <- "Other nuclei"
other_colour <- "#DDDDDD"

colours <- c(atac_colours, setNames(other_colour, other_label))
# One row per nucleus (suppfig25a_atac_umap_data.R)
d <- read_csv(csv_in, show_col_types = FALSE) %>% rename(X = UMAP1, Y = UMAP2)
message("Nuclei: ", paste(names(table(d$label)), table(d$label), collapse = ", "))

xlim <- range(d$X)
ylim <- range(d$Y)
# Square plot area without distorting the UMAP: widen the shorter axis range to the longer one, data centred
half <- max(diff(xlim), diff(ylim)) / 2
xlim <- mean(xlim) + c(-half, half)
ylim <- mean(ylim) + c(-half, half)
aspect <- diff(ylim) / diff(xlim)

set.seed(1)  # fixed drawing order of the shuffled PT points
# Other nuclei first, then the PT clusters in random order
d <- bind_rows(d %>% filter(label == other_label), d %>% filter(label != other_label) %>% sample_frac(1)) %>%
  mutate(label = factor(label, levels = names(colours)))
png_path <- tempfile(fileext = ".png")
points <- ggplot(d, aes(X, Y, colour = label)) +
  geom_point(size = 0.35, stroke = 0, shape = 16) +
  scale_colour_manual(values = colours, guide = "none") +
  scale_x_continuous(limits = xlim, expand = c(0, 0)) + scale_y_continuous(limits = ylim, expand = c(0, 0)) +
  theme_void()
ragg::agg_png(png_path, width = 8, height = 8 * aspect, units = "cm", res = 600, background = "transparent")
print(points)
invisible(dev.off())
img <- png::readPNG(png_path)

keys <- data.frame(X = xlim[1], Y = ylim[1], label = factor(names(colours), levels = names(colours)))
p <- ggplot(keys, aes(X, Y, colour = label)) +
  annotation_raster(img, xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2]) +
  geom_point(size = 0, alpha = 0) +
  scale_colour_manual(values = colours, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1), nrow = legend_rows)) +
  coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(x = "UMAP1", y = "UMAP2", title = title) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.title = element_text(size = 7),
        axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_line(linewidth = 0.3),
        plot.title = element_text(size = 7, hjust = 0.5), legend.text = element_text(size = 7),
        legend.title = element_blank(), legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.position = legend_position)
p <- wrap_plots(p) + plot_layout(widths = unit(panel_size_cm, "cm"), heights = unit(panel_size_cm, "cm"))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
