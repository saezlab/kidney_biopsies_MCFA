if (exists("snakemake")) {
  coords_csv <- snakemake@input[["coords"]]
  annotations_csv <- snakemake@input[["annotations"]]
  # The data rule selects the nuclei and writes them as csv; the plot rule draws from that csv
  csv_in <- snakemake@input[["csv"]]
  csv_out <- snakemake@output[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  rna_colours <- unlist(snakemake@params[["rna_colours"]])
  atac_colours <- unlist(snakemake@params[["atac_colours"]])
  atac_labels <- unlist(snakemake@params[["atac_labels"]])
  shared_legend <- snakemake@params[["shared_legend"]]
  rna_legend_rows <- snakemake@params[["rna_legend_rows"]]
  atac_legend_rows <- snakemake@params[["atac_legend_rows"]]
  panels <- unlist(snakemake@params[["panels"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  display_labels <- unlist(snakemake@params[["display_labels"]])
  # TRUE pads the shorter axis so the plot area is square (equal panel sizes next to other square UMAPs)
  square_panel <- isTRUE(snakemake@params[["square_panel"]])
  # Optional fixed size (cm) of each plot area, so panels line up with other UMAPs regardless of legends
  panel_size_cm <- snakemake@params[["panel_size_cm"]]
  # Optional title templates; %s is replaced by the formatted number of nuclei
  rna_title <- snakemake@params[["rna_title"]]
  atac_title <- snakemake@params[["atac_title"]]
} else {
  coords_csv <- "results/glue/no_control_AKI_no_pt_C5/coembedding_umap.csv"
  annotations_csv <- "results/glue/no_control_AKI_no_pt_C5/coembedding_annotations.csv"
  csv_in <- NULL
  csv_out <- NULL
  plot_out <- "plots/figures/RebuttalGluePT/no_control_AKI_no_pt_C5/a_coembedding.pdf"
  rna_colours <- c(PT = "#0072B2", aPT = "#D55E00")
  atac_colours <- c(PT = "#0072B2", aPT = "#D55E00")
  atac_labels <- c(pt_C3 = "PT", pt_C6 = "aPT")
  shared_legend <- TRUE
  rna_legend_rows <- 1
  atac_legend_rows <- 1
  panels <- c("rna", "atac")
  width <- 17
  height <- 9.5
  display_labels <- NULL
  square_panel <- FALSE
  panel_size_cm <- NULL
  rna_title <- NULL
  atac_title <- NULL
}

# RebuttalGluePT a, RebuttalATACPT b, e: selected PT nuclei in the GLUE co-embedding UMAP. RNA nuclei are selected
# by their level-2 label (names of rna_colours); ATAC nuclei by cluster (names of atac_labels) and coloured by
# the label each cluster maps to. PT and aPT have the colours of pt_C3 and pt_C6. The
# points are rasterised as in Extended Data Fig 1i; panels (one or both modalities, in the given order)
# share axis limits set by the full range of the selected nuclei of both modalities, so that none are cropped.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

if (is.null(csv_in)) {
  coords <- read_csv(coords_csv, show_col_types = FALSE)
  annotations <- read_csv(annotations_csv, col_types = cols(.default = "c"))
  d <- coords %>% inner_join(annotations %>% select(coembedding_id, rna_annotation, atac_cluster), by = "coembedding_id")
  message("Coordinates: ", nrow(coords), "; matched to annotations: ", nrow(d), "; unmatched: ", nrow(coords) - nrow(d))

  rna <- d %>% filter(modality == "RNA", rna_annotation %in% names(rna_colours)) %>%
    transmute(UMAP1, UMAP2, label = rna_annotation)
  atac <- d %>% filter(modality == "ATAC", atac_cluster %in% names(atac_labels)) %>%
    transmute(UMAP1, UMAP2, cluster = atac_cluster, label = unname(atac_labels[atac_cluster]))
  message("RNA nuclei: ", paste(names(table(rna$label)), table(rna$label), collapse = ", "))
  message("ATAC nuclei: ", paste(names(table(atac$cluster)), table(atac$cluster), collapse = ", "))
  # Labels as drawn (display_labels, e.g. dPT -> aPT2); the plot mode maps the colour names the same way
  shown <- function(x) ifelse(x %in% names(display_labels), unname(display_labels[x]), x)
  write_csv(bind_rows(rna %>% transmute(modality = "RNA", UMAP1, UMAP2, cluster = NA_character_, label = shown(label)),
                      atac %>% transmute(modality = "ATAC", UMAP1, UMAP2, cluster, label)), csv_out)
} else {
  # Selected nuclei as written above (RNA labels already as drawn)
  nuclei <- read_csv(csv_in, show_col_types = FALSE, col_types = cols(cluster = col_character()))
  rna <- nuclei %>% filter(modality == "RNA") %>% transmute(UMAP1, UMAP2, label)
  atac <- nuclei %>% filter(modality == "ATAC") %>% transmute(UMAP1, UMAP2, cluster, label)
  message("RNA nuclei: ", nrow(rna), "; ATAC nuclei: ", nrow(atac))
}
if (is.null(plot_out)) quit(save = "no")

# Colour names as drawn (display_labels, e.g. dPT -> aPT2)
relabel <- function(x) { i <- x %in% names(display_labels); x[i] <- unname(display_labels[x[i]]); x }
names(rna_colours) <- relabel(names(rna_colours))

xlim <- range(c(rna$UMAP1, atac$UMAP1))
ylim <- range(c(rna$UMAP2, atac$UMAP2))
if (square_panel) {
  half <- max(diff(xlim), diff(ylim)) / 2
  xlim <- mean(xlim) + c(-half, half)
  ylim <- mean(ylim) + c(-half, half)
}
aspect <- diff(ylim) / diff(xlim)

theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.title = element_text(size = 7),
        axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_line(linewidth = 0.3),
        plot.title = element_text(size = 7, hjust = 0.5), legend.text = element_text(size = 7),
        legend.title = element_blank(), legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.position = "bottom")

raster_panel <- function(df, colours, title, point_size, legend_rows) {
  df <- df %>% mutate(label = factor(label, levels = names(colours))) %>% sample_frac(1)
  png_path <- tempfile(fileext = ".png")
  points <- ggplot(df, aes(UMAP1, UMAP2, colour = label)) +
    geom_point(size = point_size, stroke = 0, shape = 16) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) + scale_y_continuous(limits = ylim, expand = c(0, 0)) +
    theme_void()
  ragg::agg_png(png_path, width = 8, height = 8 * aspect, units = "cm", res = 600, background = "transparent")
  print(points)
  invisible(dev.off())
  img <- png::readPNG(png_path)
  keys <- data.frame(UMAP1 = xlim[1], UMAP2 = ylim[1], label = factor(names(colours), levels = names(colours)))
  ggplot(keys, aes(UMAP1, UMAP2, colour = label)) +
    annotation_raster(img, xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2]) +
    geom_point(size = 0, alpha = 0) +
    scale_colour_manual(values = colours, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1), nrow = legend_rows)) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = "UMAP1", y = "UMAP2", title = title) +
    theme_7pt
}

set.seed(1)  # fixed drawing order of the shuffled points
# Same point size in both modalities, as in Extended Data Fig 1i
point_size <- 0.35
drawn <- list(
  rna = raster_panel(rna, rna_colours,
                     if (is.null(rna_title)) sprintf("snRNA-seq\n(%s nuclei)", format(nrow(rna), big.mark = ","))
                     else sprintf(rna_title, format(nrow(rna), big.mark = ",")),
                     point_size, rna_legend_rows),
  atac = raster_panel(atac, atac_colours,
                      if (is.null(atac_title)) sprintf("snATAC-seq\n(%s nuclei)", format(nrow(atac), big.mark = ","))
                      else sprintf(atac_title, format(nrow(atac), big.mark = ",")),
                      point_size, atac_legend_rows)
)
p <- wrap_plots(drawn[panels], nrow = 1)
if (isTRUE(shared_legend)) p <- p + plot_layout(guides = "collect") & theme(legend.position = "bottom")
if (!is.null(panel_size_cm)) {
  p <- p + plot_layout(widths = unit(rep(panel_size_cm, length(panels)), "cm"), heights = unit(panel_size_cm, "cm"))
}
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
