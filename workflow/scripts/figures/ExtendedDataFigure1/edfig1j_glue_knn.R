# Extended Data Fig 1j: fraction of RNA level-1 labels among the k nearest snRNA-seq neighbours (GLUE
# space) of each snATAC-seq level-1 cell type, drawn from edfig1j_glue_knn_data.R.
if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  level1_order <- unlist(snakemake@params[["level1_order"]])
} else {
  csv_in <- "results/figures/ExtendedDataFigure1/EDFig1j_glue_knn.csv"
  plot_out <- "plots/figures/ExtendedDataFigure1/EDFig1j_glue_knn.pdf"
  level1_order <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
})

fractions <- read_csv(csv_in, show_col_types = FALSE)
k <- unique(fractions$k)

mat <- fractions %>%
  select(atac_level1, rna_level1, neighbor_fraction) %>%
  pivot_wider(names_from = rna_level1, values_from = neighbor_fraction)
levels_present <- intersect(level1_order, mat$atac_level1)
mat <- as.matrix(data.frame(mat[match(levels_present, mat$atac_level1), levels_present], row.names = levels_present,
                            check.names = FALSE))

fs <- gpar(fontsize = 7, fontfamily = "Arial")
cell_mm <- 4.5
ht <- Heatmap(mat,
              name = "Neighbour fraction",
              col = colorRamp2(c(0, 1), c("white", "#B2182B")),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_names_gp = fs,
              column_names_gp = fs,
              column_title = sprintf("RNA neighbours (level1, k=%d)", k),
              column_title_side = "bottom",
              column_title_gp = fs,
              rect_gp = gpar(col = "white", lwd = 0.5),
              width = unit(cell_mm * ncol(mat), "mm"),
              height = unit(cell_mm * nrow(mat), "mm"),
              heatmap_legend_param = list(title_gp = fs, labels_gp = fs, direction = "horizontal",
                                          legend_width = unit(2.5, "cm"), title_position = "topcenter",
                                          at = c(0, 0.5, 1)))

width_cm <- 8.3
height_cm <- 7.5
cairo_pdf(plot_out, width = width_cm / 2.54, height = height_cm / 2.54, family = "Arial")
draw(ht, heatmap_legend_side = "bottom", row_title = "ATAC cell type (level1)", row_title_gp = fs)
invisible(dev.off())
