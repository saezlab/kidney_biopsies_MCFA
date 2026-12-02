if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  rna_labels <- unlist(snakemake@params[["rna_labels"]])
  atac_clusters <- unlist(snakemake@params[["atac_clusters"]])
  k <- snakemake@params[["k"]]
  width_cm <- snakemake@params[["width"]]
  height_cm <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
  display_labels <- unlist(snakemake@params[["display_labels"]])
} else {
  csv_in <- "results/figures/SupplementaryFigure25/SuppFig25e_atac_knn.csv"
  rna_labels <- c("PT", "aPT", "dPT")
  atac_clusters <- c("pt_C1", "pt_C2", "pt_C3", "pt_C4", "pt_C5", "pt_C6")
  k <- 100
  width_cm <- 6
  height_cm <- 4.4
  plot_out <- "plots/figures/SupplementaryFigure25/SuppFig25e_atac_knn.pdf"
  display_labels <- c(dPT = "aPT2")
}

# Supplementary Fig 25e (formerly RebuttalATACPT e), drawn from suppfig25e_atac_knn_data.R: composition of the k nearest snATAC-seq neighbours (searched among all ATAC nuclei in the
# 30-dimensional GLUE space) of the selected snRNA-seq level-2 labels. For RNA label r and ATAC cluster c:
#   fraction(r, c) = neighbor_count(r, c) / (k * n_rna_cells(r))
# Other = all clusters not in atac_clusters, so each row sums to 1 without renormalising.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
})

# Neighbour fractions, RNA labels as drawn (suppfig25e_atac_knn_data.R)
fractions <- read_csv(csv_in, show_col_types = FALSE)
rna_labels <- ifelse(rna_labels %in% names(display_labels), unname(display_labels[rna_labels]), rna_labels)

mat <- fractions %>%
  select(rna_level2, atac_cluster, neighbor_fraction) %>%
  pivot_wider(names_from = atac_cluster, values_from = neighbor_fraction)
mat <- mat[match(rna_labels, mat$rna_level2), ]
mat <- as.matrix(data.frame(mat[c(atac_clusters, "Other")], row.names = rna_labels, check.names = FALSE))

fs <- gpar(fontsize = 7, fontfamily = "Arial")
cell_mm <- 4.5
ht <- Heatmap(mat,
              name = "Neighbour fraction",
              col = colorRamp2(c(0, 1), c("white", "#B2182B")),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_title = "RNA label",
              row_title_gp = fs,
              row_names_gp = fs,
              column_names_gp = fs,
              column_title = sprintf("ATAC neighbours (k=%d)", k),
              column_title_side = "bottom",
              column_title_gp = fs,
              rect_gp = gpar(col = "white", lwd = 0.5),
              width = unit(cell_mm * ncol(mat), "mm"),
              height = unit(cell_mm * nrow(mat), "mm"),
              heatmap_legend_param = list(title_gp = fs, labels_gp = fs, direction = "horizontal",
                                          legend_width = unit(2.5, "cm"), title_position = "topcenter",
                                          at = c(0, 0.5, 1)))

cairo_pdf(plot_out, width = width_cm / 2.54, height = height_cm / 2.54, family = "Arial")
# Top padding: the row title can be taller than a heatmap with few rows
draw(ht, heatmap_legend_side = "bottom", padding = unit(c(1, 1, 3, 1), "mm"))
invisible(dev.off())
