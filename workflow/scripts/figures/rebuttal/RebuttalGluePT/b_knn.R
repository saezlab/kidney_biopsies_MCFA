if (exists("snakemake")) {
  knn_csv <- snakemake@input[["knn"]]
  # The data rule computes the fractions and writes them as csv; the plot rule draws from that csv
  source_in <- snakemake@input[["source"]]
  atac_labels <- unlist(snakemake@params[["atac_labels"]])
  rna_labels <- unlist(snakemake@params[["rna_labels"]])
  k <- snakemake@params[["k"]]
  width_cm <- snakemake@params[["width"]]
  height_cm <- snakemake@params[["height"]]
  # TRUE breaks the column title after "RNA neighbours", for narrow panels
  wrap_title <- isTRUE(snakemake@params[["wrap_title"]])
  plot_out <- snakemake@output[["plot"]]
  csv_out <- snakemake@output[["csv"]]
  display_labels <- unlist(snakemake@params[["display_labels"]])
} else {
  knn_csv <- "results/glue/no_control_AKI_no_pt_C5/atac_cluster_rna_level2_knn_enrichment.csv"
  source_in <- NULL
  atac_labels <- c(pt_C3 = "PT", pt_C6 = "aPT")
  rna_labels <- c("PT", "aPT")
  k <- 100
  width_cm <- 8.3
  height_cm <- 4
  wrap_title <- FALSE
  plot_out <- "plots/figures/RebuttalGluePT/no_control_AKI_no_pt_C5/b_knn.pdf"
  csv_out <- "results/glue/no_control_AKI_no_pt_C5/atac_pt_apt_knn_fraction.csv"
  display_labels <- NULL
}

# RebuttalGluePT b, RebuttalATACPT b: composition of the k nearest snRNA-seq neighbours (searched among all RNA
# nuclei in the 30-dimensional GLUE space) of the selected snATAC-seq clusters, named by atac_labels. For ATAC
# cluster c and RNA level-2 label r:
#   fraction(c, r) = neighbor_count(c, r) / (k * n_atac_cells(c))
# Other = all labels not in rna_labels, so each row sums to 1 without renormalising.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
})

if (is.null(source_in)) {
  knn <- read_csv(knn_csv, show_col_types = FALSE) %>% filter(k == !!k)
  message("ATAC clusters: ", paste(names(atac_labels), atac_labels, sep = " = ", collapse = ", "))

  fractions <- knn %>%
    filter(atac_cluster %in% names(atac_labels)) %>%
    mutate(atac_label = unname(atac_labels[atac_cluster]),
           rna_level2 = if_else(rna_level2 %in% rna_labels, rna_level2, "Other")) %>%
    group_by(atac_cluster, atac_label, n_atac_cells, rna_level2) %>%
    summarise(neighbor_count = sum(neighbor_count), .groups = "drop") %>%
    mutate(k = k, neighbor_fraction = neighbor_count / (k * n_atac_cells)) %>%
    select(k, atac_cluster, atac_label, n_atac_cells, rna_level2, neighbor_count, neighbor_fraction) %>%
    arrange(match(atac_cluster, names(atac_labels)), factor(rna_level2, levels = c(rna_labels, "Other")))
  # Written with the labels as drawn (display_labels, e.g. dPT -> aPT2)
  shown <- function(x) ifelse(x %in% names(display_labels), unname(display_labels[x]), x)
  write_csv(fractions %>% mutate(rna_level2 = shown(rna_level2)), csv_out)
} else {
  # Labels as drawn: map rna_labels the same way
  fractions <- read_csv(source_in, show_col_types = FALSE)
  rna_labels <- ifelse(rna_labels %in% names(display_labels), unname(display_labels[rna_labels]), rna_labels)
}
if (is.null(plot_out)) quit(save = "no")

mat <- fractions %>%
  select(atac_cluster, rna_level2, neighbor_fraction) %>%
  pivot_wider(names_from = rna_level2, values_from = neighbor_fraction)
mat <- mat[match(names(atac_labels), mat$atac_cluster), ]
mat <- as.matrix(data.frame(mat[c(rna_labels, "Other")], row.names = unname(atac_labels), check.names = FALSE))

fs <- gpar(fontsize = 7, fontfamily = "Arial")
cell_mm <- 4.5
ht <- Heatmap(mat,
              name = "Neighbour fraction",
              col = colorRamp2(c(0, 1), c("white", "#B2182B")),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_title = "ATAC cluster",
              row_title_gp = fs,
              row_names_gp = fs,
              column_names_gp = fs,
              column_title = sprintf("RNA neighbours%s(level2, k=%d)", if (wrap_title) "\n" else " ", k),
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
