if (exists("snakemake")) {
  scores_csv <- snakemake@input[["scores"]]
  # The data rule writes the csv (signatures as drawn, display_labels applied); the plot rule draws from it
  source_in <- snakemake@input[["source"]]
  annotations_csv <- snakemake@input[["annotations"]]
  atac_labels <- unlist(snakemake@params[["atac_labels"]])
  signatures_drawn <- unlist(snakemake@params[["signatures"]])
  cell_width_mm <- snakemake@params[["cell_width"]]
  width_cm <- snakemake@params[["width"]]
  height_cm <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
  csv_out <- snakemake@output[["csv"]]
  display_labels <- unlist(snakemake@params[["display_labels"]])
} else {
  scores_csv <- "results/ATAC/level2_marker_ulm_scores.csv"
  source_in <- NULL
  annotations_csv <- "results/glue/no_control_AKI_no_pt_C5/coembedding_annotations.csv"
  atac_labels <- c(pt_C3 = "PT", pt_C6 = "aPT")
  signatures_drawn <- c("PT", "aPT")
  cell_width_mm <- 4.5
  width_cm <- 8.3
  height_cm <- 4
  plot_out <- "plots/figures/RebuttalGluePT/no_control_AKI_no_pt_C5/c_marker_enrichment.pdf"
  csv_out <- "results/glue/no_control_AKI_no_pt_C5/atac_pt_apt_marker_enrichment.csv"
  display_labels <- NULL
}

# RebuttalGluePT c, RebuttalATACPT f: RNA level-2 marker signatures on the selected snATAC-seq clusters, named by
# atac_labels. Mean ULM score per cluster over the nuclei of the GLUE variant, then z-score within each cluster
# across all 16 signatures; only
# signatures_drawn are drawn. The colour scale is symmetric, set by the largest absolute value drawn.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
})

if (is.null(source_in)) {
  scores <- read_csv(scores_csv, show_col_types = FALSE)
  annotations <- read_csv(annotations_csv, col_types = cols(.default = "c"))
  signatures <- setdiff(names(scores), "cell")

  nuclei <- annotations %>%
    filter(modality == "ATAC", atac_cluster %in% names(atac_labels)) %>%
    select(cell = cellid, atac_cluster)
  d <- nuclei %>% inner_join(scores, by = "cell")
  message("ATAC nuclei selected: ", nrow(nuclei), "; matched to marker scores: ", nrow(d), "; unmatched: ", nrow(nuclei) - nrow(d),
          "; score rows not used: ", nrow(scores) - nrow(d))

  means <- d %>%
    group_by(atac_cluster) %>%
    summarise(n_nuclei = n(), across(all_of(signatures), mean), .groups = "drop")
  means <- means[match(names(atac_labels), means$atac_cluster), ]
  mean_mat <- as.matrix(data.frame(means[signatures], row.names = means$atac_cluster, check.names = FALSE))
  z_all <- t(scale(t(mean_mat)))

  enrichment <- as_tibble(mean_mat, rownames = "atac_cluster") %>%
    pivot_longer(-atac_cluster, names_to = "signature", values_to = "mean_score") %>%
    left_join(as_tibble(z_all, rownames = "atac_cluster") %>%
                pivot_longer(-atac_cluster, names_to = "signature", values_to = "z_score"),
              by = c("atac_cluster", "signature")) %>%
    left_join(means %>% select(atac_cluster, n_nuclei), by = "atac_cluster") %>%
    mutate(atac_label = unname(atac_labels[atac_cluster])) %>%
    select(atac_cluster, atac_label, n_nuclei, signature, mean_score, z_score)
  shown <- function(x) ifelse(x %in% names(display_labels), unname(display_labels[x]), x)
  write_csv(enrichment %>% mutate(signature = shown(signature)), csv_out)
} else {
  # Mean score and z-score per cluster and signature, signatures as drawn (written above)
  enrichment <- read_csv(source_in, show_col_types = FALSE)
  signatures <- unique(enrichment$signature)
  z_all <- matrix(NA_real_, length(atac_labels), length(signatures), dimnames = list(names(atac_labels), signatures))
  z_all[cbind(match(enrichment$atac_cluster, names(atac_labels)), match(enrichment$signature, signatures))] <- enrichment$z_score
  signatures_drawn <- ifelse(signatures_drawn %in% names(display_labels), unname(display_labels[signatures_drawn]),
                             signatures_drawn)
}
if (is.null(plot_out)) quit(save = "no")

z <- z_all[, signatures_drawn, drop = FALSE]
rownames(z) <- unname(atac_labels[rownames(z)])

fs <- gpar(fontsize = 7, fontfamily = "Arial")
cell_mm <- 4.5
max_abs <- max(abs(z))
# Empty strip above the column title, so that the heatmap lines up with the taller column names of b_knn.R
title_gap <- HeatmapAnnotation(spacer = anno_empty(border = FALSE, height = unit(3.5, "pt")), show_annotation_name = FALSE)
ht <- Heatmap(z,
              bottom_annotation = title_gap,
              name = "Row z-score",
              col = colorRamp2(c(-max_abs, 0, max_abs), c("#2166AC", "white", "#B2182B")),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_title = "ATAC cluster",
              row_title_gp = fs,
              row_names_gp = fs,
              column_names_gp = fs,
              column_title = "RNA marker enrichment (level2)",
              column_title_side = "bottom",
              column_title_gp = fs,
              rect_gp = gpar(col = "white", lwd = 0.5),
              width = unit(cell_width_mm * ncol(z), "mm"),
              height = unit(cell_mm * nrow(z), "mm"),
              heatmap_legend_param = list(title_gp = fs, labels_gp = fs, direction = "horizontal",
                                          legend_width = unit(2.5, "cm"), title_position = "topcenter",
                                          at = c(-max_abs, 0, max_abs),
                                          labels = sprintf("%.1f", c(-max_abs, 0, max_abs))))

cairo_pdf(plot_out, width = width_cm / 2.54, height = height_cm / 2.54, family = "Arial")
# Top padding: the row title can be taller than a heatmap with few rows
draw(ht, heatmap_legend_side = "bottom", padding = unit(c(1, 1, 3, 1), "mm"))
invisible(dev.off())
