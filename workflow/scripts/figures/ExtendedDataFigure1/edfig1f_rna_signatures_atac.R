# Extended Data Fig 1f: mean ULM score of RNA marker signatures (on ATAC gene scores) per ATAC level1
# cell type, z-scored within each row. The data rule averages the per-nucleus scores and writes the
# matrix as long csv; the plot rule draws the heatmap from that csv.
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

if (exists("snakemake")) {
  scores_path <- snakemake@input[["csv"]]
  source_in <- snakemake@input[["source"]]
  csv_path <- snakemake@output[["csv"]]
  level1_path <- snakemake@input[["annotation_csv"]]
  cells_path <- snakemake@input[["annotations"]]
  plot_path <- snakemake@output[["plot"]]
  level1_order <- unlist(snakemake@params[["level1_order"]])
  signature_order <- unlist(snakemake@params[["signature_order"]])
  signature_label <- snakemake@params[["signature_label"]]
} else {
  scores_path <- "results/ATAC/level1_marker_ulm_scores.csv"
  source_in <- NULL
  csv_path <- NULL
  level1_path <- "config/ATAC_level1_annotations.csv"
  cells_path <- "data/ATAC/cell_clusters.csv"
  plot_path <- "plots/figures/Figure1Ext/ext1e_level1_marker_heatmap.pdf"
  level1_order <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  signature_order <- level1_order
  signature_label <- "RNA marker enrichment (level1)"
}

if (is.null(source_in)) {
  level1 <- read.csv(level1_path)
  level1$level1 <- factor(level1$level1, levels = level1_order)
  scores <- read.csv(scores_path, row.names = 1, check.names = FALSE)
  cells <- read.csv(cells_path, row.names = 1)
  cell_level1 <- level1$level1[match(cells[rownames(scores), "cluster"], level1$cluster)]
  keep <- !is.na(cell_level1)
  message("Nuclei averaged: ", sum(keep), " of ", nrow(scores), " (clusters from ", basename(level1_path), ")")
  groups <- droplevels(cell_level1[keep])
  signatures <- intersect(signature_order, colnames(scores))
  mat <- rowsum(as.matrix(scores[keep, signatures]), groups) / as.vector(table(groups))
  mat <- mat[intersect(level1_order, rownames(mat)), , drop = FALSE]
  z <- t(scale(t(mat)))

  long <- data.frame(
    row = rep(rownames(z), times = ncol(z)),
    row_group = rep(rownames(z), times = ncol(z)),
    row_order = rep(seq_len(nrow(z)), times = ncol(z)),
    signature = rep(colnames(z), each = nrow(z)),
    col_order = rep(seq_len(ncol(z)), each = nrow(z)),
    mean_score = as.vector(mat),
    row_zscore = as.vector(z),
    stringsAsFactors = FALSE
  )
  long <- long[order(long$row_order, long$col_order), ]
  readr::write_csv(long, csv_path)
} else {
  long <- read.csv(source_in, check.names = FALSE, stringsAsFactors = FALSE)
  rows_tbl <- unique(long[, c("row_order", "row", "row_group")])
  cols_tbl <- unique(long[, c("col_order", "signature")])
  rows_tbl <- rows_tbl[order(rows_tbl$row_order), ]
  cols_tbl <- cols_tbl[order(cols_tbl$col_order), ]
  z <- matrix(NA_real_, nrow(rows_tbl), nrow(cols_tbl), dimnames = list(rows_tbl$row, cols_tbl$signature))
  z[cbind(match(long$row, rownames(z)), match(long$signature, colnames(z)))] <- long$row_zscore
}
if (is.null(plot_path)) quit(save = "no")

fs <- gpar(fontsize = 7, fontfamily = "Arial")
cell_mm <- 4.5
max_abs <- max(abs(z))
ht <- Heatmap(z,
              name = "Row z-score",
              col = colorRamp2(c(-max_abs, 0, max_abs), c("#2166AC", "white", "#B2182B")),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_title_rot = 0,
              row_title_gp = fs,
              row_names_gp = fs,
              column_names_gp = fs,
              column_title = signature_label,
              column_title_side = "bottom",
              column_title_gp = fs,
              rect_gp = gpar(col = "white", lwd = 0.5),
              width = unit(cell_mm * ncol(z), "mm"),
              height = unit(cell_mm * nrow(z), "mm"),
              heatmap_legend_param = list(title_gp = fs, labels_gp = fs, direction = "horizontal",
                                          legend_width = unit(2.5, "cm"), title_position = "topcenter",
                                          at = c(-max_abs, 0, max_abs),
                                          labels = sprintf("%.1f", c(-max_abs, 0, max_abs))))

cairo_pdf(plot_path, width = 8.3 / 2.54, height = 7.5 / 2.54, family = "Arial")
draw(ht, heatmap_legend_side = "bottom", row_title = "ATAC cell type (level1)", row_title_gp = fs)
invisible(dev.off())
