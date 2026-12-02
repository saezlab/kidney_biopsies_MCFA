# Extended Data Fig 1e: top marker motifs per snATAC-seq level-1 cell type (adapted from
# ArchR::plotEnrichHeatmap). Two modes: the data rule (motif enrichment object in, no pdf) selects the
# motifs and writes the plotted matrix as long csv; the plot rule draws the heatmap from that csv.
# Per cell type, motifs with BH-adjusted -log10 P (mlog10Padj) > cutoff are ranked by the pi-score
# log2(fold enrichment) x -log10(P-adj) (Xiao et al. 2014) and the top n kept; a motif selected for several
# cell types is kept only where its pi-score is highest. Rows show mlog10Padj scaled to the row maximum
# (0-100), labelled "motif (row maximum)".
if (exists("snakemake")) {
  enrich_motifs_rds <- snakemake@input[["rds"]]
  csv_in <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
  n <- snakemake@params[["top_n"]]
  cutOff <- snakemake@params[["cutoff"]]
  plot_width_cm <- snakemake@params[["plot_width_cm"]]
  row_height_mm <- snakemake@params[["row_height_mm"]]
  fontsize <- snakemake@params[["fontsize"]]
  level1_order <- unlist(snakemake@params[["level1_order"]])
} else {
  enrich_motifs_rds <- "results/ATAC/enrich_motifs.rds"
  csv_in <- NULL
  csv_path <- NULL
  pdf_path <- "plots/figures/Figure1Ext/ext1d_marker_motifs.pdf"
  png_path <- "plots/figures/Figure1Ext/ext1d_marker_motifs.png"
  n <- 5
  cutOff <- 20
  plot_width_cm <- 17
  row_height_mm <- 4
  fontsize <- 7
  level1_order <- c("PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "POD", "PEC", "Stromal", "Immune")
}

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

if (is.null(csv_in)) {
  seEnrich <- readRDS(enrich_motifs_rds)

  # ArchR (1.0.3 and current master, .computeEnrichment) computes
  # mlog10Padj = mlog10p - log10(ncol(pOut)), i.e. it multiplies P by the number of
  # columns of its result table (9), not by the number of motifs tested. Replace it with
  # Benjamini-Hochberg-adjusted -log10 P computed from ArchR's unadjusted -log10 P,
  # across all motifs within each cell type (as for the PT/aPT DA motif enrichment).
  # Computed in log space because -log10 P reaches > 1000 (10^-P underflows to 0).
  bh_mlog10 <- function(mlog10p) {
    n <- length(mlog10p)
    o <- order(mlog10p, decreasing = TRUE)
    scaled <- mlog10p[o] - log10(n / seq_len(n))
    out <- numeric(n)
    out[o] <- rev(cummax(rev(scaled)))
    pmax(out, 0)
  }
  mlog10p_mat <- as.matrix(SummarizedExperiment::assays(seEnrich)[["mlog10p"]])
  mlog10padj <- apply(mlog10p_mat, 2, bh_mlog10)
  dimnames(mlog10padj) <- dimnames(mlog10p_mat)
  archr_mlog10padj <- as.matrix(SummarizedExperiment::assays(seEnrich)[["mlog10Padj"]])
  archr_shift <- unique(round((mlog10p_mat - archr_mlog10padj)[archr_mlog10padj > 0], 4))
  cat("ArchR mlog10Padj = mlog10p - ", paste(archr_shift, collapse = ", "),
      " (log10 9 = ", round(log10(9), 4), "); replaced by BH over ", nrow(mlog10p_mat),
      " motifs per cell type\n", sep = "")

  pi_score <- log2(SummarizedExperiment::assays(seEnrich)[["Enrichment"]]) * mlog10padj
  ordered_columns <- c(intersect(level1_order, colnames(pi_score)), setdiff(colnames(pi_score), level1_order))
  pi_score <- pi_score[, ordered_columns, drop = FALSE]
  mlog10padj <- mlog10padj[, ordered_columns, drop = FALSE]

  marker_motif_table <- do.call(
    rbind,
    lapply(seq_len(ncol(pi_score)), function(x) {
      pass_idx <- which(mlog10padj[, x] > cutOff)
      idx <- head(pass_idx[order(pi_score[pass_idx, x], decreasing = TRUE)], n)
      data.frame(
        motif = rownames(pi_score)[idx],
        level1 = colnames(pi_score)[x],
        score = pi_score[idx, x],
        stringsAsFactors = FALSE
      )
    })
  )

  # A motif selected for several groups is kept only in the group where its selection
  # score is highest (as for the RNA marker dot plot, which keeps the highest log2FC).
  # Groups are not refilled. Table order stays: groups in plot order, score descending.
  n_before <- nrow(marker_motif_table)
  best_row <- order(marker_motif_table$motif, -marker_motif_table$score)
  best_row <- best_row[!duplicated(marker_motif_table$motif[best_row])]
  dropped <- marker_motif_table[setdiff(seq_len(n_before), best_row), , drop = FALSE]
  marker_motif_table <- marker_motif_table[sort(best_row), , drop = FALSE]
  cat("Selected motif rows: ", n_before, "; duplicates removed: ", nrow(dropped), "\n", sep = "")
  for (i in seq_len(nrow(dropped))) {
    kept_in <- marker_motif_table$level1[marker_motif_table$motif == dropped$motif[i]]
    cat("  ", dropped$motif[i], ": removed from ", dropped$level1[i], ", kept in ", kept_in, "\n", sep = "")
  }
  cat("Selected motifs per group (after removing duplicates):\n")
  for (g in unique(marker_motif_table$level1)) {
    cat("  ", g, ": ", paste(marker_motif_table$motif[marker_motif_table$level1 == g], collapse = ", "), "\n", sep = "")
  }

  # Rows in table order, scaled to the row maximum (0-100) and labelled with it
  values <- as.matrix(mlog10padj[marker_motif_table$motif, , drop = FALSE])
  row_max <- matrixStats::rowMaxs(values)
  mat2 <- values / row_max * 100
  rownames(mat2) <- paste0(rownames(values), " (", round(row_max), ")")
  marker_motif_table$motif_label <- rownames(mat2)

  # Plotted matrix (rows in plot order, columns = level1 groups) with the selection behind it
  long <- do.call(rbind, lapply(seq_len(ncol(mat2)), function(j) data.frame(
    motif = marker_motif_table$motif,
    motif_label = rownames(mat2),
    row_order = seq_len(nrow(mat2)),
    level1 = colnames(mat2)[j],
    col_order = j,
    plotted_value = unname(mat2[, j]),
    value_assay = "mlog10Padj",
    value = unname(values[, j]),
    selected_for = marker_motif_table$level1,
    selection_assay = "PiScore",
    selection_score = marker_motif_table$score,
    stringsAsFactors = FALSE
  )))
  long <- long[order(long$row_order, long$col_order), ]
  readr::write_csv(long, csv_path)
  quit(save = "no")
}

if (fontsize < 5 || fontsize > 7) {
  stop("fontsize must be between 5 and 7 pt (figure rules); got ", fontsize, call. = FALSE)
}

# Plotted matrix as written above (rows in table order)
long <- read.csv(csv_in, check.names = FALSE, stringsAsFactors = FALSE)
rows_tbl <- unique(long[, c("row_order", "motif_label")])
cols_tbl <- unique(long[, c("col_order", "level1")])
rows_tbl <- rows_tbl[order(rows_tbl$row_order), ]
cols_tbl <- cols_tbl[order(cols_tbl$col_order), ]
mat <- matrix(NA_real_, nrow(rows_tbl), nrow(cols_tbl),
              dimnames = list(rows_tbl$motif_label, cols_tbl$level1))
mat[cbind(match(long$motif_label, rownames(mat)), match(long$level1, colnames(mat)))] <- long$plotted_value

# ArchR "comet" palette
pal <- colorRampPalette(c("#E6E7E8", "#3A97FF", "#8816A7", "black"))(100)
name <- "Norm. Enrichment -log10(P-adj) [0-Max]"
limits <- c(0, max(mat))
mat <- (mat - min(limits)) / (max(limits) - min(limits))
breaks <- seq(0, 1, length.out = length(pal))

font_gp <- gpar(fontsize = fontsize, fontfamily = "Arial")
plot_mat <- t(as.matrix(mat))
row_labels <- rownames(plot_mat)
col_labels <- colnames(plot_mat)

# Fixed geometry (cm): heatmap body fills the page width left of the row names;
# rows have a fixed height; column names are rotated 90 degrees.
pad_cm <- 0.1
# Measure label widths with the same device and font as the final PDF.
grDevices::cairo_pdf(tempfile(fileext = ".pdf"), family = "Arial")
row_names_width_cm <- grid::convertWidth(
  ComplexHeatmap::max_text_width(row_labels, gp = font_gp), "cm", valueOnly = TRUE
)
col_names_height_cm <- grid::convertWidth(
  ComplexHeatmap::max_text_width(col_labels, gp = font_gp), "cm", valueOnly = TRUE
)
legend_param <- list(
  at = c(0, 1),
  labels = c(round(min(limits), 2), round(max(limits), 2)),
  color_bar = "continuous",
  direction = "horizontal",
  title_position = "leftcenter",
  legend_width = unit(3, "cm"),
  grid_height = unit(2.5, "mm"),
  title_gp = font_gp,
  labels_gp = font_gp
)
# Same legend as drawn below the heatmap, built only to measure its height.
legend_for_size <- do.call(
  ComplexHeatmap::Legend,
  c(list(col_fun = circlize::colorRamp2(breaks, pal), title = name),
    legend_param[setdiff(names(legend_param), "color_bar")])
)
legend_height_cm <- grid::convertHeight(
  grid::grobHeight(legend_for_size@grob), "cm", valueOnly = TRUE
)
grDevices::dev.off()
body_width_cm <- plot_width_cm - row_names_width_cm - 3 * pad_cm
body_height_cm <- nrow(plot_mat) * row_height_mm / 10

ht1 <- ComplexHeatmap::Heatmap(
  matrix = plot_mat,
  name = name,
  col = circlize::colorRamp2(breaks, pal),
  heatmap_legend_param = legend_param,
  rect_gp = gpar(col = TRUE),
  width = unit(body_width_cm, "cm"),
  height = unit(body_height_cm, "cm"),
  show_column_names = TRUE,
  cluster_columns = FALSE,
  show_column_dend = FALSE,
  clustering_method_columns = "ward.D2",
  column_names_gp = font_gp,
  column_names_rot = 90,
  column_names_max_height = unit(col_names_height_cm + 0.1, "cm"),
  show_row_names = TRUE,
  row_names_gp = font_gp,
  row_names_max_width = unit(row_names_width_cm + 0.1, "cm"),
  cluster_rows = FALSE,
  show_row_dend = TRUE,
  clustering_method_rows = "ward.D2",
  use_raster = TRUE,
  split = NULL
)

# Page height = body + column names + legend, plus ComplexHeatmap's own gaps
# (column-name padding, heatmap-to-legend padding) and the outer padding.
# The default heatmap-to-legend padding (2 mm) lets the longest rotated label touch the legend.
legend_padding <- unit(4, "mm")
gap_cm <- grid::convertHeight(
  ComplexHeatmap::ht_opt("DIMNAME_PADDING") + legend_padding,
  "cm", valueOnly = TRUE
)
plot_height_cm <- body_height_cm + col_names_height_cm + legend_height_cm + gap_cm + 2 * pad_cm
cat("legend height (cm): ", round(legend_height_cm, 2), "; gaps (cm): ", round(gap_cm, 2), "\n", sep = "")
cat("plot size (cm): ", plot_width_cm, " x ", round(plot_height_cm, 2), "\n", sep = "")

draw_ht <- function() {
  old_padding <- ComplexHeatmap::ht_opt("HEATMAP_LEGEND_PADDING")
  ComplexHeatmap::ht_opt(HEATMAP_LEGEND_PADDING = legend_padding)
  on.exit(ComplexHeatmap::ht_opt(HEATMAP_LEGEND_PADDING = old_padding), add = TRUE)
  ht_drawn <- ComplexHeatmap::draw(
    ht1,
    heatmap_legend_side = "bottom",
    padding = unit(rep(pad_cm, 4), "cm")
  )
  ComplexHeatmap::decorate_heatmap_body(name, {
    body_w <- grid::convertWidth(unit(1, "npc"), "cm", valueOnly = TRUE)
    body_h <- grid::convertHeight(unit(1, "npc"), "cm", valueOnly = TRUE)
    cat(sprintf(
      "heatmap body (cm): %.2f x %.2f; per row %.2f mm, per column %.2f mm\n",
      body_w, body_h, 10 * body_h / nrow(plot_mat), 10 * body_w / ncol(plot_mat)
    ))
  })
  invisible(ht_drawn)
}

if (!exists("snakemake")) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
}

grDevices::cairo_pdf(
  pdf_path,
  width = plot_width_cm / 2.54,
  height = plot_height_cm / 2.54,
  family = "Arial"
)
draw_ht()
grDevices::dev.off()

grDevices::png(
  png_path,
  width = plot_width_cm,
  height = plot_height_cm,
  units = "cm",
  res = 300,
  type = "cairo",
  family = "Arial"
)
draw_ht()
grDevices::dev.off()
