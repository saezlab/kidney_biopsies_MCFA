# Motif enrichment in PT (pt_C3) versus aPT (pt_C6) differentially accessible peaks
# (pseudobulk limma-voom DA). Each enrichment object (pt_apt_da_motif_enrichment.R) tests one DA peak
# set against all tested peaks as background. The data rule selects the top_n most enriched motifs
# within each direction among those significant in that direction and writes them as csv; the plot
# rule draws the heatmap from that csv, with the colour legend in its own PDF. Rows: motifs more
# enriched in PT-open peaks on top, then those more enriched in aPT-open peaks, each by decreasing
# enrichment in that direction. Motifs in bold_motifs are labelled in bold.
suppressPackageStartupMessages({
  library(magrittr)
  library(ComplexHeatmap)
  library(circlize)
  library(viridis)
  library(SummarizedExperiment)
})

if (exists("snakemake")) {
  apt_rds <- unlist(snakemake@input[["apt_rds"]])
  pt_rds <- unlist(snakemake@input[["pt_rds"]])
  csv_in <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
  csv_path <- snakemake@output[["csv"]]
  legend_path <- snakemake@output[["legend"]]
  row_fontsize <- snakemake@params[["row_fontsize"]]
  # cm for titles, rotated column names and padding around the heatmap rows
  frame_cm <- snakemake@params[["frame_cm"]]
  top_n <- as.integer(snakemake@params[["top_n"]])
  legend_title <- snakemake@params[["legend_title"]]
  min_peaks <- snakemake@params[["min_peaks"]]
  row_mm <- snakemake@params[["row_mm"]]
  col_mm <- snakemake@params[["col_mm"]]
  legend_cm <- snakemake@params[["legend_cm"]]
  width <- snakemake@params[["width"]]
  title <- snakemake@params[["title"]]
  palette <- snakemake@params[["palette"]]
  bold_motifs <- unlist(snakemake@params[["bold_motifs"]])
} else {
  apt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_aPT_open_motif_enrichment.rds"
  pt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_PT_open_motif_enrichment.rds"
  csv_in <- NULL
  plot_path <- NULL
  csv_path <- "results/figures/Figure2/Fig2f_da_motifs.csv"
  legend_path <- NULL
  row_fontsize <- 7
  frame_cm <- 1.9
  top_n <- 15
  legend_title <- "Enrichment\nvs tested peaks"
  min_peaks <- 0
  row_mm <- 3.1
  col_mm <- 5
  legend_cm <- 1.6
  width <- 2.8
  title <- "All DA\npeaks"
  palette <- "cividis"
  bold_motifs <- NULL
}
read_enrichment <- function(path, direction) {
  se <- readRDS(path)
  data.frame(
    motif_id = rownames(se),
    motif = sub("_[0-9]+$", "", rownames(se)),
    direction = direction,
    mlog10Padj = assay(se, "mlog10Padj")[, 1],
    enrichment = assay(se, "Enrichment")[, 1],
    peaks_with_motif = assay(se, "CompareFrequency")[, 1],
    n_peaks = assay(se, "nCompare")[, 1]
  )
}

if (is.null(csv_in)) {
  # Top motifs within each direction among those significant in that direction. Peak sets smaller than
  # min_peaks are not tested: drawn grey and labelled, never selected.
  df <- rbind(
    read_enrichment(pt_rds, "PT-open"),
    read_enrichment(apt_rds, "aPT-open")
  ) %>%
    dplyr::mutate(tested = n_peaks >= min_peaks,
                  significant = tested & mlog10Padj > -log10(0.05),
                  enrichment = ifelse(tested, enrichment, NA))
  selected <- df %>%
    dplyr::filter(significant) %>%
    dplyr::group_by(direction) %>%
    dplyr::slice_max(enrichment, n = top_n, with_ties = FALSE) %>%
    dplyr::pull(motif_id) %>%
    unique()
  plot_df <- df %>%
    dplyr::filter(motif_id %in% selected) %>%
    dplyr::mutate(direction = factor(direction, levels = c("PT-open", "aPT-open")))
  write.csv(plot_df, csv_path, row.names = FALSE)
  quit(save = "no")
}

# Selected motifs as written above
plot_df <- read.csv(csv_in) %>%
  dplyr::mutate(direction = factor(direction, levels = c("PT-open", "aPT-open")))

to_matrix <- function(plot_df, value) {
  plot_df %>%
    dplyr::select(motif, direction, value = dplyr::all_of(value)) %>%
    tidyr::pivot_wider(names_from = direction, values_from = value) %>%
    tibble::column_to_rownames("motif") %>%
    as.matrix() %>%
    .[, c("PT-open", "aPT-open")]
}
mat <- to_matrix(plot_df, "enrichment")
col_fun <- colorRamp2(seq(0, max(mat, na.rm = TRUE), length.out = 100), viridis(100, option = palette))

# Untested directions (NA) never claim a motif
pt_first <- ifelse(is.na(mat[, "aPT-open"]), TRUE,
                   ifelse(is.na(mat[, "PT-open"]), FALSE, mat[, "PT-open"] >= mat[, "aPT-open"]))
group <- factor(ifelse(pt_first, "PT-open", "aPT-open"), levels = c("PT-open", "aPT-open"))
key <- ifelse(pt_first, mat[, "PT-open"], mat[, "aPT-open"])
ord <- order(group, -key)
mat <- mat[ord, , drop = FALSE]
group <- group[ord]
significant <- to_matrix(plot_df, "significant")[rownames(mat), , drop = FALSE]
n_peaks <- plot_df %>% dplyr::distinct(direction, n_peaks, tested)
untested <- n_peaks %>% dplyr::filter(!tested)
for (i in seq_len(nrow(untested))) {
  colnames(mat)[colnames(mat) == untested$direction[i]] <-
    sprintf("%s\n(n = %d, not tested)", untested$direction[i], untested$n_peaks[i])
}
message(title, ": DA peaks: ", paste0(n_peaks$direction, " n = ", n_peaks$n_peaks, collapse = "; "))
ht <- Heatmap(
  mat,
  name = "motifs_1",
  col = col_fun,
  na_col = "grey90",
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (isTRUE(significant[i, j])) {
      # Black on light cells, white on dark ones
      luminance <- sum(c(0.299, 0.587, 0.114) * col2rgb(fill)[, 1]) / 255
      grid.text("*", x, y - unit(0.6, "mm"), gp = gpar(col = if (luminance > 0.5) "black" else "white", fontsize = 7))
    }
  },
  width = unit(ncol(mat) * col_mm, "mm"),
  height = unit(row_mm * nrow(mat), "mm"),
  cluster_rows = FALSE,
  row_split = group,
  row_title = NULL,
  row_gap = unit(1, "mm"),
  cluster_columns = FALSE,
  column_title = title,
  column_title_gp = gpar(fontsize = 7),
  column_names_rot = 45,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = row_fontsize, fontface = ifelse(rownames(mat) %in% bold_motifs, "bold", "plain")),
  column_names_gp = gpar(fontsize = 7),
  show_heatmap_legend = FALSE
)

legend <- packLegend(
  Legend(col_fun = col_fun, title = legend_title, direction = "horizontal", legend_width = unit(legend_cm, "cm"),
         title_gp = gpar(fontsize = 7), labels_gp = gpar(fontsize = 7)),
  direction = "vertical"
)

# Height: the rows (row_mm each) plus frame_cm for the title, rotated column names and padding.
# The legend height is measured on the default device and its width on the panel's cairo device.
legend_height <- convertHeight(grobHeight(legend@grob), "cm", valueOnly = TRUE) + 0.3
height <- row_mm / 10 * nrow(mat) + frame_cm
message(sprintf("Panel: %.1f x %.1f cm", width, height))
cairo_pdf(plot_path, width = width / 2.54, height = height / 2.54, family = "Arial")
draw(ht, newpage = FALSE, padding = unit(c(1, 1, 1, 1), "mm"))
legend_half <- max(convertWidth(grobWidth(legend@grob), "in", valueOnly = TRUE), legend_cm / 2.54) / 2 + 0.04
invisible(dev.off())

# Legend on its own page, sized to fit
cairo_pdf(legend_path, width = 2 * legend_half, height = legend_height / 2.54, family = "Arial")
draw(legend, x = unit(0.5, "npc"), y = unit(1, "npc") - unit(1, "mm"), just = "top")
invisible(dev.off())
