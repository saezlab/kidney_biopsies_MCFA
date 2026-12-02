# SCT expression of the top level-2 marker genes (FindAllMarkers, highest avg_log2FC, adjusted P < 0.05) in the
# annotated nuclei of the high-quality subset, with their level-1/level-2 labels and the marker panel (genes
# grouped by level 1): everything Extended Data Fig 1d needs from the Seurat object.
if (exists("snakemake")) {
  rds_path <- snakemake@input[["rds"]]
  markers_csv <- snakemake@input[["markers_csv"]]
  annotation_csv <- snakemake@input[["annotation_csv"]]
  out_rds <- snakemake@output[["rds"]]
  cluster_column <- snakemake@params[["cluster_column"]]
  level1_column <- snakemake@params[["level1_column"]]
  level2_column <- snakemake@params[["level2_column"]]
  top_n <- as.integer(snakemake@params[["top_n"]])
} else {
  rds_path <- "results/seurat/subset_high_quality/sct_harmony.rds"
  markers_csv <- "results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
  annotation_csv <- "config/RNA_level1_annotations.csv"
  out_rds <- "results/seurat/subset_high_quality/level2_marker_expression.rds"
  cluster_column <- "SCT_snn_res.0.6"
  level1_column <- "level1"
  level2_column <- "level2"
  top_n <- 3L
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(Seurat)
  library(tibble)
})

level1_panel_order <- c("PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "POD", "PEC", "Stromal", "Immune")
level2_plot_order <- c(
  "PT", "aPT", "dPT", "TAL", "DCT", "CNT", "PC",
  "IC-A", "IC-B", "EC", "POD", "PEC", "MES", "VSM-P", "FIB", "Immune"
)

clean_label <- function(x) {
  x <- trimws(as.character(x))
  x <- dplyr::na_if(x, "")
  dplyr::na_if(x, "NA")
}

select_top_markers <- function(markers_tbl, top_n) {
  markers_sig <- markers_tbl %>%
    dplyr::filter(!is.na(.data$p_val_adj), .data$p_val_adj < 0.05)

  if (nrow(markers_sig) == 0L) {
    return(markers_sig[0, , drop = FALSE])
  }

  markers_sig %>%
    dplyr::arrange(.data$cluster, dplyr::desc(.data$avg_log2FC), .data$p_val_adj, .data$gene) %>%
    dplyr::group_by(.data$cluster) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(.data$cluster, .data$gene, .keep_all = TRUE) %>%
    dplyr::filter(!duplicated(.data$gene))
}

prepare_marker_panel <- function(marker_panel, feature_universe) {
  marker_panel_present <- lapply(marker_panel, function(features) {
    intersect(unique(as.character(features)), feature_universe)
  })
  marker_panel_present <- marker_panel_present[lengths(marker_panel_present) > 0L]
  marker_panel_present
}

build_marker_panel_from_markers <- function(marker_tbl, annotation_df, level1_levels, level2_levels) {
  marker_tbl <- marker_tbl %>%
    dplyr::left_join(
      annotation_df %>% dplyr::distinct(level2, level1),
      by = c("cluster" = "level2")
    ) %>%
    dplyr::filter(!is.na(level1)) %>%
    dplyr::mutate(
      level1 = factor(.data$level1, levels = level1_levels),
      cluster = factor(.data$cluster, levels = level2_levels)
    ) %>%
    dplyr::arrange(.data$level1, .data$cluster, dplyr::desc(.data$avg_log2FC), .data$p_val_adj, .data$gene)

  marker_split <- split(as.character(marker_tbl$gene), as.character(marker_tbl$level1))
  marker_split <- marker_split[level1_levels[level1_levels %in% names(marker_split)]]
  marker_split[lengths(marker_split) > 0L]
}

obj <- readRDS(rds_path)
markers_tbl <- readr::read_csv(markers_csv, show_col_types = FALSE)
annotation_df <- utils::read.csv(
  annotation_csv,
  fill = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

annotation_df <- annotation_df %>%
  dplyr::select(
    cluster = dplyr::all_of(cluster_column),
    level1 = dplyr::all_of(level1_column),
    level2 = dplyr::all_of(level2_column)
  ) %>%
  dplyr::mutate(
    cluster = clean_label(cluster),
    level1 = clean_label(level1),
    level2 = clean_label(level2)
  ) %>%
  dplyr::filter(!is.na(cluster), !is.na(level1), !is.na(level2)) %>%
  dplyr::distinct(cluster, .keep_all = TRUE)

observed_level1 <- unique(annotation_df$level1)
observed_level2 <- unique(annotation_df$level2)
level1_levels <- level1_panel_order[level1_panel_order %in% observed_level1]
level2_levels <- level2_plot_order[level2_plot_order %in% observed_level2]
level2_axis_levels <- rev(level2_levels)

cell_groups <- tibble::tibble(
  cell = colnames(obj),
  cluster = clean_label(obj[[cluster_column, drop = TRUE]])
) %>%
  dplyr::left_join(annotation_df, by = "cluster") %>%
  dplyr::filter(!is.na(level1), !is.na(level2))

obj <- obj[, cell_groups$cell]
level2_lookup <- stats::setNames(cell_groups$level2, cell_groups$cell)
level1_lookup <- stats::setNames(cell_groups$level1, cell_groups$cell)
obj[[level2_column]] <- factor(
  unname(level2_lookup[colnames(obj)]),
  levels = level2_axis_levels
)
obj[[level1_column]] <- factor(
  unname(level1_lookup[colnames(obj)]),
  levels = level1_levels
)

top_markers <- select_top_markers(markers_tbl, top_n = top_n)
marker_panel <- build_marker_panel_from_markers(top_markers, annotation_df, level1_levels, level2_levels)
marker_panel <- prepare_marker_panel(marker_panel, rownames(obj))

genes <- unlist(marker_panel, use.names = FALSE)
saveRDS(list(
  data = Seurat::GetAssayData(obj, assay = "SCT", layer = "data")[genes, , drop = FALSE],
  meta = obj@meta.data[, c(level1_column, level2_column), drop = FALSE],
  marker_panel = marker_panel
), out_rds)
message("Genes: ", length(genes), "; nuclei: ", ncol(obj))
