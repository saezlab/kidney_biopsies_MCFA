# Source data for Extended Data Fig 1d: top 3 significant level2 marker genes (FindAllMarkers, highest
# avg_log2FC, adjusted P < 0.05) per level2 state, as Seurat DotPlot statistics on the SCT assay, from the
# marker expression extracted by seurat/level2_marker_expression.R. dPT is named aPT2.
if (exists("snakemake")) {
  rds_path <- snakemake@input[["rds"]]
  csv_path <- snakemake@output[["csv"]]
  level2_column <- snakemake@params[["level2_column"]]
} else {
  rds_path <- "results/seurat/subset_high_quality/level2_marker_expression.rds"
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1d_rna_level2_markers.csv"
  level2_column <- "level2"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(Seurat)
})

extract <- readRDS(rds_path)
obj <- Seurat::CreateSeuratObject(
  counts = SeuratObject::CreateAssay5Object(data = extract$data),
  assay = "SCT",
  meta.data = extract$meta
)

# Seurat::DotPlot; its data table is the source data:
# per marker gene (features.plot, grouped by level1 in feature.groups) and level2 group (id), the
# percentage of nuclei expressing it (pct.exp), the mean SCT expression (avg.exp) and that mean
# scaled across groups (avg.exp.scaled, the dot colour)
dotplot_data <- function(obj, marker_panel, group_col) {
  p_dot <- Seurat::DotPlot(
    object = obj,
    features = marker_panel,
    assay = "SCT",
    group.by = group_col,
    dot.min = 0,
    dot.scale = 5,
    scale = TRUE,
    col.min = -Inf,
    col.max = Inf,
    cols = c("lightgrey", "darkblue")
  )
  p_dot$data
}

data_plot <- dotplot_data(obj = obj, marker_panel = extract$marker_panel, group_col = level2_column)
# Plotted order of genes, level2 groups (y axis, bottom to top) and level1 facets
out <- data_plot %>%
  dplyr::transmute(
    gene = as.character(.data$features.plot),
    gene_order = as.integer(.data$features.plot),
    level1 = as.character(.data$feature.groups),
    level1_order = as.integer(.data$feature.groups),
    # Manuscript name of the level2 state dPT
    level2 = dplyr::recode(as.character(.data$id), dPT = "aPT2"),
    level2_axis_order = as.integer(.data$id),
    pct_expressed = .data$pct.exp,
    avg_expression = .data$avg.exp,
    avg_expression_scaled = .data$avg.exp.scaled
  ) %>%
  dplyr::arrange(.data$gene_order, .data$level2_axis_order)
message("Genes: ", dplyr::n_distinct(out$gene), "; level2 groups: ", dplyr::n_distinct(out$level2))
readr::write_csv(out, csv_path)
