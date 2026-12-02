# Source data for Fig 1f: snRNA-seq UMAP coordinates with level1/level2 labels per nucleus,
# in plotted (drawing) order; level2 "dPT" is relabelled "aPT2" as in the manuscript.
if (exists("snakemake")) {
  umap_csv <- snakemake@input[["umap"]]
  metadata_csv <- snakemake@input[["metadata"]]
  annotation_csv <- snakemake@input[["annotation_csv"]]
  csv_path <- snakemake@output[["csv"]]
  cluster_column <- snakemake@params[["cluster_column"]]
} else {
  umap_csv <- "results/seurat/subset_high_quality/umap_embeddings.csv"
  metadata_csv <- "results/seurat/subset_high_quality/metadata.csv"
  annotation_csv <- "config/RNA_level1_annotations.csv"
  csv_path <- "results/figures/Figure1/Fig1f_rna_umap.csv"
  cluster_column <- "SCT_snn_res.0.6"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

clean_label <- function(x) {
  x <- trimws(as.character(x))
  x <- dplyr::na_if(x, "")
  dplyr::na_if(x, "NA")
}

umap_df <- readr::read_csv(umap_csv, show_col_types = FALSE)
metadata_df <- readr::read_csv(metadata_csv, show_col_types = FALSE)
annotation_df <- utils::read.csv(
  annotation_csv,
  fill = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

annotation_levels <- annotation_df %>%
  dplyr::select(
    cluster = dplyr::all_of(cluster_column),
    level1,
    level2
  ) %>%
  dplyr::mutate(
    cluster = clean_label(cluster),
    level1 = clean_label(level1),
    level2 = clean_label(level2)
  ) %>%
  dplyr::filter(!is.na(cluster), !is.na(level1), !is.na(level2)) %>%
  dplyr::distinct(cluster, .keep_all = TRUE)

plot_df <- umap_df %>%
  dplyr::inner_join(
    metadata_df %>%
      dplyr::select(cellid, cluster = dplyr::all_of(cluster_column)) %>%
      dplyr::mutate(cluster = clean_label(cluster)),
    by = "cellid"
  ) %>%
  dplyr::left_join(annotation_levels, by = "cluster") %>%
  dplyr::filter(!is.na(level1), !is.na(level2))

message("Nuclei: ", nrow(plot_df), " of ", nrow(umap_df), " with UMAP coordinates")

# Manuscript name of the level2 state
out <- plot_df %>%
  dplyr::mutate(level2 = dplyr::recode(level2, dPT = "aPT2")) %>%
  dplyr::select(cellid, umap_1, umap_2, level1, level2)
print(dplyr::count(out, level1, level2), n = Inf)
readr::write_csv(out, csv_path)
