# Source data for Fig 1g: snATAC-seq UMAP coordinates with ATAC cluster and shared level1 label
# per nucleus.
if (exists("snakemake")) {
  coords_csv <- snakemake@input[["coords"]]
  annotations_csv <- snakemake@input[["annotations"]]
  level1_csv <- snakemake@input[["annotation_csv"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  coords_csv <- "results/ATAC/archr/coordinates.csv"
  annotations_csv <- "data/ATAC/cell_clusters.csv"
  level1_csv <- "config/ATAC_level1_annotations.csv"
  csv_path <- "results/figures/Figure1/Fig1g_atac_umap.csv"
}

suppressPackageStartupMessages({
  library(dplyr)
})

coords <- read.csv(coords_csv)
annotations <- read.csv(annotations_csv, row.names = 1)
level1 <- read.csv(level1_csv)

plot_df <- coords %>%
  dplyr::select(cell, umap_1 = X, umap_2 = Y) %>%
  dplyr::inner_join(
    annotations %>% tibble::rownames_to_column("cell") %>% dplyr::select(cell, cluster),
    by = "cell"
  ) %>%
  dplyr::inner_join(level1, by = "cluster")

message("ATAC nuclei: ", nrow(plot_df), " of ", nrow(coords), " with coordinates (clusters from ",
        basename(level1_csv), ")")
print(dplyr::count(plot_df, level1))

readr::write_csv(plot_df, csv_path)
