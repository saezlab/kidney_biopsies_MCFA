# Source data for Supplementary Fig 25e: fraction of snATAC-seq PT clusters (Other = all other clusters) among the
# k = 100 nearest snATAC-seq neighbours in GLUE space of the snRNA-seq PT states (dPT named aPT2):
#   fraction(r, c) = neighbor_count(r, c) / (k * n_rna_cells(r)).
if (exists("snakemake")) {
  knn_csv <- snakemake@input[["knn"]]
  rna_labels <- unlist(snakemake@params[["rna_labels"]])
  atac_clusters <- unlist(snakemake@params[["atac_clusters"]])
  k <- snakemake@params[["k"]]
  csv_out <- snakemake@output[["csv"]]
  display_labels <- unlist(snakemake@params[["display_labels"]])
} else {
  knn_csv <- "results/glue/all/rna_level2_atac_cluster_knn_composition.csv"
  rna_labels <- c("PT", "aPT", "dPT")
  atac_clusters <- c("pt_C1", "pt_C2", "pt_C3", "pt_C4", "pt_C5", "pt_C6")
  k <- 100
  csv_out <- "results/figures/SupplementaryFigure25/SuppFig25e_atac_knn.csv"
  display_labels <- c(dPT = "aPT2")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

knn <- read_csv(knn_csv, show_col_types = FALSE) %>% filter(k == !!k)

fractions <- knn %>%
  filter(rna_level2 %in% rna_labels) %>%
  mutate(atac_cluster = if_else(atac_cluster %in% atac_clusters, atac_cluster, "Other")) %>%
  group_by(rna_level2, n_rna_cells, atac_cluster) %>%
  summarise(neighbor_count = sum(neighbor_count), .groups = "drop") %>%
  mutate(k = k, neighbor_fraction = neighbor_count / (k * n_rna_cells)) %>%
  select(k, rna_level2, n_rna_cells, atac_cluster, neighbor_count, neighbor_fraction) %>%
  arrange(match(rna_level2, rna_labels), factor(atac_cluster, levels = c(atac_clusters, "Other")))
shown <- function(x) ifelse(x %in% names(display_labels), unname(display_labels[x]), x)
write_csv(fractions %>% mutate(rna_level2 = shown(rna_level2)), csv_out)

