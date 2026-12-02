if (exists("snakemake")) {
  knn_csv <- snakemake@input[["knn"]]
  rna_annotations_csv <- snakemake@input[["rna_annotations"]]
  atac_level1_csv <- snakemake@input[["atac_level1_annotations"]]
  level1_order <- unlist(snakemake@params[["level1_order"]])
  k <- snakemake@params[["k"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  knn_csv <- "results/glue/all/atac_cluster_rna_level2_knn_enrichment.csv"
  rna_annotations_csv <- "results/seurat/subset_high_quality/metadata_annotations.csv"
  atac_level1_csv <- "config/ATAC_level1_annotations.csv"
  level1_order <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  k <- 100
  csv_out <- "results/figures/ExtendedDataFigure1/EDFig1j_glue_knn.csv"
}

# Source data for Extended Data Fig 1j (formerly RebuttalGlue b): composition of the k nearest snRNA-seq neighbours of snATAC-seq nuclei in the
# 30-dimensional GLUE space, at level 1 in both modalities. Pooled over nuclei, for ATAC level 1 a and
# RNA level 1 r:
#   fraction(a, r) = sum(neighbor_count, clusters in a, level-2 labels in r) / (k * sum(n_atac_cells, clusters in a))
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

knn <- read_csv(knn_csv, show_col_types = FALSE) %>% filter(k == !!k)
atac_level1 <- read_csv(atac_level1_csv, show_col_types = FALSE)
rna_level1 <- read_csv(rna_annotations_csv, col_select = c(level1, level2), show_col_types = FALSE) %>% distinct()

d <- knn %>%
  left_join(atac_level1 %>% rename(atac_level1 = level1), by = c("atac_cluster" = "cluster")) %>%
  left_join(rna_level1 %>% rename(rna_level1 = level1), by = c("rna_level2" = "level2"))
message("ATAC clusters: ", n_distinct(d$atac_cluster), "; RNA level-2 labels: ", n_distinct(d$rna_level2),
        "; all matched to level 1")

# n_atac_cells is repeated for every RNA label of a cluster, so it is taken once per cluster
nuclei <- d %>% distinct(atac_level1, atac_cluster, n_atac_cells)
nuclei <- nuclei %>% group_by(atac_level1) %>% summarise(n_atac_nuclei = sum(n_atac_cells), .groups = "drop")

fractions <- d %>%
  group_by(atac_level1, rna_level1) %>%
  summarise(neighbor_count = sum(neighbor_count), .groups = "drop") %>%
  complete(atac_level1, rna_level1, fill = list(neighbor_count = 0)) %>%
  left_join(nuclei, by = "atac_level1") %>%
  mutate(k = k, neighbor_fraction = neighbor_count / (k * n_atac_nuclei)) %>%
  select(k, atac_level1, n_atac_nuclei, rna_level1, neighbor_count, neighbor_fraction) %>%
  arrange(factor(atac_level1, levels = level1_order), factor(rna_level1, levels = level1_order))
write_csv(fractions, csv_out)
