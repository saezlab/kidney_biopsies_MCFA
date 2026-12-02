# Source data for Extended Data Fig 1i: GLUE co-embedding UMAP (variant "all") of snRNA-seq and
# snATAC-seq nuclei with their level-1 labels (RNA from the Seurat annotation, ATAC via the ATAC cluster
# -> level-1 table).
if (exists("snakemake")) {
  coords_csv <- snakemake@input[["coords"]]
  annotations_csv <- snakemake@input[["annotations"]]
  rna_annotations_csv <- snakemake@input[["rna_annotations"]]
  atac_level1_csv <- snakemake@input[["atac_level1_annotations"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  coords_csv <- "results/glue/all/coembedding_umap.csv"
  annotations_csv <- "results/glue/all/coembedding_annotations.csv"
  rna_annotations_csv <- "results/seurat/subset_high_quality/metadata_annotations.csv"
  atac_level1_csv <- "config/ATAC_level1_annotations.csv"
  csv_out <- "results/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.csv"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

coords <- read_csv(coords_csv, show_col_types = FALSE)
annotations <- read_csv(annotations_csv, show_col_types = FALSE)
atac_level1 <- read_csv(atac_level1_csv, show_col_types = FALSE)
rna_level1 <- read_csv(rna_annotations_csv, col_select = c(cellid, level1), show_col_types = FALSE)

d <- coords %>% inner_join(annotations %>% select(coembedding_id, atac_cluster), by = "coembedding_id")
message("Coordinates: ", nrow(coords), "; matched to annotations: ", nrow(d), "; unmatched: ", nrow(coords) - nrow(d))

rna <- d %>% filter(modality == "RNA") %>% left_join(rna_level1, by = "cellid") %>%
  transmute(UMAP1, UMAP2, label = level1)
atac <- d %>% filter(modality == "ATAC") %>% left_join(atac_level1, by = c("atac_cluster" = "cluster")) %>%
  transmute(UMAP1, UMAP2, cluster = atac_cluster, label = level1)
message("RNA nuclei: ", nrow(rna), "; matched to level 1: ", sum(!is.na(rna$label)), "; unmatched: ", sum(is.na(rna$label)))
message("ATAC nuclei: ", nrow(atac), "; matched to level 1: ", sum(!is.na(atac$label)), "; unmatched: ", sum(is.na(atac$label)))
# Same columns for both modalities (cluster = ATAC cluster, empty for RNA), RNA first as plotted
out <- bind_rows(
  d %>% filter(modality == "RNA") %>% transmute(modality, coembedding_id, cellid, UMAP1, UMAP2) %>%
    left_join(rna_level1, by = "cellid") %>% transmute(modality, cellid, UMAP1, UMAP2, cluster = NA_character_, label = level1),
  d %>% filter(modality == "ATAC") %>% left_join(atac_level1, by = c("atac_cluster" = "cluster")) %>%
    transmute(modality, cellid, UMAP1, UMAP2, cluster = atac_cluster, label = level1)
)
write_csv(out, csv_out)
