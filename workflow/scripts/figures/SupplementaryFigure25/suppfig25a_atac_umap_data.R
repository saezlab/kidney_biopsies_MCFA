# Source data for Supplementary Fig 25a: all snATAC-seq nuclei in the snATAC-seq UMAP (the embedding of Figure 1), with
# their cluster and the label drawn (PT cluster or "Other nuclei").
if (exists("snakemake")) {
  coords_csv <- snakemake@input[["coords"]]
  annotations_csv <- snakemake@input[["annotations"]]
  embedding_name <- snakemake@params[["embedding"]]
  atac_colours <- unlist(snakemake@params[["atac_colours"]])
  csv_out <- snakemake@output[["csv"]]
} else {
  coords_csv <- "results/ATAC/archr/coordinates.csv"
  annotations_csv <- "results/glue/all/coembedding_annotations.csv"
  embedding_name <- "HarmonyLeidenUMAP"
  atac_colours <- c(pt_C1 = "#E69F00", pt_C2 = "#CC79A7", pt_C3 = "#0072B2", pt_C4 = "#56B4E9",
                    pt_C5 = "#666666", pt_C6 = "#D55E00")
  csv_out <- "results/figures/SupplementaryFigure25/SuppFig25a_atac_umap.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
other_label <- "Other nuclei"

coords <- read_csv(coords_csv, show_col_types = FALSE) %>% filter(embedding == embedding_name)
annotations <- read_csv(annotations_csv, col_types = cols(.default = "c")) %>%
  filter(modality == "ATAC") %>%
  select(cell = cellid, atac_cluster)

d <- annotations %>% inner_join(coords, by = "cell")
message("Annotated ATAC nuclei: ", nrow(annotations), "; matched to the embedding: ", nrow(d), "; unmatched: ",
        nrow(annotations) - nrow(d), "; embedding nuclei not used: ", nrow(coords) - nrow(d))

d <- d %>% mutate(label = if_else(atac_cluster %in% names(atac_colours), atac_cluster, other_label))
message("Nuclei: ", paste(names(table(d$label)), table(d$label), collapse = ", "))

write_csv(d %>% transmute(cell, UMAP1 = X, UMAP2 = Y, atac_cluster, label), csv_out)
