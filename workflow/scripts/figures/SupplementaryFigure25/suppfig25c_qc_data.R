# Source data for Supplementary Fig 25c, two tables: per snATAC-seq PT cluster and QC metric, the box statistics
# (n, quartiles, median, whiskers to the most extreme value within 1.5 x IQR; nFrags and NucleosomeRatio in log10);
# and per cluster (and all PT nuclei) the number of nuclei, samples and the Simpson index (sum of squared sample
# shares) with the largest sample.
if (exists("snakemake")) {
  metrics_csv <- snakemake@input[["metrics"]]
  annotations_csv <- snakemake@input[["annotations"]]
  modality <- snakemake@params[["modality"]]
  id_column <- snakemake@params[["id_column"]]
  cluster_column <- snakemake@params[["cluster_column"]]
  annotation_column <- snakemake@params[["annotation_column"]]
  sample_column <- snakemake@params[["sample_column"]]
  metric_labels <- unlist(snakemake@params[["metric_labels"]])
  log10_metrics <- unlist(snakemake@params[["log10_metrics"]])
  colours <- unlist(snakemake@params[["colours"]])
  csv_out <- snakemake@output[["csv"]]
  simpson_csv <- snakemake@output[["simpson_csv"]]
} else {
  metrics_csv <- "results/ATAC/exploratory/pt_C1_pt_C6_qc_cell_metrics.csv"
  annotations_csv <- "results/glue/all/coembedding_annotations.csv"
  modality <- "ATAC"
  id_column <- "barcode"
  cluster_column <- "cluster"
  annotation_column <- "atac_cluster"
  sample_column <- "sample_ID"
  metric_labels <- c(nFrags = "Fragments (log10)", TSSEnrichment = "TSS enrichment", NucleosomeRatio = "Nucleosome (log10)",
                     PromoterRatio = "Promoter ratio", BlacklistRatio = "Blacklist ratio",
                     DoubletEnrichment = "Doublet enrichment")
  log10_metrics <- c("nFrags", "NucleosomeRatio")
  colours <- c(pt_C1 = "#E69F00", pt_C2 = "#CC79A7", pt_C3 = "#0072B2", pt_C4 = "#56B4E9",
               pt_C5 = "#666666", pt_C6 = "#D55E00")
  csv_out <- "results/figures/SupplementaryFigure25/SuppFig25c_qc_boxes.csv"
  simpson_csv <- "results/figures/SupplementaryFigure25/SuppFig25c_qc_nuclei_simpson.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

metrics <- read_csv(metrics_csv, show_col_types = FALSE)
annotations <- read_csv(annotations_csv, col_types = cols(.default = "c")) %>% filter(modality == !!modality)
metrics <- metrics %>%
  select(barcode = all_of(id_column), cluster = all_of(cluster_column), sample_ID = all_of(sample_column),
         all_of(names(metric_labels)))
annotations <- annotations %>% select(cellid, annotation = all_of(annotation_column))

joined <- metrics %>% inner_join(annotations, by = c("barcode" = "cellid"))
glue_pt <- sum(annotations$annotation %in% names(colours))
message("QC nuclei: ", nrow(metrics), "; matched to the embedding: ", nrow(joined), "; unmatched: ", nrow(metrics) - nrow(joined),
        "; PT nuclei in the embedding: ", glue_pt)

long <- metrics %>%
  select(cluster, all_of(names(metric_labels))) %>%
  pivot_longer(-cluster, names_to = "metric", values_to = "value") %>%
  mutate(value = if_else(metric %in% log10_metrics, log10(value), value))

boxes <- long %>%
  group_by(metric, cluster) %>%
  summarise(n = n(), q25 = quantile(value, 0.25), median = median(value), q75 = quantile(value, 0.75),
            whisker_low = min(value[value >= q25 - 1.5 * (q75 - q25)]),
            whisker_high = max(value[value <= q75 + 1.5 * (q75 - q25)]), .groups = "drop")
write_csv(boxes %>% mutate(metric_label = unname(metric_labels[metric])), csv_out)

simpson_table <- bind_rows(metrics, metrics %>% mutate(cluster = "All PT")) %>%
  count(cluster, sample_ID, name = "nuclei") %>%
  group_by(cluster) %>%
  mutate(share = nuclei / sum(nuclei)) %>%
  summarise(n_nuclei = sum(nuclei), n_samples = n(), simpson_index = sum(share^2),
            largest_sample = sample_ID[which.max(share)], largest_sample_share = max(share), .groups = "drop")
write_csv(simpson_table, simpson_csv)
all_pt_simpson <- simpson_table$simpson_index[simpson_table$cluster == "All PT"]
message("Simpson index, all PT nuclei: ", round(all_pt_simpson, 3))

