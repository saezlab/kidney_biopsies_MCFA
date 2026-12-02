# Standard snRNA-seq QC per MCFA sample over the nuclei passing QC (subset_high_quality):
# number of nuclei, median UMIs and genes per nucleus, mean mitochondrial percentage (the median
# is 0 in most samples) and median scDblFinder doublet score.
library(magrittr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  factors_obs_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/seurat/subset_high_quality/metadata.csv"
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_path <- "results/rebuttal/other_factors/nuclei_qc_by_sample.csv"
}

samples <- read.csv(factors_obs_path)$Sample
read.csv(metadata_path) %>%
  dplyr::filter(sample %in% samples) %>%
  dplyr::group_by(Sample = sample) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   median_umi_per_nucleus = median(nCount_RNA),
                   median_genes_per_nucleus = median(nFeature_RNA),
                   mean_pct_mt = mean(pct_counts_mt),
                   median_doublet_score = median(scDblFinder.score),
                   .groups = "drop") %>%
  write.csv(csv_path, row.names = FALSE)
