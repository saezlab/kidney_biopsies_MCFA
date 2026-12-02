if (exists("snakemake")) {
  metadata_csv <- snakemake@input[["metadata"]]
  patient_metadata_csv <- snakemake@input[["patient_metadata"]]
  summary_out <- snakemake@output[["summary"]]
  stats_out <- snakemake@output[["stats"]]
  # "years": exact biopsy age (not published); "bin": only the 5-year bin and its rank (published)
  biopsy_age <- if (is.null(snakemake@params[["biopsy_age"]])) "years" else snakemake@params[["biopsy_age"]]
} else {
  metadata_csv <- "results/seurat/subset_high_quality/metadata.csv"
  patient_metadata_csv <- "results/metadata/sample_metadata_exact_ages.csv"
  summary_out <- "results/biopsy_age/rna_qc_by_sample.csv"
  stats_out <- "results/biopsy_age/rna_qc_kruskal.csv"
  biopsy_age <- "years"
}
stopifnot("params biopsy_age must be 'years' or 'bin'" = biopsy_age %in% c("years", "bin"))

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

bin_order <- c("0-5", "5-10", "10-15", "15-20", "20-25", "25-30")
metrics <- c("nCount_RNA", "nFeature_RNA", "pct_counts_mt", "scDblFinder.score")

md <- read_csv(metadata_csv, show_col_types = FALSE)
patients <- read_csv(patient_metadata_csv, show_col_types = FALSE)

age_bins <- patients %>%
  filter(!is.na(biopsy_age_bin), nzchar(biopsy_age_bin))
stopifnot("unknown biopsy age bin" = all(age_bins$biopsy_age_bin %in% bin_order))
age_bins <- if (biopsy_age == "years") {
  age_bins %>% transmute(sample, biopsy_age_years, biopsy_age_bin = factor(biopsy_age_bin, levels = bin_order))
} else {
  # Bin rank 0, 1, 2, ... in place of the years
  age_bins %>% transmute(sample, biopsy_age_bin_rank = match(biopsy_age_bin, bin_order) - 1L,
                         biopsy_age_bin = factor(biopsy_age_bin, levels = bin_order))
}

per_sample <- md %>%
  select(sample, all_of(metrics)) %>%
  pivot_longer(-sample, names_to = "metric", values_to = "value") %>%
  filter(is.finite(value)) %>%
  group_by(sample, metric) %>%
  summarize(n_cells = n(), median = median(value), .groups = "drop") %>%
  inner_join(age_bins, by = "sample")

# md is already QC-filtered (results/seurat/subset_high_quality/metadata.csv),
# so this is nuclei passing QC per sample, not raw pre-QC recovery.
n_cells_per_sample <- md %>%
  count(sample, name = "median") %>%
  mutate(n_cells = median, metric = "n_cells") %>%
  inner_join(age_bins, by = "sample")
per_sample <- bind_rows(per_sample, n_cells_per_sample)

write_csv(per_sample, summary_out)

stats <- per_sample %>%
  group_by(metric) %>%
  group_modify(~ {
    kt <- kruskal.test(median ~ biopsy_age_bin, data = .x)
    tibble(n_samples = nrow(.x), n_bins = length(unique(.x$biopsy_age_bin)),
           statistic = unname(kt$statistic), df = unname(kt$parameter), p_value = kt$p.value)
  }) %>%
  ungroup() %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"))

write_csv(stats, stats_out)
print(stats)
