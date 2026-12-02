# Source data for Extended Data Fig 1b: age at biopsy per sample with snRNA-seq, snATAC-seq and/or
# Xenium data, by condition.
library(magrittr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_exact_ages.csv"
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1b_age_at_biopsy.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control", "control_preKTX")

# One point per biopsy sample with snRNA-seq, snATAC-seq and/or Xenium data
data <- read.csv(metadata_path) %>%
  dplyr::filter(rna | atac | xenium) %>%
  dplyr::filter(disease %in% disease_levels) %>%
  tidyr::drop_na(age_at_biopsy) %>%
  dplyr::select(sample, patient_ID, disease, age_at_biopsy)
message("age_at_biopsy: samples ", nrow(data), "; patients ", dplyr::n_distinct(data$patient_ID))
readr::write_csv(data, csv_path)
