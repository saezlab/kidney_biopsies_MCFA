# Source data for the binned alternative of Extended Data Fig 1b: age group at biopsy (Supplementary Data 1:
# <40, 40-59, >=60 years) per sample with snRNA-seq, snATAC-seq and/or Xenium data, by condition, from the published
# sample metadata. Extended Data Fig 1b itself shows the exact age, which is not published.
library(magrittr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1b_age_group_binned.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control", "control_preKTX")
age_levels <- c("<40", "40-59", ">=60")

# One row per biopsy sample with snRNA-seq, snATAC-seq and/or Xenium data and an age group
data <- read.csv(metadata_path) %>%
  dplyr::filter(rna | atac | xenium) %>%
  dplyr::filter(disease %in% disease_levels) %>%
  tidyr::drop_na(age_group) %>%
  dplyr::select(sample, patient_ID, disease, age_group)
unknown <- setdiff(unique(data$age_group), age_levels)
if (length(unknown) > 0) stop("Unknown age groups: ", paste(unknown, collapse = ", "))
message("age_group: samples ", nrow(data), "; patients ", dplyr::n_distinct(data$patient_ID))
readr::write_csv(data, csv_path)
