# Source data for Fig 1c: follow-up after biopsy (years) per kidney-disease sample.
# Row order is kept because the seeded jitter in fig1c_followup.R depends on it.
library(dplyr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/Figure1/Fig1c_followup.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")

# All kidney-disease patients with follow-up data and RNA, ATAC and/or Xenium data (as in
# Fig 1b: Utrecht K cohort and Leiden); followup_total_years is the follow-up after biopsy (SD1, 0.1 years)
df <- read.csv(metadata_path) %>%
  dplyr::filter(coalesce(rna, FALSE) | coalesce(atac, FALSE) | coalesce(xenium, FALSE),
                disease %in% disease_levels, !is.na(followup_total_years)) %>%
  dplyr::mutate(followup_years = followup_total_years) %>%
  dplyr::select(sample, patient_ID, disease, followup_years)
message("Samples: ", nrow(df), "; patients: ", dplyr::n_distinct(df$patient_ID))

readr::write_csv(df, csv_path)
