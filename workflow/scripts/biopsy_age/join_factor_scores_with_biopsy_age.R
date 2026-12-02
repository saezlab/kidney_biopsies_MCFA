if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  patient_metadata_csv <- snakemake@input[["patient_metadata"]]
  csv_out <- snakemake@output[["csv"]]
  # "years": exact biopsy age (not published); "bin": only the 5-year bin and its rank (published)
  biopsy_age <- if (is.null(snakemake@params[["biopsy_age"]])) "years" else snakemake@params[["biopsy_age"]]
} else {
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  patient_metadata_csv <- "results/metadata/sample_metadata_exact_ages.csv"
  csv_out <- "results/biopsy_age/factors_obs_with_age_bin.csv"
  biopsy_age <- "years"
}
stopifnot("params biopsy_age must be 'years' or 'bin'" = biopsy_age %in% c("years", "bin"))
bin_order <- c("0-5", "5-10", "10-15", "15-20", "20-25", "25-30")

# Reads the existing, precomputed MOFA/MCFA factor scores as-is; does not
# depend on or trigger any MCFA rule (create_mdata/run_mofa untouched).
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

factors_obs <- read_csv(factors_obs_csv, show_col_types = FALSE)
patients <- read_csv(patient_metadata_csv, show_col_types = FALSE)

age_bins <- patients %>%
  filter(!is.na(biopsy_age_bin), nzchar(biopsy_age_bin))
stopifnot("unknown biopsy age bin" = all(age_bins$biopsy_age_bin %in% bin_order))
age_bins <- if (biopsy_age == "years") {
  age_bins %>% select(Sample = sample, biopsy_age_years, biopsy_age_bin)
} else {
  # Bin rank 0, 1, 2, ... in place of the years
  age_bins %>% transmute(Sample = sample, biopsy_age_bin_rank = match(biopsy_age_bin, bin_order) - 1L, biopsy_age_bin)
}

joined <- factors_obs %>%
  # The factor table carries biopsy_age_bin (public metadata), not the exact years; take both from the metadata
  select(-any_of(c("biopsy_age_years", "biopsy_age_bin", "biopsy_age_bin_rank"))) %>%
  inner_join(age_bins, by = "Sample")

write_csv(joined, csv_out)
