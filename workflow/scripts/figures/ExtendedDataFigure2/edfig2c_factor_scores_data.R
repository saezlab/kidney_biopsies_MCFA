# Source data for Extended Data Fig 2c: MCFA factor scores (5-factor hvg model) per sample and condition,
# one row per sample and factor.
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2c_factor_scores.csv"
}

scores <- read.csv(factors_obs_path) %>%
  dplyr::select(Sample, disease, tidyr::matches("^Factor[0-9]+$")) %>%
  tidyr::pivot_longer(cols = tidyr::matches("^Factor[0-9]+$"), names_to = "Factor", values_to = "Value")
readr::write_csv(scores, csv_path)
