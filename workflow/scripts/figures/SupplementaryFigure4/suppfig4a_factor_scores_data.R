# Source data for Supplementary Fig 4a: MCFA factor scores (5-factor hvg model) per sample and condition, one row per
# sample and factor.
if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4a_factor_scores.csv"
}
suppressPackageStartupMessages(library(dplyr))
scores <- read.csv(factors_obs_path) %>%
  select(Sample, disease, tidyr::matches("^Factor[0-9]+$")) %>%
  tidyr::pivot_longer(cols = tidyr::matches("^Factor[0-9]+$"), names_to = "Factor", values_to = "Value")
readr::write_csv(scores, csv_out)
