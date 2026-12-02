# Source data for Extended Data Fig 2b: variance explained (%) per view by each factor of the 5-factor
# hvg model (rows with Factor "All" left out), copied from results/MCFA/r2_total~hvg~5.csv.
library(magrittr)

if (exists("snakemake")) {
  r2_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  r2_path <- "results/MCFA/r2_total~hvg~5.csv"
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2b_variance_explained.csv"
}

r2 <- read.csv(r2_path) %>%
  dplyr::filter(Factor != "All") %>%
  dplyr::select(View, Factor, R2)
readr::write_csv(r2, csv_path)
