# Source data for Supplementary Fig 4d: per sample, the Factor 2 score and the variance (R2, %) Factor 2 explains in
# that sample, averaged over the views the sample has (n_views).
if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  r2_csv <- snakemake@input[["r2"]]
  factor_name <- snakemake@params[["factor"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  csv <- "results/MCFA/factors_obs~hvg~5.csv"
  r2_csv <- "results/MCFA/r2_by_sample~hvg~5.csv"
  factor_name <- "Factor2"
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
r2 <- read_csv(r2_csv, show_col_types = FALSE) %>%
  filter(Factor == factor_name) %>%
  group_by(Sample = Group) %>%
  summarise(r2 = mean(R2), n_views = n(), .groups = "drop")
df <- read_csv(csv, show_col_types = FALSE) %>%
  select(Sample, score = all_of(factor_name)) %>%
  inner_join(r2, by = "Sample")
write_csv(df, csv_out)
