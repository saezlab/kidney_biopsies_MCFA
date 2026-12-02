# Source data for Supplementary Fig 4f: per sample, the Factor 4 score and the median UMIs per nucleus (nuclei passing
# QC), with the Pearson r and BH-adjusted P (over the QC metrics) of the QC association table.
if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  extra_csv <- snakemake@input[["extra"]]
  stats_csv <- snakemake@input[["stats"]]
  factor_name <- snakemake@params[["factor"]]
  x <- snakemake@params[["x"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  csv <- "results/MCFA/factors_obs~hvg~5.csv"
  extra_csv <- "results/rebuttal/other_factors/nuclei_qc_by_sample.csv"
  stats_csv <- "results/rebuttal/other_factors/qc_pearson_correlations.csv"
  factor_name <- "Factor4"
  x <- "median_umi_per_nucleus"
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
df <- read_csv(csv, show_col_types = FALSE) %>%
  select(Sample, score = all_of(factor_name)) %>%
  inner_join(read_csv(extra_csv, show_col_types = FALSE), by = "Sample") %>%
  mutate(value = .data[[x]]) %>%
  filter(is.finite(score), is.finite(value))
stats <- read_csv(stats_csv, show_col_types = FALSE) %>% filter(Factor == factor_name, Metadata == x)
write_csv(df %>% transmute(Sample, score, x_variable = x, value, pearson_r = stats$Correlation,
                           p_value = stats$P_value, adjusted_p = stats$Adjusted_P_value), csv_out)
