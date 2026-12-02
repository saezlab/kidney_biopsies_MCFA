# Source data for Supplementary Fig 7a: per sample, the Factor 1 score of the paper model and the SoupX contamination
# fraction, with their Pearson r and BH-adjusted P (over the QC metrics; RebuttalOtherFactors qc_associations).
if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  rho_csv <- snakemake@input[["rho"]]
  qc_csv <- snakemake@input[["qc"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  rho_csv <- "results/rebuttal/soupx_rho_by_sample.csv"
  qc_csv <- "results/rebuttal/other_factors/qc_pearson_correlations.csv"
  csv_out <- "results/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
obs <- read_csv(factors_obs_csv, show_col_types = FALSE) %>%
  select(Sample, score = Factor1) %>%
  left_join(read_csv(rho_csv, show_col_types = FALSE), by = "Sample")
qc <- read_csv(qc_csv, show_col_types = FALSE) %>% filter(Factor == "Factor1", Metadata == "soupx_rho")
write_csv(obs %>% transmute(Sample, soupx_rho, score, pearson_r = qc$Correlation, p_value = qc$P_value,
                            adjusted_p = qc$Adjusted_P_value), csv_out)
