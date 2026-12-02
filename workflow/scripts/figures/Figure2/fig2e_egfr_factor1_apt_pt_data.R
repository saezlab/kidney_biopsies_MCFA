# Source data for Fig 2e: per sample, baseline eGFR, Factor 1 score (5-factor hvg model) and the
# natural log ratio of the aPT to PT proportions (level2 composition), with the aPT and PT proportions.
library(magrittr)

if (exists("snakemake")) {
  prop_path <- snakemake@input[["prop"]]
  factors_obs_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  prop_path <- "results/composition/prop~level2~atlas.csv"
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_path <- "results/figures/Figure2/Fig2e_egfr_factor1_apt_pt.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")

data <- read.csv(prop_path)
factors_obs <- read.csv(factors_obs_path)

df <- factors_obs %>%
  dplyr::inner_join(data %>% dplyr::select(sample, aPT, PT), by = c("Sample" = "sample")) %>%
  dplyr::transmute(Sample,
                   aPT_proportion = aPT,
                   PT_proportion = PT,
                   `Log ratio aPT to PT` = log(aPT / PT),
                   Group = factor(disease, levels = disease_levels, labels = disease_labels),
                   Factor1,
                   `Baseline eGFR` = egfr_at_biopsy_final)
message("Samples: ", nrow(df))

readr::write_csv(df, csv_path)
