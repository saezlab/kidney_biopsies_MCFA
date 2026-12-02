if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  score_pairs_csv <- snakemake@input[["score_pairs"]]
  stats_out <- snakemake@output[["stats"]]
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_column <- if (is.null(snakemake@params[["age_column"]])) "biopsy_age_years" else snakemake@params[["age_column"]]
} else {
  csv_in <- "results/biopsy_age/factors_obs_with_age_bin.csv"
  score_pairs_csv <- "results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv"
  stats_out <- "results/biopsy_age/mofa_sensitivity_ge10_factor1_age_spearman.csv"
  age_column <- "biopsy_age_years"
}

# Recovered Factor 1 score of a biopsy-age refit (sign-aligned to the full model in
# score_pairs) versus biopsy age, for all refit samples and for disease biopsies only.
# One test per sample set, so P values are not adjusted.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

control_conditions <- c("control", "control_AKI")

df <- read_csv(score_pairs_csv, show_col_types = FALSE) %>%
  inner_join(read_csv(csv_in, show_col_types = FALSE) %>% select(Sample, disease, all_of(age_column)), by = "Sample")

spearman <- function(d, subset) {
  ct <- cor.test(d[[age_column]], d$new_score, method = "spearman", exact = FALSE)
  tibble(subset = subset, n_samples = nrow(d), rho = unname(ct$estimate), p_value = ct$p.value,
         method = "Spearman; two-sided; asymptotic p")
}
stats <- bind_rows(spearman(df, "all"), spearman(df %>% filter(!disease %in% control_conditions), "disease"))

write_csv(stats, stats_out)
print(stats)
