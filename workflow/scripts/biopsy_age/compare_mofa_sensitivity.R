if (exists("snakemake")) {
  base_scores_csv <- snakemake@input[["base_scores"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  base_factors_obs_csv <- snakemake@input[["base_factors_obs"]]
  exclude_factors_obs_csv <- snakemake@input[["exclude_factors_obs"]]
  exclude_loadings_csv <- snakemake@input[["exclude_loadings"]]
  check_out <- snakemake@output[["check"]]
  loading_corr_out <- snakemake@output[["loading_correlations"]]
  score_pairs_out <- snakemake@output[["score_pairs"]]
} else {
  base_scores_csv <- "results/MCFA/scores~hvg~5.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  base_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  exclude_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5~exclude-ge15.csv"
  exclude_loadings_csv <- "results/MCFA/loadings~hvg~5~exclude-ge15.csv"
  check_out <- "results/biopsy_age/mofa_sensitivity_ge15_factor1_check.csv"
  loading_corr_out <- "results/biopsy_age/mofa_sensitivity_ge15_loading_correlations.csv"
  score_pairs_out <- "results/biopsy_age/mofa_sensitivity_ge15_score_pairs.csv"
}

# MOFA factors are sign-invariant across separate fits, so we cannot assume
# a sensitivity run's "Factor1" corresponds to the base run's Factor1, nor
# that its sign matches. We identify Factor1's counterpart by its eGFR
# signature (the strongest |correlation| with egfr_at_biopsy_final among
# the 5), then orient (sign-correct) it against the base run via cross-run
# score correlation before reporting. Used for every refit compared with the
# full model (biopsy-age exclusions, without controls, without L-R views,
# ambient correction); which run this is comes entirely from the input paths.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

exclude_factors_obs <- read_csv(exclude_factors_obs_csv, show_col_types = FALSE)
base_factors_obs <- read_csv(base_factors_obs_csv, show_col_types = FALSE)
factor_columns <- c("Factor1", "Factor2", "Factor3", "Factor4", "Factor5")

d_base_egfr <- base_factors_obs %>% filter(is.finite(Factor1), is.finite(egfr_at_biopsy_final))
egfr_rho_base <- cor(d_base_egfr$Factor1, d_base_egfr$egfr_at_biopsy_final, method = "spearman")

# Step 1: identify the Factor1-equivalent by |eGFR correlation|
egfr_rho <- sapply(factor_columns, function(f) {
  d <- exclude_factors_obs %>% filter(is.finite(.data[[f]]), is.finite(egfr_at_biopsy_final))
  cor(d[[f]], d$egfr_at_biopsy_final, method = "spearman")
})
new_factor <- names(egfr_rho)[which.max(abs(egfr_rho))]
egfr_rho_exclude <- unname(egfr_rho[new_factor])
d_egfr <- exclude_factors_obs %>%
  filter(is.finite(.data[[new_factor]]), is.finite(egfr_at_biopsy_final))
egfr_ct <- cor.test(d_egfr[[new_factor]], d_egfr$egfr_at_biopsy_final, method = "spearman", exact = FALSE)

# Step 2: orient via cross-run score correlation on shared samples
base_scores <- read_csv(base_scores_csv, show_col_types = FALSE) %>%
  filter(Factor == "Factor1") %>%
  transmute(Sample, base_score = Score)
exclude_scores <- exclude_factors_obs %>% transmute(Sample, new_score = .data[[new_factor]])
shared <- base_scores %>% inner_join(exclude_scores, by = "Sample") %>% filter(is.finite(base_score), is.finite(new_score))
score_cross_run_r <- cor(shared$base_score, shared$new_score, method = "pearson")
sign_flipped <- score_cross_run_r < 0
orientation <- if (sign_flipped) -1 else 1

check <- tibble(
  new_factor = new_factor,
  sign_flipped = sign_flipped,
  egfr_rho_base = egfr_rho_base,
  egfr_rho_exclude = egfr_rho_exclude * orientation,
  egfr_p_exclude = egfr_ct$p.value,
  score_cross_run_r = score_cross_run_r * orientation,
  n_shared_samples = nrow(shared),
  n_exclude_cohort = nrow(exclude_factors_obs)
)
write_csv(check, check_out)
print(check)

# Oriented score pairs (for the base-vs-sensitivity score-correlation panel)
write_csv(shared %>% transmute(Sample, base_score, new_score = new_score * orientation), score_pairs_out)

# Step 3: per-view loading correlation, oriented
base_loadings <- read_csv(base_loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == "Factor1") %>%
  transmute(view = as.character(view), variable = as.character(variable), base_loading = Loading)
exclude_loadings <- read_csv(exclude_loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == new_factor) %>%
  transmute(view = as.character(view), variable = as.character(variable),
            new_loading = Loading * orientation)

joined <- base_loadings %>% inner_join(exclude_loadings, by = c("view", "variable"))

loading_correlations <- joined %>%
  group_by(view) %>%
  group_modify(~ {
    ct <- cor.test(.x$base_loading, .x$new_loading, method = "pearson")
    tibble(n_variables = sum(is.finite(.x$base_loading) & is.finite(.x$new_loading)),
           loading_r = unname(ct$estimate), p_value = ct$p.value)
  }) %>%
  ungroup() %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"))

write_csv(loading_correlations, loading_corr_out)
print(loading_correlations)
