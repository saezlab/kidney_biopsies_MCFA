if (exists("snakemake")) {
  base_scores_csv <- snakemake@input[["base_scores"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  factors_obs_csvs <- snakemake@input[["factors_obs"]]
  loadings_csvs <- snakemake@input[["loadings"]]
  r2_csvs <- snakemake@input[["r2"]]
  refits <- snakemake@params[["refits"]]
  out_csv <- snakemake@output[["csv"]]
} else {
  refits <- c("MN", "IgAN", "FSGS", "DN", "TIN")
  base_scores_csv <- "results/MCFA/scores~hvg~5.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  factors_obs_csvs <- sprintf("results/MCFA/factors_obs~hvg~5~exclude-%s_control.csv", refits)
  loadings_csvs <- sprintf("results/MCFA/loadings~hvg~5~exclude-%s_control.csv", refits)
  r2_csvs <- sprintf("results/MCFA/r2_total~hvg~5~exclude-%s_control.csv", refits)
  out_csv <- "results/rebuttal/disease_refits/factor_similarity.csv"
}

# Similarity of every factor of each refit to every factor of the full model, defined as in
# the factor robustness figure (scripts/MCFA/factor_robustness.R): Pearson r of the scores
# (shared samples) x Pearson r of the loadings (shared view-variables, pooled over views).
# The product is signed and does not depend on the sign MOFA gives each factor.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

factor_columns <- paste0("Factor", 1:5)
base_scores <- read_csv(base_scores_csv, show_col_types = FALSE) %>%
  select(Sample, base_factor = Factor, base_score = Score)
base_loadings <- read_csv(base_loadings_csv, show_col_types = FALSE) %>%
  select(view, variable, base_factor = Factor, base_loading = Loading)

similarity <- bind_rows(lapply(seq_along(refits), function(i) {
  refit_scores <- read_csv(factors_obs_csvs[i], show_col_types = FALSE) %>%
    select(Sample, all_of(factor_columns)) %>%
    pivot_longer(-Sample, names_to = "refit_factor", values_to = "refit_score")
  refit_loadings <- read_csv(loadings_csvs[i], show_col_types = FALSE) %>%
    select(view, variable, refit_factor = Factor, refit_loading = Loading)
  r2 <- read_csv(r2_csvs[i], show_col_types = FALSE) %>%
    group_by(refit_factor = Factor) %>%
    summarise(refit_mean_r2 = mean(R2), .groups = "drop")
  score_r <- inner_join(base_scores, refit_scores, by = "Sample", relationship = "many-to-many") %>%
    group_by(base_factor, refit_factor) %>%
    summarise(n_samples = n(), score_r = cor(base_score, refit_score), .groups = "drop")
  loading_r <- inner_join(base_loadings, refit_loadings, by = c("view", "variable"), relationship = "many-to-many") %>%
    group_by(base_factor, refit_factor) %>%
    summarise(n_variables = n(), loading_r = cor(base_loading, refit_loading), .groups = "drop")
  score_r %>%
    inner_join(loading_r, by = c("base_factor", "refit_factor")) %>%
    left_join(r2, by = "refit_factor") %>%
    mutate(refit = refits[i], similarity = score_r * loading_r, .before = 1)
}))
write_csv(similarity, out_csv)
print(similarity %>% select(refit, base_factor, refit_factor, similarity) %>%
        pivot_wider(names_from = refit_factor, values_from = similarity), n = Inf)
