if (exists("snakemake")) {
  base_scores_csv <- snakemake@input[["base_scores"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  loadings_csv <- snakemake@input[["loadings"]]
  r2_csv <- snakemake@input[["r2"]]
  factors_out <- snakemake@output[["factors"]]
  loading_corr_out <- snakemake@output[["loading_correlations"]]
} else {
  base_scores_csv <- "results/MCFA/scores~hvg~5.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5~exclude-MN_control.csv"
  loadings_csv <- "results/MCFA/loadings~hvg~5~exclude-MN_control.csv"
  r2_csv <- "results/MCFA/r2_total~hvg~5~exclude-MN_control.csv"
  factors_out <- "results/rebuttal/disease_refits/MN_control_factors.csv"
  loading_corr_out <- "results/rebuttal/disease_refits/MN_control_loading_correlations.csv"
}

# Compares every factor of a refit (single-disease or sensitivity model) with
# Factor 1 of the full model.
# In a per-disease refit the eGFR association cannot be used to find the Factor 1
# counterpart (it is what we want to test), so the counterpart is the refit factor
# with the largest similarity = |score r| x |median per-view loading r|, as in the
# factor robustness summary. Signs are oriented to the full-model Factor 1.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

factor_columns <- paste0("Factor", 1:5)
factors_obs <- read_csv(factors_obs_csv, show_col_types = FALSE)
base_scores <- read_csv(base_scores_csv, show_col_types = FALSE) %>%
  filter(Factor == "Factor1") %>%
  transmute(Sample, base_score = Score)
base_loadings <- read_csv(base_loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == "Factor1") %>%
  transmute(view, variable, base_loading = Loading)
refit_loadings <- read_csv(loadings_csv, show_col_types = FALSE) %>%
  transmute(view, variable, Factor, new_loading = Loading)
r2 <- read_csv(r2_csv, show_col_types = FALSE)

per_view <- refit_loadings %>%
  inner_join(base_loadings, by = c("view", "variable")) %>%
  group_by(Factor, view) %>%
  summarise(n_variables = n(), loading_r = cor(base_loading, new_loading), .groups = "drop")

factors <- bind_rows(lapply(factor_columns, function(f) {
  shared <- factors_obs %>%
    transmute(Sample, new_score = .data[[f]], egfr = egfr_at_biopsy_final) %>%
    inner_join(base_scores, by = "Sample")
  # A factor switched off by MOFA has a score of 0 in every sample: no similarity
  if (sd(shared$new_score) == 0) {
    return(tibble(factor = f, switched_off = TRUE, similarity = 0,
                  mean_r2 = mean(r2$R2[r2$Factor == f]), n_samples = nrow(shared)))
  }
  score_r <- cor(shared$base_score, shared$new_score)
  orientation <- if (score_r < 0) -1 else 1
  views <- per_view %>% filter(Factor == f)
  d_egfr <- shared %>% filter(is.finite(new_score), is.finite(egfr))
  egfr_ct <- cor.test(d_egfr$new_score * orientation, d_egfr$egfr, method = "spearman", exact = FALSE)
  r2_f <- r2 %>% filter(Factor == f)
  tibble(
    factor = f,
    switched_off = FALSE,
    sign_flipped = orientation < 0,
    score_r = abs(score_r),
    median_loading_r = median(views$loading_r * orientation),
    min_loading_r = min(views$loading_r * orientation),
    max_loading_r = max(views$loading_r * orientation),
    similarity = abs(score_r) * abs(median(views$loading_r)),
    mean_r2 = mean(r2_f$R2),
    pt_r2 = if (any(r2_f$View == "PT")) r2_f$R2[r2_f$View == "PT"] else NA_real_,
    egfr_rho = unname(egfr_ct$estimate),
    egfr_p = egfr_ct$p.value,
    n_egfr = nrow(d_egfr),
    n_samples = nrow(shared)
  )
}))
factors <- factors %>%
  mutate(r2_rank = rank(-mean_r2), matched = similarity == max(similarity))
write_csv(factors, factors_out)
print(factors)

matched <- factors %>% filter(matched)
loading_correlations <- per_view %>%
  filter(Factor == matched$factor) %>%
  mutate(loading_r = loading_r * if (matched$sign_flipped) -1 else 1)
write_csv(loading_correlations, loading_corr_out)
print(loading_correlations)
