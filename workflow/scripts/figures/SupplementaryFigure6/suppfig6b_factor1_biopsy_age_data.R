# Source data for Supplementary Fig 6b: Factor 1 score versus biopsy age per sample in the full model and in the refit
# on biopsies < 10 years (refit factor matched and sign-aligned to Factor 1), controls marked. Spearman rho for all
# samples and for disease biopsies only (BH-adjusted over the five factors for the full model; unadjusted for the
# refit), from biopsy_age.smk.
if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  stats_csv <- snakemake@input[["stats"]]
  stats_disease_csv <- snakemake@input[["stats_disease"]]
  score_pairs_csvs <- unlist(snakemake@input[["score_pairs"]])
  refit_stats_csvs <- unlist(snakemake@input[["refit_stats"]])
  refit_titles <- unlist(snakemake@params[["refit_titles"]])
  csv_out <- snakemake@output[["csv"]]
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_column <- if (is.null(snakemake@params[["age_column"]])) "biopsy_age_years" else snakemake@params[["age_column"]]
} else {
  csv <- "results/biopsy_age/factors_obs_with_age_bin.csv"
  stats_csv <- "results/biopsy_age/factor_age_spearman.csv"
  stats_disease_csv <- "results/biopsy_age/factor_age_spearman_disease_only.csv"
  score_pairs_csvs <- "results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv"
  refit_stats_csvs <- "results/biopsy_age/mofa_sensitivity_ge10_factor1_age_spearman.csv"
  refit_titles <- "Refit, biopsies < 10 years"
  csv_out <- "results/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.csv"
  age_column <- "biopsy_age_years"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

samples <- read_csv(csv, show_col_types = FALSE) %>%
  mutate(group = ifelse(disease %in% c("control", "control_AKI"), "Control", "Disease biopsy"))
# (argument names differ from the sample columns, e.g. disease, which transmute would otherwise use)
with_stats <- function(df, model_name, st_all, st_dis, p_col, p_type_name) {
  df %>% transmute(model = model_name, Sample, !!age_column := .data[[age_column]], score, group,
                   n_all = st_all$n_samples, rho_all = st_all$rho, p_all = st_all[[p_col]],
                   n_disease = st_dis$n_samples, rho_disease = st_dis$rho, p_disease = st_dis[[p_col]],
                   p_type = p_type_name)
}
s_all <- read_csv(stats_csv, show_col_types = FALSE) %>% filter(factor == "Factor1")
s_disease <- read_csv(stats_disease_csv, show_col_types = FALSE) %>% filter(factor == "Factor1")
out <- list(with_stats(samples %>% mutate(score = Factor1), "Full model", s_all, s_disease, "p_adj_bh",
                       "BH-adjusted over 5 factors"))
for (i in seq_along(score_pairs_csvs)) {
  refit <- read_csv(score_pairs_csvs[i], show_col_types = FALSE) %>%
    transmute(Sample, score = new_score) %>%
    inner_join(samples %>% select(Sample, group, all_of(age_column)), by = "Sample")
  s <- read_csv(refit_stats_csvs[i], show_col_types = FALSE)
  s_all <- s %>% filter(subset == "all")
  s_disease <- s %>% filter(subset == "disease")
  out[[i + 1]] <- with_stats(refit, refit_titles[i], s_all, s_disease, "p_value", "unadjusted")
}
write_csv(bind_rows(out), csv_out)
