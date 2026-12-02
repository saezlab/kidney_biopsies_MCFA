# Source data for Supplementary Fig 6c: Factor 1 in the MCFA refit on biopsies < 10 years (factor matched and
# sign-aligned to the full-model Factor 1), one CSV per component:
#   egfr: per sample, refit Factor 1 score and eGFR at biopsy (Pearson r, P)
#   scores: per shared sample, Factor 1 score in the full model and the refit (Pearson r)
#   loadings: per PT gene, Factor 1 loading in the full model and the refit (Pearson r)
#   views: per view, loading r between the models (n genes, P, BH-adjusted P), with full-model Factor 1 R2 (row order)
if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  check_csv <- snakemake@input[["check"]]
  score_pairs_csv <- snakemake@input[["score_pairs"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  loadings_csv <- snakemake@input[["loadings"]]
  loading_correlations_csv <- snakemake@input[["loading_correlations"]]
  r2_csv <- snakemake@input[["r2"]]
  scatter_view <- snakemake@params[["view"]]
  egfr_out <- snakemake@output[["egfr_csv"]]
  scores_out <- snakemake@output[["scores_csv"]]
  loadings_out <- snakemake@output[["loadings_csv"]]
  views_out <- snakemake@output[["views_csv"]]
} else {
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5~exclude-ge10.csv"
  check_csv <- "results/biopsy_age/mofa_sensitivity_ge10_factor1_check.csv"
  score_pairs_csv <- "results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  loadings_csv <- "results/MCFA/loadings~hvg~5~exclude-ge10.csv"
  loading_correlations_csv <- "results/biopsy_age/mofa_sensitivity_ge10_loading_correlations.csv"
  r2_csv <- "results/MCFA/r2_total~hvg~5.csv"
  scatter_view <- "PT"
  egfr_out <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_egfr.csv"
  scores_out <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_scores.csv"
  loadings_out <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_pt_loadings.csv"
  views_out <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_loading_r_per_view.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

check <- read_csv(check_csv, show_col_types = FALSE)
orientation <- if (check$sign_flipped) -1 else 1

obs <- read_csv(factors_obs_csv, show_col_types = FALSE) %>%
  transmute(Sample, score = .data[[check$new_factor]] * orientation, egfr = egfr_at_biopsy_final,
            group = ifelse(disease %in% c("control", "control_AKI"), "Control", "Disease biopsy"))
egfr <- obs %>% filter(is.finite(score), is.finite(egfr))
egfr_ct <- cor.test(egfr$score, egfr$egfr, method = "pearson")
n_egfr <- nrow(egfr)  # outside mutate(): egfr is also a column name
write_csv(egfr %>% mutate(n = n_egfr, pearson_r = unname(egfr_ct$estimate), p_value = egfr_ct$p.value), egfr_out)

scores <- read_csv(score_pairs_csv, show_col_types = FALSE) %>%
  inner_join(obs %>% select(Sample, group), by = "Sample")
write_csv(scores %>% mutate(pearson_r = check$score_cross_run_r), scores_out)

loading_r <- read_csv(loading_correlations_csv, show_col_types = FALSE)
read_loadings <- function(path, factor, value) {
  read_csv(path, show_col_types = FALSE) %>%
    filter(view == scatter_view, Factor == factor) %>%
    transmute(variable, !!value := Loading)
}
loadings <- read_loadings(base_loadings_csv, "Factor1", "base") %>%
  inner_join(read_loadings(loadings_csv, check$new_factor, "new") %>% mutate(new = new * orientation), by = "variable")
view_r <- loading_r %>% filter(view == scatter_view)
write_csv(loadings %>% transmute(view = scatter_view, gene = variable, loading_full_model = base, loading_refit = new,
                                 pearson_r = view_r$loading_r), loadings_out)

r2 <- read_csv(r2_csv, show_col_types = FALSE) %>% filter(Factor == "Factor1") %>% arrange(R2)
write_csv(loading_r %>% left_join(r2 %>% transmute(view = View, factor1_r2_full_model = R2), by = "view") %>%
            mutate(row_order = match(view, rev(r2$View))), views_out)
