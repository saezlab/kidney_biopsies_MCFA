# Source data for Supplementary Fig 5a-d: Factor 1 in the MCFA model with and without controls. The refit's factor is
# the one matched and sign-aligned to Factor 1 with controls (rebuttal.smk compare_exclude_controls_factor1).
#   a: per model and sample, Factor 1 score and eGFR at biopsy, with the model's Pearson r and P
#   b: per shared sample, Factor 1 score in both models, with their Pearson r
#   c: per PT gene, Factor 1 loading in both models, with their Pearson r
#   d: per view, the loading r between the models (n genes, P, BH-adjusted P) and Factor 1 R2 with controls
if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  base_factors_obs_csv <- snakemake@input[["base_factors_obs"]]
  check_csv <- snakemake@input[["check"]]
  score_pairs_csv <- snakemake@input[["score_pairs"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  loadings_csv <- snakemake@input[["loadings"]]
  loading_correlations_csv <- snakemake@input[["loading_correlations"]]
  r2_csv <- snakemake@input[["r2"]]
  scatter_view <- snakemake@params[["view"]]
  egfr_csv <- snakemake@output[["egfr_csv"]]
  scores_csv <- snakemake@output[["scores_csv"]]
  loadings_out_csv <- snakemake@output[["loadings_csv"]]
  views_csv <- snakemake@output[["views_csv"]]
} else {
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5~exclude-controls.csv"
  base_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  check_csv <- "results/rebuttal/exclude_controls/factor1_check.csv"
  score_pairs_csv <- "results/rebuttal/exclude_controls/score_pairs.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  loadings_csv <- "results/MCFA/loadings~hvg~5~exclude-controls.csv"
  loading_correlations_csv <- "results/rebuttal/exclude_controls/loading_correlations.csv"
  r2_csv <- "results/MCFA/r2_total~hvg~5.csv"
  scatter_view <- "PT"
  egfr_csv <- "results/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.csv"
  scores_csv <- "results/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.csv"
  loadings_out_csv <- "results/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.csv"
  views_csv <- "results/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

check <- read_csv(check_csv, show_col_types = FALSE)
orientation <- if (check$sign_flipped) -1 else 1
control_group <- function(disease) ifelse(disease %in% c("control", "control_AKI"), "Control", "Disease biopsy")
with_stats <- function(df, model) {
  ct <- cor.test(df$score, df$egfr, method = "pearson")
  df %>% mutate(model = model, n = nrow(df), pearson_r = unname(ct$estimate), p_value = ct$p.value)
}
egfr_refit <- read_csv(factors_obs_csv, show_col_types = FALSE) %>%
  transmute(Sample, score = .data[[check$new_factor]] * orientation, egfr = egfr_at_biopsy_final, group = control_group(disease)) %>%
  filter(is.finite(score), is.finite(egfr))
egfr_base <- read_csv(base_factors_obs_csv, show_col_types = FALSE) %>%
  transmute(Sample, score = Factor1, egfr = egfr_at_biopsy_final, group = control_group(disease)) %>%
  filter(is.finite(score), is.finite(egfr))
write_csv(bind_rows(with_stats(egfr_base, "with controls"), with_stats(egfr_refit, "without controls")) %>%
            select(model, Sample, score, egfr, group, n, pearson_r, p_value), egfr_csv)

scores <- read_csv(score_pairs_csv, show_col_types = FALSE)
write_csv(scores %>% mutate(pearson_r = check$score_cross_run_r), scores_csv)

loading_r <- read_csv(loading_correlations_csv, show_col_types = FALSE)
read_loadings <- function(path, factor, value) {
  read_csv(path, show_col_types = FALSE) %>%
    filter(view == scatter_view, Factor == factor) %>%
    transmute(variable, !!value := Loading)
}
loadings <- read_loadings(base_loadings_csv, "Factor1", "base") %>%
  inner_join(read_loadings(loadings_csv, check$new_factor, "new") %>% mutate(new = new * orientation), by = "variable")
view_r <- loading_r %>% filter(view == scatter_view)
write_csv(loadings %>% transmute(view = scatter_view, gene = variable, loading_with_controls = base,
                                 loading_without_controls = new, pearson_r = view_r$loading_r), loadings_out_csv)

r2 <- read_csv(r2_csv, show_col_types = FALSE) %>% filter(Factor == "Factor1") %>% arrange(R2)
write_csv(loading_r %>% left_join(r2 %>% transmute(view = View, factor1_r2_with_controls = R2), by = "view") %>%
            mutate(row_order = match(view, rev(r2$View))), views_csv)
