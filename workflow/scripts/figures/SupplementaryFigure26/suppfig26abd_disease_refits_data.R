# Source data for Supplementary Fig 26a, b, d: Factor 1 in five-factor MCFA refits on one disease plus the controls,
# the factor matched to full-model Factor 1 (compare_disease_refit_union) sign-aligned to it:
#   a: similarity (score r x loading r) of every refit factor to every full-model factor, with each refit factor's
#      mean R2 (bars)
#   b: per refit and sample, the matched factor's score and the full-model Factor 1 score (Pearson r), with group
#      and eGFR at biopsy
#   d: per refit and view, the matched factor's R2 and its loading r with full-model Factor 1
if (exists("snakemake")) {
  factors_obs_csvs <- snakemake@input[["factors_obs"]]
  factors_csvs <- snakemake@input[["factors"]]
  loading_correlations_csvs <- snakemake@input[["loading_correlations"]]
  base_factors_obs_csv <- snakemake@input[["base_factors_obs"]]
  refit_r2_csvs <- snakemake@input[["refit_r2"]]
  similarity_csv <- snakemake@input[["similarity"]]
  refits <- snakemake@params[["refits"]]
  similarity_out <- snakemake@output[["similarity_csv"]]
  scores_out <- snakemake@output[["scores_csv"]]
  r2_out <- snakemake@output[["r2_csv"]]
} else {
  refits <- c("MN", "IgAN", "FSGS", "DN", "TIN")
  U <- "results/rebuttal/disease_refits_union"
  factors_obs_csvs <- sprintf("results/MCFA/factors_obs~hvgsub~5~exclude-%s_control.csv", refits)
  factors_csvs <- sprintf("%s/%s_control_factors.csv", U, refits)
  loading_correlations_csvs <- sprintf("%s/%s_control_loading_correlations.csv", U, refits)
  base_factors_obs_csv <- file.path(U, "full_model/factors_obs.csv")
  refit_r2_csvs <- sprintf("results/MCFA/r2_total~hvgsub~5~exclude-%s_control.csv", refits)
  similarity_csv <- file.path(U, "factor_similarity.csv")
  d <- "results/figures/SupplementaryFigure26/"
  similarity_out <- paste0(d, "SuppFig26a_factor_similarity.csv")
  scores_out <- paste0(d, "SuppFig26b_factor1_scores.csv")
  r2_out <- paste0(d, "SuppFig26d_r2_vs_loading_r.csv")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
control_group <- function(disease) ifelse(disease %in% c("control", "control_AKI"), "Control", "Disease biopsy")
view_colours <- c(PT = "#C05A3A", TAL = "#C2B35A", DCT = "#3F8D3A", CNT_PC = "#6BD868", IC = "#3D8F93",
                  Stromal = "#7C55A5", EC = "#5E8FBA", Immune = "#C83FA8", POD = "#D8908C", PEC = "#E8B1AA")

# Matched factor and its orientation in each refit
matched <- bind_rows(lapply(seq_along(refits), function(i) {
  read_csv(factors_csvs[i], show_col_types = FALSE) %>%
    filter(matched) %>%
    transmute(refit = refits[i], new_factor = factor, orientation = if_else(sign_flipped, -1, 1), score_r)
}))
similarity <- read_csv(similarity_csv, show_col_types = FALSE)

base <- read_csv(base_factors_obs_csv, show_col_types = FALSE) %>% transmute(Sample, base_score = Factor1)
refit_obs <- bind_rows(lapply(seq_along(refits), function(i) {
  m <- matched[i, ]
  read_csv(factors_obs_csvs[i], show_col_types = FALSE) %>%
    transmute(refit = refits[i], Sample, score = .data[[m$new_factor]] * m$orientation,
              egfr = egfr_at_biopsy_final, group = control_group(disease))
})) %>%
  inner_join(base, by = "Sample")

loading_r <- bind_rows(lapply(seq_along(refits), function(i) {
  read_csv(loading_correlations_csvs[i], show_col_types = FALSE) %>% mutate(refit = refits[i])
}))
r2_share <- bind_rows(lapply(seq_along(refits), function(i) {
  read_csv(refit_r2_csvs[i], show_col_types = FALSE) %>%
    filter(Factor == matched$new_factor[i]) %>%
    transmute(refit = refits[i], view = View, R2)
}))
share_points <- loading_r %>%
  select(refit, view, loading_r) %>%
  inner_join(r2_share, by = c("refit", "view")) %>%
  mutate(view = factor(view, levels = names(view_colours)))
write_csv(similarity, similarity_out)
write_csv(refit_obs %>% left_join(matched %>% select(refit, matched_factor = new_factor, score_r), by = "refit") %>%
            select(refit, matched_factor, Sample, base_score, score, group, egfr, score_r), scores_out)
write_csv(share_points %>% mutate(view = as.character(view)) %>%
            left_join(matched %>% select(refit, matched_factor = new_factor), by = "refit"), r2_out)
