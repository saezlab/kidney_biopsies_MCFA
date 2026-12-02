if (exists("snakemake")) {
  similarity_csv <- snakemake@input[["similarity"]]
  factors_csvs <- snakemake@input[["factors"]]
  loading_correlations_csvs <- snakemake@input[["loading_correlations"]]
  refit_r2_csvs <- snakemake@input[["refit_r2"]]
  refits <- snakemake@params[["refits"]]
  thresholds <- unlist(snakemake@params[["r2_thresholds"]])
  matches_out <- snakemake@output[["matches"]]
  views_out <- snakemake@output[["views"]]
  views_summary_out <- snakemake@output[["views_summary"]]
} else {
  refits <- c("MN", "IgAN", "FSGS", "DN", "TIN")
  similarity_csv <- "results/rebuttal/disease_refits/factor_similarity.csv"
  factors_csvs <- sprintf("results/rebuttal/disease_refits/%s_control_factors.csv", refits)
  loading_correlations_csvs <- sprintf("results/rebuttal/disease_refits/%s_control_loading_correlations.csv", refits)
  refit_r2_csvs <- sprintf("results/MCFA/r2_total~hvg~5~exclude-%s_control.csv", refits)
  thresholds <- c(10, 15, 20)
  matches_out <- "results/rebuttal/disease_refits/refit_factor_matches.csv"
  views_out <- "results/rebuttal/disease_refits/matched_factor_views.csv"
  views_summary_out <- "results/rebuttal/disease_refits/matched_factor_views_summary.csv"
}

# Numbers quoted in the R2-09 response, from the outputs behind RebuttalDiseaseRefits:
# (1) for every refit factor, its rank by mean R² across views and its best full-model match (largest
#     |similarity| in factor_similarity.csv), flagging the factor matched to full-model Factor 1;
# (2) per refit and view, the matched factor's R² and its loading r with full-model Factor 1 (panel d);
# (3) for each R² threshold, the number of view x refit cells at or above it and their minimum loading r.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

similarity <- read_csv(similarity_csv, show_col_types = FALSE)
matched <- bind_rows(lapply(seq_along(refits), function(i) {
  read_csv(factors_csvs[i], show_col_types = FALSE) %>% filter(matched) %>% transmute(refit = refits[i], factor)
}))

matches <- similarity %>%
  group_by(refit, refit_factor) %>%
  slice_max(abs(similarity), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  group_by(refit) %>%
  mutate(r2_rank = rank(-refit_mean_r2, ties.method = "first")) %>%
  ungroup() %>%
  left_join(matched %>% transmute(refit, refit_factor = factor, factor1_match = TRUE), by = c("refit", "refit_factor")) %>%
  mutate(factor1_match = coalesce(factor1_match, FALSE)) %>%
  transmute(refit, refit_factor, refit_mean_r2, r2_rank, best_full_factor = base_factor, similarity, score_r, loading_r,
            factor1_match) %>%
  arrange(factor(refit, levels = refits), r2_rank)

views <- bind_rows(lapply(seq_along(refits), function(i) {
  f <- matched$factor[i]
  lc <- read_csv(loading_correlations_csvs[i], show_col_types = FALSE) %>% filter(Factor == f)
  r2 <- read_csv(refit_r2_csvs[i], show_col_types = FALSE) %>% filter(Factor == f) %>% transmute(view = View, R2)
  lc %>% transmute(view, loading_r) %>% inner_join(r2, by = "view") %>%
    mutate(refit = refits[i], refit_factor = f, .before = 1)
}))
views_summary <- bind_rows(lapply(thresholds, function(t) {
  x <- views %>% filter(R2 >= t)
  tibble(r2_threshold = t, n_cells = nrow(x), n_total = nrow(views), min_loading_r = min(x$loading_r))
}))

write_csv(matches, matches_out)
write_csv(views, views_out)
write_csv(views_summary, views_summary_out)
print(matches, n = Inf)
print(views_summary)
