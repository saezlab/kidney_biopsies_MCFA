# One row per factor: variance explained per view and the strongest clinical,
# condition and composition associations (BH-adjusted p < 0.05).
library(magrittr)

if (exists("snakemake")) {
  r2_path <- snakemake@input[["r2"]]
  pearson_path <- snakemake@input[["pearson"]]
  anova_path <- snakemake@input[["anova"]]
  clr_path <- snakemake@input[["clr"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  r2_path <- "results/MCFA/r2_total~hvg~5.csv"
  pearson_path <- "results/MCFA/metadata_pearson_correlations.csv"
  anova_path <- "results/MCFA/metadata_anova.csv"
  clr_path <- "results/MCFA/clr_pearson_correlations.csv"
  csv_path <- "results/rebuttal/factor_overview.csv"
}

r2 <- read.csv(r2_path) %>% dplyr::filter(Factor != "All")

format_hits <- function(df, value_col, digits = 2) {
  df %>%
    dplyr::filter(Adjusted_P_value < 0.05) %>%
    dplyr::group_by(Factor) %>%
    dplyr::arrange(Adjusted_P_value, .by_group = TRUE) %>%
    dplyr::summarise(hits = paste0(Metadata, " (", round(.data[[value_col]], digits),
                                   ", adj. P = ", signif(Adjusted_P_value, 2), ")", collapse = "; "),
                     .groups = "drop")
}

overview <- r2 %>%
  dplyr::group_by(Factor) %>%
  dplyr::summarise(
    mean_r2_percent = mean(R2),
    top_views = paste0(head(View[order(-R2)], 4), " (", round(head(sort(R2, decreasing = TRUE), 4), 1), "%)", collapse = "; "),
    .groups = "drop"
  ) %>%
  dplyr::left_join(format_hits(read.csv(pearson_path), "Correlation") %>% dplyr::rename(clinical_pearson = hits), by = "Factor") %>%
  dplyr::left_join(format_hits(read.csv(anova_path), "F_statistic", 1) %>% dplyr::rename(categorical_anova_F = hits), by = "Factor") %>%
  dplyr::left_join(format_hits(read.csv(clr_path) %>% dplyr::mutate(Metadata = sub("_clr$", "", Metadata)), "Correlation") %>%
                     dplyr::rename(composition_pearson = hits), by = "Factor")

write.csv(overview, csv_path, row.names = FALSE)
