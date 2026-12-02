if (exists("snakemake")) {
  summary_csv <- snakemake@input[["summary"]]
  stats_out <- snakemake@output[["stats"]]
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_column <- if (is.null(snakemake@params[["age_column"]])) "biopsy_age_years" else snakemake@params[["age_column"]]
} else {
  summary_csv <- "results/biopsy_age/rna_qc_by_sample.csv"
  stats_out <- "results/biopsy_age/rna_qc_spearman.csv"
  age_column <- "biopsy_age_years"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

per_sample <- read_csv(summary_csv, show_col_types = FALSE)

stats <- per_sample %>%
  group_by(metric) %>%
  group_modify(~ {
    ct <- cor.test(.x[[age_column]], .x$median, method = "spearman", exact = FALSE)
    tibble(n_samples = nrow(.x), rho = unname(ct$estimate), p_value = ct$p.value)
  }) %>%
  ungroup() %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"),
         method = "Spearman; two-sided; asymptotic p")

write_csv(stats, stats_out)
print(stats)
