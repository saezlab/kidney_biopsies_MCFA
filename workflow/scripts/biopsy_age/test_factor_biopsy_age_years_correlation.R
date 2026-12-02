if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  stats_out <- snakemake@output[["stats"]]
  exclude_conditions <- unlist(snakemake@params[["exclude_conditions"]])
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_column <- if (is.null(snakemake@params[["age_column"]])) "biopsy_age_years" else snakemake@params[["age_column"]]
} else {
  csv_in <- "results/biopsy_age/factors_obs_with_age_bin.csv"
  stats_out <- "results/biopsy_age/factor_age_spearman.csv"
  exclude_conditions <- character(0)
  age_column <- "biopsy_age_years"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

factor_columns <- c("Factor1", "Factor2", "Factor3", "Factor4", "Factor5")

df <- read_csv(csv_in, show_col_types = FALSE)
df <- df %>% filter(!disease %in% exclude_conditions)

stats <- df %>%
  select(all_of(c(age_column, factor_columns))) %>%
  pivot_longer(all_of(factor_columns), names_to = "factor", values_to = "value") %>%
  filter(is.finite(value)) %>%
  group_by(factor) %>%
  group_modify(~ {
    ct <- cor.test(.x[[age_column]], .x$value, method = "spearman", exact = FALSE)
    tibble(n_samples = nrow(.x), rho = unname(ct$estimate), p_value = ct$p.value)
  }) %>%
  ungroup() %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"),
         method = "Spearman; two-sided; asymptotic p")

write_csv(stats, stats_out)
print(stats)
