# Source data for Supplementary Fig 3d: per sample, the aPT2 share of all nuclei (dpt_pct) or of PT-lineage nuclei
# (dpt_pct_pt) against biopsy age, SoupX contamination fraction and eGFR, one block per scatter plot, with the
# Spearman n, rho, P and Benjamini-Hochberg adjusted P (across the four all-sample tests) of rebuttal.smk
# (correlations.csv, subset "all samples").
if (exists("snakemake")) {
  samples_csv <- snakemake@input[["samples"]]
  correlations_csv <- snakemake@input[["correlations"]]
  csv_out <- snakemake@output[["csv"]]
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_variable <- if (is.null(snakemake@params[["age_variable"]])) "biopsy_age_years" else snakemake@params[["age_variable"]]
} else {
  samples_csv <- "results/rebuttal/samples.csv"
  correlations_csv <- "results/rebuttal/correlations.csv"
  csv_out <- "results/figures/SupplementaryFigure3/SuppFig3d_associations.csv"
  age_variable <- "biopsy_age_years"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
samples <- read_csv(samples_csv, show_col_types = FALSE)
ct <- read_csv(correlations_csv, show_col_types = FALSE) %>% filter(subset == "all samples")

# Plotted associations, in panel order
associations <- tibble::tribble(
  ~variable, ~measure,
  age_variable, "dpt_pct",
  "global_rho", "dpt_pct",
  "egfr_at_biopsy_final", "dpt_pct",
  "egfr_at_biopsy_final", "dpt_pct_pt"
)
out <- bind_rows(lapply(seq_len(nrow(associations)), function(i) {
  variable <- associations$variable[i]
  measure <- associations$measure[i]
  stats <- ct %>% filter(variable == !!variable, measure == !!measure)
  d <- samples %>% filter(is.finite(.data[[variable]]), is.finite(.data[[measure]]))
  tibble(association = i, sample = d$sample, x_variable = variable, x = d[[variable]],
         y_measure = sub("dpt", "aPT2", measure), y = d[[measure]],
         n = stats$n, rho = stats$rho, p_value = stats$p_value, p_adj = stats$p_adj)
}))
write_csv(out, csv_out)
