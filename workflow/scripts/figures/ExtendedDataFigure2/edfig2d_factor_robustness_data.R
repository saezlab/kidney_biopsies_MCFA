# Source data for Extended Data Fig 2d: similarity of each factor of the 5-factor model to each factor of
# the models with 3 to 30 factors (results/MCFA/factor_robustness.csv), one row per pair, in plotted
# column order. Factor 30 of the 30-factor model is switched off (all scores 0), so its similarity is NA.
if (exists("snakemake")) {
  robustness_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
  n_factors <- snakemake@params[["n_factors"]]
} else {
  robustness_path <- "results/MCFA/factor_robustness.csv"
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2d_factor_robustness.csv"
  n_factors <- 5
}

mat <- as.matrix(read.csv(robustness_path, row.names = 1, check.names = FALSE))
rows <- paste0(n_factors, "_Factor", seq_len(n_factors))
mat_subset <- mat[rows, , drop = FALSE]
out <- data.frame(
  factor = rep(sub(".*_Factor", "Factor", rows), times = ncol(mat_subset)),
  comparison_model_n_factors = rep(as.integer(sub("_.*", "", colnames(mat_subset))), each = nrow(mat_subset)),
  comparison_factor = rep(sub(".*_", "", colnames(mat_subset)), each = nrow(mat_subset)),
  column_order = rep(seq_len(ncol(mat_subset)), each = nrow(mat_subset)),
  similarity = as.vector(mat_subset)
)
readr::write_csv(out, csv_path)
