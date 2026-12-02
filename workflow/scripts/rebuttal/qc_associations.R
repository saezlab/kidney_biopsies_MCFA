# Pearson correlation between MCFA factor scores and per-sample QC metrics, laid out like
# MCFA/metadata_associations.R (Factor, Metadata, Correlation, P_value, Adjusted_P_value,
# annotation). Each QC table has a Sample column plus one column per metric (non-numeric
# columns are not tested); BH correction runs over all factor x QC metric tests.
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  qc_paths <- unlist(snakemake@input[["qc"]])
  csv_path <- snakemake@output[["csv"]]
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  qc_paths <- c("results/rebuttal/soupx_rho_by_sample.csv",
                "results/rebuttal/other_factors/cellranger_qc_by_sample.csv")
  csv_path <- "results/rebuttal/other_factors/qc_pearson_correlations.csv"
}

qc <- Reduce(function(a, b) dplyr::full_join(a, b, by = "Sample"), lapply(qc_paths, read.csv))
df <- read.csv(factors_obs_path) %>%
  dplyr::select(Sample, dplyr::matches("^Factor[0-9]+$")) %>%
  dplyr::inner_join(qc, by = "Sample")

factors <- grep("^Factor[0-9]+$", names(df), value = TRUE)
metrics <- setdiff(names(qc)[vapply(qc, is.numeric, logical(1))], "Sample")

results <- expand.grid(Factor = factors, Metadata = metrics, stringsAsFactors = FALSE)
tests <- Map(function(f, m) cor.test(df[[f]], df[[m]], method = "pearson"), results$Factor, results$Metadata)
results$Correlation <- vapply(tests, function(t) unname(t$estimate), numeric(1))
results$P_value <- vapply(tests, function(t) t$p.value, numeric(1))
results$Adjusted_P_value <- p.adjust(results$P_value, method = "fdr")
results$annotation <- ifelse(results$Adjusted_P_value < 0.05, "*", "")

write.csv(results, csv_path, row.names = FALSE)
