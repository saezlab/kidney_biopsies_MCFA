# Source data for Fig 2b,c: classical MDS (2 dimensions, Euclidean distance) of the samples on their
# scaled MCFA factor scores (5-factor hvg model, Factor2 left out), with condition and baseline eGFR.
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
  exclude_factors <- unlist(snakemake@params[["exclude_factors"]])
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_path <- "results/figures/Figure2/Fig2bc_mds.csv"
  exclude_factors <- c("Factor2")
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")

factors_obs <- read.csv(factors_obs_path, row.names = 1)

factors_obs <- factors_obs %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::mutate(Condition = factor(disease, levels = disease_levels, labels = disease_labels))

# Factor2 of the hvg model is driven by a single sample (K68), so it is left out
factor_columns <- setdiff(grep("^Factor[0-9]+$", colnames(factors_obs), value = TRUE), exclude_factors)
message("Factors used: ", paste(factor_columns, collapse = ", "))

mat <- factors_obs %>%
  dplyr::select(sample, dplyr::all_of(factor_columns)) %>%
  tibble::column_to_rownames("sample") %>%
  as.matrix()
data_matrix <- scale(mat)
dist_matrix <- dist(data_matrix, method = "euclidean")
mds_result <- cmdscale(dist_matrix, k = 2)
mds_df <- as.data.frame(mds_result) %>%
  setNames(c("Dim1", "Dim2")) %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::left_join(factors_obs, by = "sample")
message("Samples: ", nrow(mds_df))

readr::write_csv(dplyr::select(mds_df, sample, Dim1, Dim2, Condition, egfr_at_biopsy_final), csv_path)
