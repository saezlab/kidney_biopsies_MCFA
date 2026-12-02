# Source data for Fig 2d: associations of the MCFA factors (5-factor hvg model) with clinical metadata
# and cell-type composition, stacked into one table:
#   continuous  - Pearson correlation with continuous metadata
#   categorical - one-way ANOVA F statistic for categorical metadata
#   composition - Pearson correlation with level2 CLR abundances
# annotation marks adjusted P < 0.05. Values copied unchanged from the MCFA association tables.
if (exists("snakemake")) {
  corr_path <- snakemake@input[["pearson"]]
  anova_path <- snakemake@input[["anova"]]
  clr_path <- snakemake@input[["clr"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  corr_path <- "results/MCFA/metadata_pearson_correlations.csv"
  anova_path <- "results/MCFA/metadata_anova.csv"
  clr_path <- "results/MCFA/clr_pearson_correlations.csv"
  csv_path <- "results/figures/Figure2/Fig2d_associations.csv"
}

read_table <- function(path, table) {
  df <- read.csv(path, check.names = FALSE)
  df <- df[, colnames(df) != "", drop = FALSE]  # drop the unnamed row-name column
  cbind(table = table, df)
}
out <- dplyr::bind_rows(read_table(corr_path, "continuous"),
                        read_table(anova_path, "categorical"),
                        read_table(clr_path, "composition"))
# Manuscript name of the level2 state dPT
out$Metadata[out$Metadata == "dPT_clr"] <- "aPT2_clr"
print(table(out$table))
readr::write_csv(out, csv_path, na = "")
