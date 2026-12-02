# Source data for Supplementary Fig 3a,b: SCT expression of the two marker panels per level-2 cell type
# (rebuttal.smk summarize_expression): A, PT identity and injury markers; B, top 10 aPT2 markers. Mean log1p
# expression (avg_exp), its z-score per gene across the 16 level-2 types (avg_exp_scaled, dot colour) and % of
# nuclei expressing (pct_exp, dot size). Both panels in one table because they share the colour limits.
# dPT is named aPT2.
if (exists("snakemake")) {
  expression_csv <- snakemake@input[["expression"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  expression_csv <- "results/rebuttal/expression.csv"
  csv_out <- "results/figures/SupplementaryFigure3/SuppFig3ab_markers.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
expression <- read_csv(expression_csv, show_col_types = FALSE)
expression <- expression %>% mutate(level2 = ifelse(level2 == "dPT", "aPT2", level2))
write_csv(expression, csv_out)
