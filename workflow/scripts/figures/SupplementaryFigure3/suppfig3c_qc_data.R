# Source data for Supplementary Fig 3c: nucleus quality metrics per level-2 cell type (rebuttal.smk
# summarize_metadata): n nuclei, mean, quartiles (q1, median, q3) and whisker ends (lower, upper: most extreme
# value within 1.5 x IQR) of UMIs, genes, mitochondrial % and doublet score. dPT is named aPT2.
if (exists("snakemake")) {
  qc_csv <- snakemake@input[["qc"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  qc_csv <- "results/rebuttal/qc.csv"
  csv_out <- "results/figures/SupplementaryFigure3/SuppFig3c_qc.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
qc <- read_csv(qc_csv, show_col_types = FALSE)
qc <- qc %>% mutate(level2 = ifelse(level2 == "dPT", "aPT2", level2))
write_csv(qc, csv_out)
