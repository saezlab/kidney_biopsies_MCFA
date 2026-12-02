# Source data for Supplementary Fig 26c: per view (rows, in descending full-model Factor 1 R2) and disease refit
# (one disease plus the controls), the Pearson r of the matched refit factor's loadings with full-model Factor 1,
# and the full-model Factor 1 R2 of the view (bars).
if (exists("snakemake")) {
  r2_csv <- snakemake@input[["r2"]]
  factors_csvs <- unlist(snakemake@input[["factors"]])
  loading_csvs <- unlist(snakemake@input[["loading_correlations"]])
  labels <- unlist(snakemake@params[["labels"]])
  csv_out <- snakemake@output[["csv"]]
} else {
  refits <- c("MN", "IgAN", "FSGS", "DN", "TIN")
  r2_csv <- "results/rebuttal/disease_refits_union/full_model/r2_total.csv"
  factors_csvs <- sprintf("results/rebuttal/disease_refits_union/%s_control_factors.csv", refits)
  loading_csvs <- sprintf("results/rebuttal/disease_refits_union/%s_control_loading_correlations.csv", refits)
  labels <- refits
  csv_out <- "results/figures/SupplementaryFigure26/SuppFig26c_refit_overview.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

r2 <- read_csv(r2_csv, show_col_types = FALSE) %>% filter(Factor == "Factor1") %>% arrange(desc(R2))
views <- r2$View

read_model <- function(i) {
  m <- read_csv(factors_csvs[i], show_col_types = FALSE) %>% filter(matched)
  l <- read_csv(loading_csvs[i], show_col_types = FALSE)
  tibble(refit = labels[i], refit_factor = m$factor, view = views, loading_r = setNames(l$loading_r, l$view)[views])
}
out <- bind_rows(lapply(seq_along(factors_csvs), read_model)) %>%
  left_join(r2 %>% transmute(view = View, full_model_factor1_r2 = R2), by = "view") %>%
  mutate(row_order = match(view, views), column_order = match(refit, labels))
write_csv(out, csv_out)

