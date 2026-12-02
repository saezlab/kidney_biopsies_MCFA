# Source data for Fig 5g: Factor 1 PT enrichment score (ULM activity of the PT Factor 1 loadings) per
# RelA KO bulk RNA-seq replicate after injury; condition NT (non-targeting, "_AA_" replicates) or KO.
if (exists("snakemake")) {
  enrichment_path <- snakemake@input[["enrichment"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  enrichment_path <- "results/RelA_KO/factor1_enrichment.csv"
  csv_path <- "results/figures/Figure5/Fig5g_rela_factor1_score.csv"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
})

df <- readr::read_csv(enrichment_path, show_col_types = FALSE) %>%
  dplyr::rename(replicate = sample) %>%
  dplyr::mutate(condition = ifelse(stringr::str_detect(.data$replicate, "_AA_"), "NT", "KO")) %>%
  dplyr::select(replicate, condition, act, padj)
print(dplyr::count(df, condition))
readr::write_csv(df, csv_path)
