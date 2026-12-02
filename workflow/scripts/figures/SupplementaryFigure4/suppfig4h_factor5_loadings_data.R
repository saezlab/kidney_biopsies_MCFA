# Source data for Supplementary Fig 4h: Factor 5 loadings of the selected genes (rows, gene_row from the top) in every
# view, with the mean log1p expression (centering mean, dot size).
if (exists("snakemake")) {
  loadings_csv <- snakemake@input[["loadings"]]
  centering_means_csv <- snakemake@input[["centering_means"]]
  factor_name <- snakemake@params[["factor"]]
  genes <- unlist(snakemake@params[["genes"]])
  views <- unlist(snakemake@params[["views"]])
  centering_group <- snakemake@params[["centering_group"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  centering_means_csv <- "results/MCFA/centering_means~hvg~5.csv"
  factor_name <- "Factor5"
  genes <- c("HIF1A", "OSMR", "DDN", "CDH1", "SLC5A12", "UMOD", "LHX1", "SCNN1G", "SLC4A1", "CD34", "C7", "PTPRC")
  views <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  centering_group <- "group1"
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

loadings <- read_csv(loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == factor_name) %>%
  transmute(view, gene = sub("^[^:]+:", "", variable), Loading)
means <- read_csv(centering_means_csv, show_col_types = FALSE) %>%
  filter(group == centering_group) %>%
  transmute(view, gene = sub("^[^:]+:", "", variable), centering_mean)

plot_df <- loadings %>%
  filter(gene %in% genes) %>%
  left_join(means, by = c("view", "gene")) %>%
  mutate(gene = factor(gene, levels = rev(genes)), view = factor(view, levels = views))
write_csv(plot_df %>% mutate(gene_row = match(as.character(gene), genes), gene = as.character(gene),
                             view = as.character(view)) %>% select(gene, gene_row, view, Loading, centering_mean), csv_out)
