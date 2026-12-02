# Source data for Supplementary Fig 4g: the Factor 4 loadings shared across views (top 5 most positive and most
# negative genes by mean loading over the views a gene is in, at least 5 views), per gene and view the loading
# (dot colour) and mean log1p expression (centering mean, dot size), with the gene class (GENCODE antisense lncRNA,
# ribosomal protein, GO nuclear speck) and the gene's row from the top.
if (exists("snakemake")) {
  loadings_csv <- snakemake@input[["loadings"]]
  classes_csv <- snakemake@input[["classes"]]
  centering_means_csv <- snakemake@input[["centering_means"]]
  centering_group <- snakemake@params[["centering_group"]]
  factor_name <- snakemake@params[["factor"]]
  views <- unlist(snakemake@params[["views"]])
  top_n <- as.integer(snakemake@params[["top_n"]])
  min_views <- as.integer(snakemake@params[["min_views"]])
  csv_out <- snakemake@output[["csv"]]
} else {
  loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  classes_csv <- "results/rebuttal/other_factors/gene_classes.csv"
  centering_means_csv <- "results/MCFA/centering_means~hvg~5.csv"
  centering_group <- "group1"
  factor_name <- "Factor4"
  views <- c("POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune")
  top_n <- 5L
  min_views <- 5L
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
class_colours <- c("Nuclear speck (GO)" = "#CC79A7", "Antisense lncRNA" = "#E69F00",
                   "Ribosomal protein" = "#009E73", "Other" = "grey80")

classes <- read_csv(classes_csv, show_col_types = FALSE) %>% select(gene, class)
loadings <- read_csv(loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == factor_name, view %in% views) %>%
  transmute(view, gene = sub("^[^:]+:", "", variable), Loading)
means <- read_csv(centering_means_csv, show_col_types = FALSE) %>%
  filter(group == centering_group, view %in% views) %>%
  transmute(view, gene = sub("^[^:]+:", "", variable), centering_mean)

shared <- loadings %>%
  group_by(gene) %>%
  summarise(mean_loading = mean(Loading), n_views = n(), .groups = "drop") %>%
  filter(n_views >= min_views)
genes <- c(slice_max(shared, mean_loading, n = top_n)$gene,
           rev(slice_min(shared, mean_loading, n = top_n)$gene))

plot_df <- loadings %>%
  filter(gene %in% genes) %>%
  left_join(means, by = c("view", "gene")) %>%
  mutate(gene = factor(gene, levels = rev(genes)), view = factor(view, levels = views))
gene_class <- classes %>%
  filter(gene %in% genes) %>%
  mutate(gene = factor(gene, levels = rev(genes)), class = factor(class, levels = names(class_colours)))

write_csv(plot_df %>% mutate(gene_row = match(as.character(gene), genes), gene = as.character(gene),
                             view = as.character(view)) %>%
            left_join(gene_class %>% transmute(gene = as.character(gene), class = as.character(class)),
                      by = "gene") %>%
            select(gene, gene_row, class, view, Loading, centering_mean), csv_out)
