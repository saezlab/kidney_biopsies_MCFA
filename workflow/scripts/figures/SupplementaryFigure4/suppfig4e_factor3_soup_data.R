# Source data for Supplementary Fig 4e: per view (Immune, EC, POD, Stromal) and gene, the Factor 3 loading, the mean
# SoupX soup fraction over the MCFA samples, the level-1 marker status (FindAllMarkers, adjusted P < 0.05 and
# avg_log2FC > 1) and whether the gene is labelled; in drawing order.
if (exists("snakemake")) {
  loadings_csv <- snakemake@input[["loadings"]]
  soup_csv <- snakemake@input[["soup"]]
  markers_csv <- snakemake@input[["markers"]]
  factor_name <- snakemake@params[["factor"]]
  views <- unlist(snakemake@params[["views"]])
  contamination_gene <- snakemake@params[["contamination_gene"]]
  view_markers <- unlist(snakemake@params[["view_markers"]])
  csv_out <- snakemake@output[["csv"]]
} else {
  loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  soup_csv <- "results/rebuttal/other_factors/soup_profile.csv"
  markers_csv <- "results/seurat/subset_high_quality/markers/findallmarkers_level1.csv"
  factor_name <- "Factor3"
  views <- c("Immune", "EC", "POD", "Stromal")
  contamination_gene <- "LRP2"
  view_markers <- c(Immune = "PTPRC", EC = "CD34", POD = "DDN", Stromal = "C7")
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.csv"
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

MIN_LOG2FC <- 1

soup <- read_csv(soup_csv, show_col_types = FALSE)
df <- read_csv(loadings_csv, show_col_types = FALSE) %>%
  filter(Factor == factor_name, view %in% views) %>%
  transmute(view = factor(view, levels = views), gene = sub("^[^:]+:", "", variable), Loading) %>%
  inner_join(soup %>% select(gene, soup_mean), by = "gene") %>%
  filter(soup_mean > 0)

markers <- read_csv(markers_csv, show_col_types = FALSE) %>%
  filter(p_val_adj < 0.05, avg_log2FC > MIN_LOG2FC) %>%
  distinct(cluster, gene)
df <- df %>%
  mutate(group = case_when(
    paste(view, gene) %in% paste(markers$cluster, markers$gene) ~ "Marker of this cell type",
    gene %in% markers$gene ~ "Marker of another cell type",
    TRUE ~ "Not a marker"))
colours <- c("Marker of this cell type" = "#B2182B", "Marker of another cell type" = "#2166AC",
             "Not a marker" = "grey80")
df <- df %>% mutate(group = factor(group, levels = rev(names(colours)))) %>% arrange(group)


write_csv(df %>% mutate(labelled = gene == contamination_gene | gene == view_markers[as.character(view)]) %>%
            select(view, gene, Loading, soup_mean, group, labelled), csv_out)
