if (exists("snakemake")) {
  rds <- snakemake@input[["rds"]]
  metadata <- snakemake@input[["metadata"]]
  annotations <- snakemake@input[["annotations"]]
  markers <- snakemake@input[["markers"]]
  csv <- snakemake@output[["csv"]]
  markers_csv <- snakemake@output[["markers_csv"]]
} else {
  rds <- "results/seurat/subset_high_quality/sct_harmony.rds"
  metadata <- "results/seurat/subset_high_quality/metadata.csv"
  annotations <- "config/RNA_level1_annotations.csv"
  markers <- "results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
  csv <- "results/rebuttal/expression.csv"
  markers_csv <- "results/rebuttal/dpt_markers.csv"
}
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(readr)})
identity_genes <- c("LRP2", "CUBN", "SLC5A12", "SLC22A6", "SLC22A7", "TPM1", "ITGB8", "PROM1", "SPP1", "CD24", "CIRBP")
m <- read_csv(markers, show_col_types = FALSE) %>%
  filter(cluster == "dPT", is.finite(p_val_adj), p_val_adj < 0.05, avg_log2FC > 0) %>%
  arrange(desc(avg_log2FC), gene) %>% distinct(gene, .keep_all = TRUE) %>% slice_head(n = 10)
stopifnot(nrow(m) == 10)
m$rank <- seq_len(nrow(m))
a <- read.csv(annotations, check.names = FALSE)
md <- read_csv(metadata, show_col_types = FALSE)
stopifnot(!anyDuplicated(a[["SCT_snn_res.0.6"]]), !anyDuplicated(md$cellid))
message("Reading Seurat object once")
obj <- readRDS(rds)
stopifnot(setequal(colnames(obj), md$cellid))
md <- md[match(colnames(obj), md$cellid), ]
stopifnot(all(as.character(obj$SCT_snn_res.0.6) == as.character(md$SCT_snn_res.0.6)))
groups <- a$level2[match(md$SCT_snn_res.0.6, a[["SCT_snn_res.0.6"]])]
keep <- !is.na(groups) & nzchar(groups)
genes <- unique(c(identity_genes, m$gene))
stopifnot("SCT" %in% Assays(obj), all(genes %in% rownames(obj[["SCT"]])))
assay <- obj[["SCT"]]
data_layers <- grep("^data($|[.])", Layers(assay, search = NA), value = TRUE)
message("SCT data layers: ", paste(data_layers, collapse = ", "))
if (length(data_layers) > 1L) {
  assay <- JoinLayers(assay, layers = data_layers, new = "data")
  data_layers <- "data"
}
stopifnot(length(data_layers) == 1L)
x <- LayerData(assay, layer = data_layers)[genes, colnames(obj)[keep], drop = FALSE]
groups <- groups[keep]
# As Seurat DotPlot, without its cap: average expm1(data), then scale log1p averages per gene.
expression <- bind_rows(lapply(sort(unique(groups)), function(g) {
  z <- x[, groups == g, drop = FALSE]
  data.frame(gene = genes, level2 = g, n = ncol(z),
             avg_exp = Matrix::rowMeans(expm1(z)), pct_exp = 100 * Matrix::rowMeans(z > 0))
})) %>% group_by(gene) %>% mutate(avg_exp_scaled = as.numeric(scale(log1p(avg_exp)))) %>% ungroup()
expression <- bind_rows(
  expression %>% filter(gene %in% identity_genes) %>% mutate(panel = "A", gene_order = match(gene, identity_genes)),
  expression %>% filter(gene %in% m$gene) %>% mutate(panel = "B", gene_order = match(gene, m$gene))
)
stopifnot(all(is.finite(expression$avg_exp_scaled)))
write_csv(expression, csv)
write_csv(m, markers_csv)
