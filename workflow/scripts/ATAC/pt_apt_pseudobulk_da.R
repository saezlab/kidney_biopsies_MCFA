# Differential accessibility of aPT (pt_C6) versus PT (pt_C3) with limma-voom on donor x state
# pseudobulks (see pseudobulk_limma.R). One row per tested peak, with the ArchR peak annotation
# and a direction call at the given FDR and log2 fold-change cutoffs.
if (exists("snakemake")) {
  counts_path <- snakemake@input[["counts"]]
  samples_path <- snakemake@input[["samples"]]
  annotation_path <- snakemake@input[["annotation"]]
  limma_script <- snakemake@input[["limma_script"]]
  out_csv <- snakemake@output[["csv"]]
  fdr_max <- as.numeric(snakemake@params[["fdr_max"]])
  log2fc_min <- as.numeric(snakemake@params[["log2fc_min"]])
} else {
  counts_path <- "results/ATAC/PT_aPT_pseudobulk/counts.csv.gz"
  samples_path <- "results/ATAC/PT_aPT_pseudobulk/samples.csv"
  annotation_path <- "results/ATAC/peak_annotation.csv.gz"
  limma_script <- "workflow/scripts/ATAC/pseudobulk_limma.R"
  out_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  fdr_max <- 0.05
  log2fc_min <- 0.5
}

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})
source(limma_script)
set.seed(42)

pb <- read_pseudobulk(counts_path, samples_path)
annotation <- fread_gz(annotation_path)
annotation <- annotation[match(rownames(pb$counts), peak)]
stopifnot(!anyNA(annotation$peak))
cat(ncol(pb$counts), " pseudobulks from ", nlevels(pb$samples$donor), " donors; ",
    nrow(pb$counts), " tested peaks\n", sep = "")

res <- run_pseudobulk_limma(pb$counts, pb$samples, annotation$peakType == "Promoter")
cat("df.prior: ", res$df_prior, "\n", sep = "")

da <- cbind(annotation, res$table[, !"peak"])
da[, direction := call_direction(da, fdr_max, log2fc_min)]
setorder(da, adj.P.Val)
fwrite(da, out_csv)

print(da[, .N, by = direction])
cat("FDR < ", fdr_max, ": ", da[adj.P.Val < fdr_max, .N], " peaks\n", sep = "")
