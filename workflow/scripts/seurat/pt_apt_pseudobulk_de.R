# Differential expression of aPT versus PT with limma-voom on donor x state pseudobulks.
# Genes are filtered with edgeR filterByExpr, TMM factors are computed on the kept genes, and the
# model is ~ donor + state, so the state effect is a within-donor comparison. One row per tested gene,
# with a direction call at the given FDR and log2 fold-change cutoffs.
if (exists("snakemake")) {
  counts_path <- snakemake@input[["counts"]]
  samples_path <- snakemake@input[["samples"]]
  out_csv <- snakemake@output[["csv"]]
  fdr_max <- as.numeric(snakemake@params[["fdr_max"]])
  log2fc_min <- as.numeric(snakemake@params[["log2fc_min"]])
} else {
  counts_path <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk/counts.csv.gz"
  samples_path <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk/samples.csv"
  out_csv <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
  fdr_max <- 0.05
  log2fc_min <- 0.5
}

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})

# The image has no R.utils, so the gzipped counts are read through zcat
m <- fread(cmd = paste("zcat", shQuote(counts_path)), nThread = 4)
genes <- m$gene
counts <- as.matrix(m[, -1])
rownames(counts) <- genes
samples <- fread(samples_path)
stopifnot(identical(colnames(counts), samples$pseudobulk))
samples[, `:=`(donor = factor(donor), state = factor(state, levels = c("PT", "aPT")))]
cat(ncol(counts), " pseudobulks from ", nlevels(samples$donor), " donors; ", nrow(counts), " genes\n", sep = "")

design <- model.matrix(~ donor + state, data = samples)
dge <- DGEList(counts)
keep <- filterByExpr(dge, design = design)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
cat("Genes kept by filterByExpr: ", sum(keep), "\n", sep = "")

v <- voom(dge, design)
fit <- eBayes(lmFit(v, design))
cat("df.prior: ", fit$df.prior, "\n", sep = "")
de <- as.data.table(topTable(fit, coef = "stateaPT", number = Inf, sort.by = "none", confint = TRUE),
                    keep.rownames = "gene")
de <- de[, .(gene, logFC, CI.L, CI.R, AveExpr, t, P.Value, adj.P.Val)]
de[, direction := fifelse(adj.P.Val < fdr_max & logFC > log2fc_min, "aPT-up",
                    fifelse(adj.P.Val < fdr_max & logFC < -log2fc_min, "PT-up", "ns"))]
setorder(de, adj.P.Val)
fwrite(de, out_csv)

print(de[, .N, by = direction])
print(de[gene %in% c("VCAM1", "HAVCR1", "SLC34A1", "LRP2"), .(gene, logFC, adj.P.Val, direction)])
