# Motif enrichment in aPT-open and PT-open pseudobulk DA peaks against all tested peaks as background.
# Hypergeometric test as in ArchR:::.computeEnrichment, but with Benjamini-Hochberg adjustment across
# motifs. Each result is saved as a one-column SummarizedExperiment with ArchR's assay names, so it can
# be read like a peakAnnoEnrichment object.
if (exists("snakemake")) {
  motif_matches_rds <- snakemake@input[["motif_matches"]]
  da_csv <- snakemake@input[["csv"]]
  alignment_script <- snakemake@input[["alignment_script"]]
  apt_rds <- snakemake@output[["apt_rds"]]
  pt_rds <- snakemake@output[["pt_rds"]]
} else {
  motif_matches_rds <- "results/ATAC/motif_matches.rds"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  alignment_script <- "workflow/scripts/ATAC/align_peak_rows.R"
  apt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_aPT_open_motif_enrichment.rds"
  pt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_PT_open_motif_enrichment.rds"
}

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})
source(alignment_script)

matches <- readRDS(motif_matches_rds)
match_ids <- peak_coordinate_ids(rowRanges(matches), "Motif matches")
matches <- assay(matches, "matches")

da <- fread(da_csv, select = c("peak", "direction"))
index <- match(da$peak, match_ids)
matches <- matches[index, , drop = FALSE]
cat(nrow(matches), " tested peaks x ", ncol(matches), " motifs\n", sep = "")

# BH-adjusted -log10 P from -log10 P, without leaving log space
bh_mlog10 <- function(mlog10p) {
  n <- length(mlog10p)
  o <- order(mlog10p, decreasing = TRUE)
  scaled <- mlog10p[o] - log10(n / seq_len(n))
  out <- numeric(n)
  out[o] <- rev(cummax(rev(scaled)))
  pmax(out, 0)
}

enrichment <- function(compare, label) {
  compare_total <- Matrix::colSums(matches[compare, , drop = FALSE])
  background_total <- Matrix::colSums(matches)
  out <- data.frame(
    CompareFrequency = compare_total,
    nCompare = sum(compare),
    CompareProportion = compare_total / sum(compare),
    BackgroundFrequency = background_total,
    nBackground = nrow(matches),
    BackgroundProporition = background_total / nrow(matches),
    row.names = colnames(matches)
  )
  out$Enrichment <- out$CompareProportion / out$BackgroundProporition
  out$mlog10p <- -phyper(out$CompareFrequency - 1, out$BackgroundFrequency,
                         out$nBackground - out$BackgroundFrequency, out$nCompare,
                         lower.tail = FALSE, log.p = TRUE) / log(10)
  out$mlog10Padj <- bh_mlog10(out$mlog10p)
  cat(label, ": ", sum(compare), " peaks, ", sum(out$mlog10Padj > -log10(0.05)),
      " motifs at adjusted P < 0.05\n", sep = "")
  SummarizedExperiment(
    assays = lapply(out, function(x) matrix(x, ncol = 1, dimnames = list(rownames(out), label)))
  )
}

saveRDS(enrichment(da$direction == "aPT-open", "aPT-open"), apt_rds)
saveRDS(enrichment(da$direction == "PT-open", "PT-open"), pt_rds)
