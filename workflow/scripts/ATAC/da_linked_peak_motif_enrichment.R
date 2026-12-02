# Motif enrichment in DA peaks linked to a DE gene of the same direction, with ArchR Promoter peaks linked
# to their nearestGene.
# Foreground: aPT-open peaks linked to an aPT-up gene, and PT-open peaks linked to a PT-up gene.
# Background: tested promoter peaks linked to a gene tested in the DE.
# Hypergeometric test as in pt_apt_da_motif_enrichment.R (BH across motifs); each result is saved as a
# one-column SummarizedExperiment with ArchR's assay names, read by 2f_PT_aPT_da_motifs.R.
if (exists("snakemake")) {
  motif_matches_rds <- snakemake@input[["motif_matches"]]
  da_csv <- snakemake@input[["csv"]]
  de_csv <- snakemake@input[["de_csv"]]
  alignment_script <- snakemake@input[["alignment_script"]]
  apt_rds <- snakemake@output[["apt_rds"]]
  pt_rds <- snakemake@output[["pt_rds"]]
  peaks_csv <- snakemake@output[["csv"]]
} else {
  motif_matches_rds <- "results/ATAC/motif_matches.rds"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  de_csv <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
  alignment_script <- "workflow/scripts/ATAC/align_peak_rows.R"
  apt_rds <- "results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_aPT_open.rds"
  pt_rds <- "results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_PT_open.rds"
  peaks_csv <- "results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_peaks.csv"
}

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})
source(alignment_script)

# Peak-to-gene links of all tested peaks, restricted to DE-tested genes
da <- fread(da_csv, select = c("peak", "peakType", "nearestGene", "direction"))
de <- fread(de_csv, select = c("gene", "direction"))
setnames(de, "direction", "de_direction")
links <- da[peakType == "Promoter", .(peak, gene = nearestGene)]
links <- unique(merge(links, de, by = "gene"))

# Background: linkable peaks. Foreground: DA peaks linked to a DE gene of the same direction.
peaks <- links[, .(genes = paste(sort(unique(gene)), collapse = ";"),
                   apt_up_genes = paste(sort(unique(gene[de_direction == "aPT-up"])), collapse = ";"),
                   pt_up_genes = paste(sort(unique(gene[de_direction == "PT-up"])), collapse = ";")), by = peak]
peaks <- merge(peaks, da[, .(peak, direction)], by = "peak")
peaks[, set := fifelse(direction == "aPT-open" & nzchar(apt_up_genes), "aPT-open linked to aPT-up",
                fifelse(direction == "PT-open" & nzchar(pt_up_genes), "PT-open linked to PT-up", "background only"))]
fwrite(peaks, peaks_csv)
print(peaks[, .N, by = set])

matches <- readRDS(motif_matches_rds)
match_ids <- peak_coordinate_ids(rowRanges(matches), "Motif matches")
matches <- assay(matches, "matches")
index <- match(peaks$peak, match_ids)
matches <- matches[index, , drop = FALSE]
cat("promoter: ", nrow(matches), " linkable peaks x ", ncol(matches), " motifs\n", sep = "")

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

saveRDS(enrichment(peaks$set == "aPT-open linked to aPT-up", "aPT-open"), apt_rds)
saveRDS(enrichment(peaks$set == "PT-open linked to PT-up", "PT-open"), pt_rds)
