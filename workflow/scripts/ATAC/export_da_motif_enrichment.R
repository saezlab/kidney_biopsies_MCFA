# Supplementary Data table of the motif enrichment in aPT-open and PT-open pseudobulk DA peaks against all tested
# peaks (pt_apt_da_motif_enrichment.R; ArchR peakAnnoEnrichment with the "Motif" matches). One row per direction
# and motif. significant: adjusted P < 0.05, as the asterisks of Figure 2f and RebuttalPeak2Gene f.
if (exists("snakemake")) {
  apt_rds <- snakemake@input[["apt_rds"]]
  pt_rds <- snakemake@input[["pt_rds"]]
  out_csv <- snakemake@output[["csv"]]
} else {
  apt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_aPT_open_motif_enrichment.rds"
  pt_rds <- "results/ATAC/PT_aPT_pseudobulk_DA_PT_open_motif_enrichment.rds"
  out_csv <- "results/ATAC/PT_aPT_pseudobulk_DA_motif_enrichment.csv"
}

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})

read_enrichment <- function(path, direction) {
  se <- readRDS(path)
  value <- function(name) assay(se, name)[, 1]
  data.table(
    direction = direction,
    motif_id = rownames(se),
    motif = sub("_[0-9]+$", "", rownames(se)),
    n_peaks = value("nCompare"),
    peaks_with_motif = value("CompareFrequency"),
    pct_peaks_with_motif = value("CompareProportion"),
    n_tested_peaks = value("nBackground"),
    tested_peaks_with_motif = value("BackgroundFrequency"),
    pct_tested_peaks_with_motif = value("BackgroundProporition"),
    enrichment = value("Enrichment"),
    mlog10p = value("mlog10p"),
    mlog10padj = value("mlog10Padj")
  )
}

out <- rbind(read_enrichment(apt_rds, "aPT-open"), read_enrichment(pt_rds, "PT-open"))
out[, `:=`(p = pmin(10^-mlog10p, 1), padj = pmin(10^-mlog10padj, 1))]
out[, significant := padj < 0.05]
setorder(out, direction, -enrichment)
fwrite(out, out_csv)
print(out[, .(n_motifs = .N, n_significant = sum(significant), n_peaks = unique(n_peaks)), by = direction])
print(out[motif %in% c("REL", "RELA", "RELB", "NFKB1", "NFKB2", "FOSL2", "JUNB", "HNF4A", "HNF4G", "HNF1A", "HNF1B"),
          .(direction, motif, enrichment = round(enrichment, 2), padj = signif(padj, 2))])
