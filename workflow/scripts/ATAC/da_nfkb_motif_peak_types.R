# Genomic context of PT/aPT pseudobulk DA peaks with and without an NF-kB family motif (REL, RELA, RELB,
# NFKB1, NFKB2; ArchR "Motif" matches). One row per direction (aPT-open, PT-open, ns) x NF-kB motif x
# ArchR peakType, with the count and the share within direction x motif; plus the NF-kB motif flag of every
# tested peak.
if (exists("snakemake")) {
  motif_matches_rds <- snakemake@input[["motif_matches"]]
  da_csv <- snakemake@input[["csv"]]
  alignment_script <- snakemake@input[["alignment_script"]]
  out_csv <- snakemake@output[["csv"]]
  peaks_csv <- snakemake@output[["peaks"]]
} else {
  motif_matches_rds <- "results/ATAC/motif_matches.rds"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  alignment_script <- "workflow/scripts/ATAC/align_peak_rows.R"
  out_csv <- "results/ATAC/PT_aPT_DA_nfkb_motif_peak_types.csv"
  peaks_csv <- "results/ATAC/PT_aPT_DA_nfkb_motif_peaks.csv"
}

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})
source(alignment_script)

nfkb_family <- c("REL", "RELA", "RELB", "NFKB1", "NFKB2")

da <- fread(da_csv)[, .(peak, peakType, direction)]

matches <- readRDS(motif_matches_rds)
match_ids <- peak_coordinate_ids(rowRanges(matches), "Motif matches")
motif_names <- sub("_[0-9]+$", "", colnames(matches))
nfkb_cols <- which(motif_names %in% nfkb_family)
index <- match(da$peak, match_ids)
da[, nfkb_motif := Matrix::rowSums(assay(matches, "matches")[index, nfkb_cols, drop = FALSE]) > 0]

fwrite(da[, .(peak, direction, nfkb_motif)], peaks_csv)

out <- da[, .N, by = .(direction, nfkb_motif, peakType)]
out[, pct := 100 * N / sum(N), by = .(direction, nfkb_motif)]
setorder(out, direction, -nfkb_motif, peakType)
fwrite(out, out_csv)
print(out)
