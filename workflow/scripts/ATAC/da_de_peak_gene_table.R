# Systematic table of pseudobulk DA peaks linked to pseudobulk DE genes by ArchR promoter assignment (the nearest
# gene of DA peaks of peak type "Promoter", as in da_linked_peak_motif_enrichment.R), one row per peak-gene pair,
# with the DA and DE statistics, the gene's PT Factor 1 loading and the motifs matched in the peak.
# NF-kB candidates: concordant aPT-open / aPT-up pairs with a strong peak and gene (log2FC >= log2fc_min,
# adjusted P < fdr_max) and an NF-kB family motif, ranked by the weaker t-statistic.
# Promoter share: the fraction of aPT-open (PT-open) ArchR promoter peaks whose gene is aPT-up (PT-up), against
# non-DA promoter peaks, over all promoter peaks and over those whose gene was tested in the DE (Fisher's exact test).
if (exists("snakemake")) {
  motif_matches_rds <- snakemake@input[["motif_matches"]]
  da_csv <- snakemake@input[["csv"]]
  de_csv <- snakemake@input[["de_csv"]]
  loadings_csv <- snakemake@input[["loadings"]]
  alignment_script <- snakemake@input[["alignment_script"]]
  out_csv <- snakemake@output[["csv"]]
  candidates_csv <- snakemake@output[["candidates"]]
  share_csv <- snakemake@output[["promoter_share"]]
  log2fc_min <- as.numeric(snakemake@params[["log2fc_min"]])
  fdr_max <- as.numeric(snakemake@params[["fdr_max"]])
  n_top <- as.integer(snakemake@params[["n_top"]])
} else {
  motif_matches_rds <- "results/ATAC/motif_matches.rds"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  de_csv <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
  loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  alignment_script <- "workflow/scripts/ATAC/align_peak_rows.R"
  out_csv <- "results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
  candidates_csv <- "results/ATAC/PT_aPT_DA_linked_genes/nfkb_candidates.csv"
  share_csv <- "results/ATAC/PT_aPT_DA_linked_genes/promoter_peak_de_share.csv"
  log2fc_min <- 1
  fdr_max <- 0.05
  n_top <- 25L
}

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})
source(alignment_script)

nfkb_family <- c("REL", "RELA", "RELB", "NFKB1", "NFKB2")
ap1_pattern <- "^(FOS|FOSB|FOSL1|FOSL2|JUN|JUNB|JUND|JDP2|BATF|BATF3|ATF3)$"

da_all <- fread(da_csv)
de_all <- fread(de_csv)
da <- da_all[direction != "ns", .(peak, chrom, start, end, peakType, distToTSS, nearestGene,
                                  direction, peak_log2FC = logFC, peak_t = t, peak_adjP = adj.P.Val)]
de <- de_all[direction != "ns", .(gene, gene_direction = direction, gene_log2FC = logFC,
                                  gene_t = t, gene_adjP = adj.P.Val)]

# Share of DA promoter peaks at a same-direction DE gene, against non-DA promoter peaks
promoters <- da_all[peakType == "Promoter", .(peak, gene = nearestGene, direction)]
matched_de <- c("aPT-open" = "aPT-up", "PT-open" = "PT-up")
share <- rbindlist(lapply(names(matched_de), function(peak_dir) {
  de_dir <- matched_de[[peak_dir]]
  rbindlist(lapply(c("all promoter peaks", "gene tested in DE"), function(universe) {
    x <- promoters[direction %in% c(peak_dir, "ns")]
    if (universe == "gene tested in DE") x <- x[gene %in% de_all$gene]
    is_da <- x$direction == peak_dir
    at_de <- x$gene %in% de_all[direction == de_dir, gene]
    ft <- fisher.test(table(factor(is_da, c(TRUE, FALSE)), factor(at_de, c(TRUE, FALSE))))
    data.table(peak_direction = peak_dir, de_direction = de_dir, universe = universe,
               n_da = sum(is_da), n_da_at_de = sum(is_da & at_de), pct_da_at_de = 100 * mean(at_de[is_da]),
               n_ns = sum(!is_da), n_ns_at_de = sum(!is_da & at_de), pct_ns_at_de = 100 * mean(at_de[!is_da]),
               odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value)
  }))
}))
fwrite(share, share_csv)
print(share)
loadings <- fread(loadings_csv)[view == "PT" & Factor == "Factor1", .(gene = variable, pt_factor1_loading = Loading)]

# ArchR promoter links of DA peaks; one row per peak-gene pair (link_type "promoter")
links <- unique(da[peakType == "Promoter", .(peak, gene = nearestGene)])
links <- links[!is.na(gene) & nzchar(gene)]
links[, link_type := "promoter"]

tab <- merge(links, da[, !"nearestGene"], by = "peak")
tab <- merge(tab, de, by = "gene")
tab <- merge(tab, loadings, by = "gene", all.x = TRUE)
tab[, concordant := (direction == "aPT-open" & gene_direction == "aPT-up") |
                    (direction == "PT-open" & gene_direction == "PT-up")]

# Motifs matched in each peak
matches <- readRDS(motif_matches_rds)
match_ids <- peak_coordinate_ids(rowRanges(matches), "Motif matches")
matches <- assay(matches, "matches")
peaks <- unique(tab$peak)
index <- match(peaks, match_ids)
stopifnot(!anyNA(index))
m <- as(matches[index, , drop = FALSE], "TsparseMatrix")
motif_names <- sub("_[0-9]+$", "", colnames(matches))
peak_motifs <- data.table(peak = peaks[m@i + 1L], motif = motif_names[m@j + 1L])
peak_motifs <- peak_motifs[, .(
  n_motifs = uniqueN(motif),
  nfkb_motifs = paste(sort(intersect(unique(motif), nfkb_family)), collapse = ";"),
  ap1_motifs = paste(sort(unique(motif[grepl(ap1_pattern, motif)])), collapse = ";"),
  motifs = paste(sort(unique(motif)), collapse = ";")
), by = peak]
tab <- merge(tab, peak_motifs, by = "peak", all.x = TRUE)
tab[is.na(n_motifs), `:=`(n_motifs = 0L, nfkb_motifs = "", ap1_motifs = "", motifs = "")]

setcolorder(tab, c("peak", "chrom", "start", "end", "peakType", "distToTSS", "direction", "peak_log2FC",
                   "peak_t", "peak_adjP", "gene", "gene_direction", "gene_log2FC", "gene_t", "gene_adjP",
                   "pt_factor1_loading", "link_type", "concordant", "nfkb_motifs", "ap1_motifs", "n_motifs", "motifs"))
setorder(tab, -concordant, direction, -peak_t)
fwrite(tab, out_csv)

cat("Peak-gene pairs: ", nrow(tab), "\n", sep = "")
print(tab[, .(pairs = .N, peaks = uniqueN(peak), genes = uniqueN(gene)), by = .(direction, gene_direction)])
print(tab[concordant == TRUE, .(genes = uniqueN(gene), peaks = uniqueN(peak)), by = direction])

candidates <- tab[concordant == TRUE & direction == "aPT-open" & peak_log2FC >= log2fc_min & peak_adjP < fdr_max &
                    gene_log2FC >= log2fc_min & gene_adjP < fdr_max & nzchar(nfkb_motifs)]
candidates[, strength := pmin(peak_t, gene_t)]
setorder(candidates, -strength)
cat("NF-kB candidate pairs passing the cutoffs: ", nrow(candidates), " (", uniqueN(candidates$gene), " genes)\n", sep = "")
fwrite(head(candidates, n_top), candidates_csv)
