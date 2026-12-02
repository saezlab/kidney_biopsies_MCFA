# Browser track of one gene from the DA-DE peak-gene table: pseudobulk-normalised accessibility of PT (pt_C3)
# and aPT (pt_C6), DA peaks (pseudobulk DA calls), NF-kB family motif positions, the tested peaks linked to the gene
# by ArchR promoter assignment (as in da_linked_peak_motif_enrichment.R; always drawn, also when empty), and the
# gene track. The DA peaks linked to the gene and concordant with its DE direction (peak-gene table) are highlighted.
# params definitions: which peak-gene definitions to draw and highlight (only "ArchR promoter").
if (exists("snakemake")) {
  project_path <- snakemake@input[["project_path"]]
  da_csv <- snakemake@input[["csv"]]
  table_csv <- snakemake@input[["peak_gene_table"]]
  definition_names <- if (is.null(snakemake@params[["definitions"]])) "ArchR promoter" else
    unlist(snakemake@params[["definitions"]])
  plot_path <- snakemake@output[["plot"]]
  out_csv <- snakemake@output[["csv"]]
  # Optional: the normalised accessibility drawn in the coverage track, per tile and group
  coverage_csv <- snakemake@output[["coverage_csv"]]
  gene <- if (is.null(snakemake@params[["gene"]])) snakemake@wildcards[["gene"]] else snakemake@params[["gene"]]
  flank <- as.integer(snakemake@params[["flank"]])
  max_width <- as.integer(snakemake@params[["max_width"]])
  threads <- snakemake@threads
  width_cm <- if (is.null(snakemake@params[["width"]])) 17 else snakemake@params[["width"]]
  height_cm <- if (is.null(snakemake@params[["height"]])) 10 else snakemake@params[["height"]]
} else {
  gene <- "RHEX"
  project_path <- "data/ATAC/proj_peaks2_clean"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  table_csv <- "results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
  definition_names <- "ArchR promoter"
  plot_path <- sprintf("plots/ATAC/PT_aPT_DA_linked_genes/browser_%s.pdf", gene)
  out_csv <- sprintf("results/ATAC/PT_aPT_DA_linked_genes/browser_%s_peaks.csv", gene)
  coverage_csv <- NULL
  flank <- 10000L
  max_width <- 100000L
  threads <- 1L
  width_cm <- 17
  height_cm <- 10
}

suppressPackageStartupMessages({
  library(ArchR)
  library(data.table)
})
nfkb_family <- c("REL", "RELA", "RELB", "NFKB1", "NFKB2")

addArchRGenome("hg38")
addArchRThreads(threads = max(1L, as.integer(threads)))
proj <- loadArchRProject(path = project_path, showLogo = FALSE)

genes <- getGeneAnnotation(proj)$genes
gr <- genes[which(genes$symbol == gene)]
stopifnot(length(gr) == 1L)
target <- gene
# link_type values of the peak-gene table for each definition
link_type_of <- c("ArchR promoter" = "promoter")
unknown <- setdiff(definition_names, names(link_type_of))
if (length(unknown)) stop("Unknown definitions: ", paste(unknown, collapse = ", "), call. = FALSE)
linked <- fread(table_csv)[gene == target & concordant == TRUE]
# Highlight only peaks linked by a drawn definition
linked <- linked[vapply(strsplit(link_type, ";"), function(t) any(t %in% link_type_of[definition_names]), logical(1))]
if (nrow(linked) == 0L) stop("No concordant peaks linked to ", target, " by ", paste(definition_names, collapse = ", "),
                             call. = FALSE)
linked_peaks <- unique(linked[, .(peak, chrom, start, end)])

# Tested peaks linked to the gene under each definition
tested <- fread(da_csv)
definitions <- list()
if ("ArchR promoter" %in% definition_names) {
  definitions[["ArchR promoter"]] <- tested[peakType == "Promoter" & nearestGene == target, peak]
}
all_linked <- tested[peak %in% unlist(definitions)]
print(sapply(definitions, length))

# Region: gene body plus flanks, extended to cover all its linked peaks; for genes too long to show at peak
# resolution (wider than max_width), the linked peaks plus flanks instead
chrom <- as.character(seqnames(gr))
region <- GRanges(chrom, IRanges(min(start(gr), all_linked$start) - flank, max(end(gr), all_linked$end) + flank))
if (width(region) > max_width) {
  region <- GRanges(chrom, IRanges(min(all_linked$start) - flank, max(all_linked$end) + flank))
}
cat(gene, ": region ", as.character(region), " (", width(region), " bp)\n", sep = "")

# Peaks in the region with their pseudobulk DA call
da <- tested[chrom == as.character(seqnames(region)) & end >= start(region) & start <= end(region)]
to_gr <- function(x) GRanges(x$chrom, IRanges(x$start, x$end))

# NF-kB family motif positions inside tested peaks of the region
positions <- getPositions(proj, name = "Motif")
nfkb_ids <- names(positions)[sub("_[0-9]+$", "", names(positions)) %in% nfkb_family]
motif_hits <- unlist(GRangesList(lapply(nfkb_ids, function(id) {
  p <- subsetByOverlaps(positions[[id]], to_gr(da))
  if (length(p)) mcols(p) <- DataFrame(motif = sub("_[0-9]+$", "", id)) else mcols(p) <- DataFrame(motif = character())
  p
})))

# Motif sites (~10 bp) are invisible at locus scale, so the track marks the peaks that contain one
nfkb_peaks <- subsetByOverlaps(to_gr(da), motif_hits)
features <- GRangesList(list(
  "aPT-open" = to_gr(da[direction == "aPT-open"]), "PT-open" = to_gr(da[direction == "PT-open"]),
  "NF-kB motif" = nfkb_peaks
))
features <- c(features[lengths(features) > 0], GRangesList(lapply(definitions, function(ids) to_gr(tested[peak %in% ids]))))

labels <- c(pt_C3 = "PT", pt_C6 = "aPT")
proj$browser_group <- unname(labels[as.character(proj$cluster)])
counts <- table(factor(as.character(proj$cluster), levels = names(labels)))
stopifnot(all(counts >= 25))

# plotBrowserTrack does not pass labelSize to its gene track, whose default prints gene names below 7 pt
gene_tracks <- ArchR:::.geneTracks
formals(gene_tracks)$labelSize <- 7 / ggplot2::.pt
assignInNamespace(".geneTracks", gene_tracks, ns = "ArchR")
# Nor baseSize to its feature track, whose row labels default to 9 pt, nor a palette, so colours would shift
# with the rows present
feature_tracks <- ArchR:::.featureTracks
formals(feature_tracks)$baseSize <- 7
formals(feature_tracks)$pal <- c("aPT-open" = "#D55E00", "PT-open" = "#0072B2", "NF-kB motif" = "#7E1E9C",
                                 "ArchR promoter" = "#272E6A")
assignInNamespace(".featureTracks", feature_tracks, ns = "ArchR")
# Its coverage axis title is longer than the coverage panel; replace it with a short one. Its plot title is
# baseSize + 1 (8 pt); set it to 7 pt
bulk_tracks <- ArchR:::.bulkTracks
coverage_data <- NULL
assignInNamespace(".bulkTracks", function(...) {
  g <- bulk_tracks(...)
  coverage_data <<- g$data  # what the coverage track draws, kept for the source data
  g + ggplot2::ylab("Normalised ATAC\nsignal (ReadsInTSS)") +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 7))
}, ns = "ArchR")

p <- plotBrowserTrack(
  ArchRProj = proj, region = region, groupBy = "browser_group", useGroups = unname(labels),
  plotSummary = c("bulkTrack", "featureTrack", "geneTrack"), sizes = c(4, 4, 2),
  features = features,
  highlight = to_gr(linked_peaks), highlightFill = "goldenrod",
  tileSize = 100L, maxCells = as.integer(max(counts)), normMethod = "ReadsInTSS",
  pal = setNames(c("#0072B2", "#D55E00"), unname(labels)), baseSize = 7, facetbaseSize = 7,
  title = sprintf("| gold: DA peaks linked to %s", gene)
)
grDevices::pdf(plot_path, width = width_cm / 2.54, height = height_cm / 2.54)
grid::grid.newpage()
grid::grid.draw(p)
invisible(grDevices::dev.off())

# Peaks shown, with DA statistics, NF-kB motifs and whether they are linked to the gene
hits <- data.table(peak = da$peak[subjectHits(findOverlaps(motif_hits, to_gr(da)))], motif = motif_hits$motif)
hits <- hits[, .(nfkb_motifs = paste(sort(unique(motif)), collapse = ";")), by = peak]
shown <- merge(da[, .(peak, chrom, start, end, peakType, nearestGene, logFC, adj.P.Val, direction)], hits,
               by = "peak", all.x = TRUE)
shown[, linked_to_gene := peak %in% linked_peaks$peak]
for (definition in names(definitions)) shown[, (definition) := peak %in% definitions[[definition]]]
setorder(shown, start)
fwrite(shown, out_csv)
print(shown)

if (!is.null(coverage_csv)) {
  stopifnot(!is.null(coverage_data), nrow(coverage_data) > 0)
  coverage <- as.data.table(coverage_data)
  coverage[, chrom := chrom]
  fwrite(coverage, coverage_csv)
  cat("Coverage rows written: ", nrow(coverage), " (columns: ", paste(names(coverage), collapse = ", "), ")\n", sep = "")
}
