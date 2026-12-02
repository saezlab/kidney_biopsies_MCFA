# Export the ArchR peak set with its annotation, one row per peak, keyed by the
# chr_start_end peak ID used as var names in data/ATAC/peak_mat2.h5ad.
if (exists("snakemake")) {
  project_path <- snakemake@input[["project_path"]]
  out_csv <- snakemake@output[["csv"]]
  snakemake@source("../ArchR/load_project.R")
} else {
  project_path <- "data/ATAC/proj_peaks2_clean"
  out_csv <- "results/ATAC/peak_annotation.csv.gz"
  source("workflow/scripts/ArchR/load_project.R")
}

suppressPackageStartupMessages({
  library(ArchR)
  library(data.table)
})

addArchRGenome("hg38")
proj <- load_project(project_path)
peaks <- getPeakSet(proj)

annotation <- data.table(
  peak = paste(as.character(seqnames(peaks)), start(peaks), end(peaks), sep = "_"),
  chrom = as.character(seqnames(peaks)),
  start = start(peaks),
  end = end(peaks),
  peakType = as.character(peaks$peakType),
  nearestGene = as.character(peaks$nearestGene),
  distToGeneStart = as.numeric(peaks$distToGeneStart),
  distToTSS = as.numeric(peaks$distToTSS),
  GC = as.numeric(peaks$GC)
)
stopifnot(!anyDuplicated(annotation$peak))

fwrite(annotation, out_csv)
cat("Exported ", nrow(annotation), " peaks\n", sep = "")
print(table(annotation$peakType))
