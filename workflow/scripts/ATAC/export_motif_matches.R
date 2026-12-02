# Export the ArchR "Motif" peak annotation (peaks x motifs match matrix with the peak ranges), so that the
# motif analyses of the DA peaks run without the ArchR project.
if (exists("snakemake")) {
  project_path <- snakemake@input[["project_path"]]
  rds_path <- snakemake@output[["rds"]]
  snakemake@source("../ArchR/load_project.R")
} else {
  project_path <- "data/ATAC/proj_peaks2_clean"
  rds_path <- "results/ATAC/motif_matches.rds"
  source("workflow/scripts/ArchR/load_project.R")
}

suppressPackageStartupMessages({
  library(ArchR)
})

addArchRGenome("hg38")
proj <- load_project(project_path)
matches <- getMatches(proj, name = "Motif")
cat(nrow(matches), " peaks x ", ncol(matches), " motifs\n", sep = "")
saveRDS(matches, rds_path)
