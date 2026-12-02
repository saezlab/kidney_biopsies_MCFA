library(SeuratDisk)
library(parallel)
library(ArchR)
library(magrittr)

print("Parsing snakemake object...")
if (exists("snakemake")) {
  threads <- snakemake@threads
  project_path <- snakemake@input$project_path
  harmony_lsi_csv <- snakemake@output$csv
  snakemake@source("load_project.R")
} else {
  threads <- 24
  project_path <- "data/ATAC/proj_peaks2_clean"
  harmony_lsi_csv <- "results/ATAC/archr/harmony_lsi.csv"
  source("workflow/scripts/ArchR/load_project.R")
}

# Set reference genome and threads
addArchRGenome("hg38")
addArchRThreads(threads = threads)
set.seed(123)

print("Loading ArchR project...")
proj <- load_project(project_path)

print("Retrieving Harmony LSI...")
# Retrieve dimensionality reduction
harmony_lsi <- getReducedDims(proj,
 reducedDims = "HarmonyLeiden",
 returnMatrix = TRUE)

print(head(harmony_lsi))
write.csv(harmony_lsi, harmony_lsi_csv)
