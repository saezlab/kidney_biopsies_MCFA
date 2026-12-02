library(SeuratDisk)
library(parallel)
library(ArchR)
library(magrittr)
library(hdf5r)

print("Parsing snakemake object...")
if (exists("snakemake")) {
  threads <- snakemake@threads
  project_path <- snakemake@input$project_path
  support_functions <- snakemake@input$support_functions
  output_file <- snakemake@output$h5
} else {
  threads <- 24
  project_path <- "data/ATAC/proj_peaks2_clean"
  support_functions <- "workflow/scripts/ArchR/archr_support_functions.R"
  output_file <- "results/ATAC/archr/gene_score_matrix.h5"
}

# Set reference genome and threads
addArchRGenome("hg38")
addArchRThreads(threads = threads)
set.seed(123)

# Load ArchR project
proj <- loadArchRProject(path = project_path)

# Load support functions
source(support_functions)

# Extract gene score matrix
gene_score_matrix <- getMatrixFromProject(
  ArchRProj = proj,
  useMatrix = "GeneScoreMatrix",
  useSeqnames = NULL,
  verbose = TRUE,
  binarize = FALSE,
  threads = getArchRThreads()
)

# Write to h5
ArchR_write_h5(matrix = gene_score_matrix,
               file = output_file,
               matrix.type = "GeneScoreMatrix")