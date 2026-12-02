library(SeuratDisk)
library(parallel)
library(ArchR)
library(magrittr)

print("Parsing snakemake object...")
if (exists("snakemake")) {
  threads <- snakemake@threads
  files <- snakemake@input$files
  output_dir <- snakemake@output$output_dir
  qc_dir <- snakemake@output$qc_dir
  arrow_files_dir <- snakemake@params$arrow_files_dir
} else {
  threads <- 24
  files <- Sys.glob("data/Samples/*/ATAC/fragments.tsv.gz")
  output_dir <- "results/ATAC/archr/proj_unfiltered"
  qc_dir <- "results/ATAC/archr/QualityControl"
  arrow_files_dir <- "results/ATAC/archr/ArrowFiles"
}

cat("files: ", files, "\n")
cat("output_dir: ", output_dir, "\n")
cat("arrow_files_dir: ", arrow_files_dir, "\n")
cat("qc_dir: ", qc_dir, "\n")

# Set reference genome and threads
addArchRGenome("hg38")
addArchRThreads(threads = threads)
set.seed(123)

print("Samples:")
samplesWithATAC <- files %>%
    setNames(stringr::str_extract(string = files,
                                  pattern = "K[:digit:]+"))

print(samplesWithATAC)

print("Desired Arrow file destinations:")
# The original run used stringr::str_c(arrow_files_dir, sample), without a separator
outputNames <- file.path(arrow_files_dir, names(samplesWithATAC))
dir.create(arrow_files_dir, recursive = TRUE, showWarnings = FALSE)

print(outputNames)

# Attempt to solve error
# <simpleError in H5Fcreate(file): HDF5.
#             File accessibility. Unable to open file.>
# when creating arrow files on the cluster, by using dev version of ArchR and
# adding ArchR locking
# See https://github.com/GreenleafLab/ArchR/issues/248
addArchRLocking(locking = TRUE)

ArrowFiles <- createArrowFiles(
  inputFiles = samplesWithATAC,
  sampleNames = names(samplesWithATAC),
  outputNames = outputNames,
  QCDir = qc_dir,
  minTSS = 4,
  minFrags = 1000,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE,
  subThreading = FALSE,
  threads = 1
)

proj <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = output_dir,
  copyArrows = TRUE #This is recommended so that you maintain an unaltered copy for later usage.
)

# Save ArchR project
saveArchRProject(ArchRProj =  proj, outputDirectory = output_dir)
