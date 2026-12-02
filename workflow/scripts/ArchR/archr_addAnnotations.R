library(SeuratDisk)
library(parallel)
library(ArchR)
library(magrittr)

cat("Parsing snakemake object...")
if (exists("snakemake")) {
  threads <- snakemake@threads
  project_path <- snakemake@input$project_path
  annotations_path <- snakemake@input$csv
  columns <- snakemake@params$columns
  flag_file <- snakemake@output$flag_file
} else {
  threads <- 24
  project_path <- "results/ATAC/archr/proj_2"
  annotations_path <- "data/ATAC/cell_clusters.csv"
  columns <- c("cluster")
  flag_file <- "results/ATAC/archr/flags/addAnnotations.txt"
}

cat("project_path: ", project_path, "\n")
cat("annotations_path: ", annotations_path, "\n")
cat("columns: ", columns, "\n")

# Set reference genome and load ArchR project
addArchRGenome("hg38")
addArchRThreads(threads = threads)
cat("Loading ArchR project...", "\n")
proj <- loadArchRProject(path = project_path)

# Retrieve the annotations and add them to the ArchR project
cat("Retrieving annotations...", "\n")
cell_annotations <- read.csv(annotations_path, row.names = 1)

cat("Updating annotations...", "\n")
head(cell_annotations)

# The original run added every column of the csv, including an outdated level1;
# only the requested columns are added here (level1 comes from config/ATAC_level1_annotations.csv)
for (c in columns){
    proj@cellColData[[c]] <- cell_annotations[proj$cellNames, c]
}

# Save ArchR project
print("Saving ArchR project...")
saveArchRProject(ArchRProj =  proj,
                outputDirectory = project_path,
                overwrite = TRUE)

print("Creating flag file")
writeLines("Complete", flag_file)
