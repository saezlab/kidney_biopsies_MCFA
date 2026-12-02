library(SeuratDisk)
library(parallel)
library(ArchR)
library(magrittr)
library(BSgenome.Hsapiens.UCSC.hg38)

cat("Parsing snakemake object...")
if (exists("snakemake")){
    threads <- snakemake@threads
    project_path <- snakemake@input$project_path
    annotation_csv <- snakemake@input$annotation_csv
    name_clusters <- snakemake@params$name_clusters
    output_dir <- snakemake@output$output_dir
    pathToMacs2 <- findMacs2()
} else {
    threads <- 24
    project_path <- "results/ATAC/archr/proj_2"
    annotation_csv <- "config/ATAC_level1_annotations.csv"
    name_clusters <- "cluster"
    output_dir <- "data/ATAC/proj_peaks2"
    pathToMacs2 <- findMacs2()
}

cat("project_path: ", project_path)
cat("annotation_csv: ", annotation_csv)
cat("name_clusters: ", name_clusters)
cat("output_dir: ", output_dir)
cat("path to MACS2: ", pathToMacs2)
# Set reference genome and load ArchR project
addArchRGenome("hg38")
addArchRThreads(threads = threads)
proj <- loadArchRProject(path = project_path)

# The original run removed cells with level1 == "remove" (manual_annotations_atac.yaml).
# config/ATAC_level1_annotations.csv lists exactly the clusters that were kept,
# so keeping those clusters selects the same cells.
cat("Keeping cells in annotated clusters...", "\n")
kept_clusters <- read.csv(annotation_csv)$cluster
proj <- proj[proj@cellColData[[name_clusters]] %in% kept_clusters, ]

proj <- addGroupCoverages(proj,
                          groupBy = name_clusters) #, threads = 1)

proj <- addReproduciblePeakSet(
    ArchRProj = proj,
    groupBy = name_clusters,
    pathToMacs2 = pathToMacs2)

proj <- addPeakMatrix(proj)

# Originally added in place by a later motif enrichment step
proj <- addMotifAnnotations(
    ArchRProj = proj,
    motifSet = "cisbp",
    name = "Motif",
    force = TRUE
)

saveArchRProject(ArchRProj = proj,
                 outputDirectory = output_dir,
                 )
