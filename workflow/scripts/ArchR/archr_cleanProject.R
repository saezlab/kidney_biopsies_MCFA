# Clean copy of proj_peaks2 for publication: keeps only nuclei from samples in the
# final sample metadata (drops the BKVAN and KIN samples), removes their arrow files,
# cell-level reduced dimensions and group coverages, drops obsolete annotation columns
# and rebuilds the group coverages by cluster. Peak set, peak matrix, motif annotations,
# Harmony/UMAP coordinates and cluster labels are kept as they are.
library(ArchR)
library(magrittr)
library(BSgenome) # addGroupCoverages adds k-mer bias from the attached genome
library(BSgenome.Hsapiens.UCSC.hg38)

if (exists("snakemake")) {
  threads <- snakemake@threads
  project_path <- snakemake@input$project_path
  metadata_path <- snakemake@input$metadata
  output_dir <- snakemake@output$output_dir
  drop_columns <- unlist(snakemake@params$drop_columns)
  group_by <- snakemake@params$group_by
} else {
  threads <- 8
  project_path <- "data/ATAC/proj_peaks2"
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  output_dir <- "data/ATAC/proj_peaks2_clean"
  drop_columns <- c("diseaseNames", "FragmentSizeDistribution", "TSSbyUniqueFragments",
                    "DoubletProjection", "median_fragmentsQC",
                    "level1", "clean_label", "cluster_label", "label_transfer",
                    "predictedCell_Un", "predictedGroup_Un", "predictedScore_Un",
                    "celltypexsample", "cell")
  group_by <- "cluster"
}

addArchRGenome("hg38")
addArchRThreads(threads = threads)
set.seed(123)

proj <- loadArchRProject(path = project_path, showLogo = FALSE)

keep_samples <- read.csv(metadata_path)$sample
dropped <- table(proj$Sample[!proj$Sample %in% keep_samples])
cat("Dropping nuclei from samples not in the final metadata:\n")
print(dropped)
proj <- proj[proj$Sample %in% keep_samples, ]
cells <- proj$cellNames
cat("Nuclei kept:", length(cells), "from", length(unique(proj$Sample)), "samples\n")

# proj[cells, ] subsets cellColData only; stored cell-level matrices also hold the
# nuclei removed earlier (doublet-filtered proj_2 clusters marked "remove") and the dropped samples
lsi <- proj@reducedDims$IterativeLSILeiden
lsi$matSVD <- lsi$matSVD[cells, , drop = FALSE]
lsi$outliers <- intersect(lsi$outliers, cells)
# Unnamed per-cell LSI loadings, only needed to project new data into the LSI
lsi$svd$v <- NULL
proj@reducedDims$IterativeLSILeiden <- lsi
proj@reducedDims$HarmonyLeiden$matDR <- proj@reducedDims$HarmonyLeiden$matDR[cells, , drop = FALSE]
umap <- proj@embeddings$HarmonyLeidenUMAP
umap$df <- umap$df[cells, , drop = FALSE]
proj@embeddings$HarmonyLeidenUMAP <- umap

for (c in intersect(drop_columns, colnames(proj@cellColData))) {
  proj@cellColData[[c]] <- NULL
}
cat("Remaining cellColData columns:", colnames(proj@cellColData), "\n")

# Group coverages contain per-sample insertions of the dropped samples; rebuild them below
proj@projectMetadata$GroupCoverages <- SimpleList()

# dropCells = TRUE rewrites the arrow files with the kept nuclei only;
# arrow files of samples without kept nuclei are not copied
proj <- saveArchRProject(ArchRProj = proj,
                         outputDirectory = output_dir,
                         dropCells = TRUE,
                         load = TRUE)
stopifnot(setequal(names(getArrowFiles(proj)), unique(proj$Sample)))

# saveArchRProject copies every other folder of the old project, including GroupCoverages
unlink(file.path(output_dir, "GroupCoverages"), recursive = TRUE)

proj <- addGroupCoverages(ArchRProj = proj, groupBy = group_by)

saveArchRProject(ArchRProj = proj, outputDirectory = output_dir, load = FALSE)
