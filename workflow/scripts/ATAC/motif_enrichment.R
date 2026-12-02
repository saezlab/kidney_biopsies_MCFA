if (exists("snakemake")) {
  project_path <- snakemake@input[["project_path"]]
  annotation_csv <- snakemake@input[["annotation_csv"]]
  enrich_motifs_rds <- snakemake@output[["rds"]]
  marker_peaks_rds <- snakemake@output[["marker_peaks"]]
  cluster_column <- snakemake@params[["cluster_column"]]
  level1_column <- snakemake@params[["level1_column"]]
  group_by <- snakemake@params[["group_by"]]
  threads <- snakemake@threads
} else {
  project_path <- "data/ATAC/proj_peaks2_clean"
  annotation_csv <- "config/ATAC_level1_annotations.csv"
  enrich_motifs_rds <- "results/ATAC/enrich_motifs.rds"
  marker_peaks_rds <- "results/ATAC/level1_marker_peaks.rds"
  cluster_column <- "cluster"
  level1_column <- "level1"
  group_by <- "level1_config"
  threads <- 1L
}

suppressPackageStartupMessages({
  library(ArchR)
})

threads <- max(1L, as.integer(threads))

cat("project_path: ", project_path, "\n", sep = "")
cat("annotation_csv: ", annotation_csv, "\n", sep = "")
cat("cluster_column: ", cluster_column, "\n", sep = "")
cat("level1_column: ", level1_column, "\n", sep = "")
cat("group_by: ", group_by, "\n", sep = "")
cat("enrich_motifs_rds: ", enrich_motifs_rds, "\n", sep = "")
cat("marker_peaks_rds: ", marker_peaks_rds, "\n", sep = "")
cat("threads: ", threads, "\n", sep = "")

validate_columns <- function(data, required, label) {
  missing <- setdiff(required, colnames(data))
  if (length(missing) > 0L) {
    stop(
      label,
      " is missing required column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

clean_label <- function(x) {
  x <- trimws(as.character(x))
  x[x == "" | x == "NA"] <- NA_character_
  x
}

addArchRGenome("hg38")
addArchRThreads(threads = threads)

proj <- loadArchRProject(path = project_path)

if (!"Motif" %in% names(proj@peakAnnotation)) {
  stop(
    "ArchR project is missing required peak annotation 'Motif'. ",
    "Expected existing motif annotations in the input project. ",
    "Available peak annotations: ",
    paste(names(proj@peakAnnotation), collapse = ", "),
    call. = FALSE
  )
}

cell_col_data <- getCellColData(
  ArchRProj = proj,
  select = cluster_column,
  drop = FALSE
)

if (!cluster_column %in% colnames(cell_col_data)) {
  stop(
    "ArchR project metadata is missing cluster column: ",
    cluster_column,
    call. = FALSE
  )
}

cluster_values <- clean_label(cell_col_data[[cluster_column]])
annotation_df <- utils::read.csv(
  annotation_csv,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

validate_columns(
  annotation_df,
  c(cluster_column, level1_column),
  "ATAC level1 annotation CSV"
)

annotation_df[[cluster_column]] <- clean_label(annotation_df[[cluster_column]])
annotation_df[[level1_column]] <- clean_label(annotation_df[[level1_column]])
annotation_df <- annotation_df[
  !is.na(annotation_df[[cluster_column]]) & !is.na(annotation_df[[level1_column]]),
  c(cluster_column, level1_column),
  drop = FALSE
]

duplicated_clusters <- unique(annotation_df[[cluster_column]][duplicated(annotation_df[[cluster_column]])])
if (length(duplicated_clusters) > 0L) {
  stop(
    "ATAC level1 annotation CSV contains duplicated cluster mapping(s): ",
    paste(duplicated_clusters, collapse = ", "),
    call. = FALSE
  )
}

level1_map <- stats::setNames(annotation_df[[level1_column]], annotation_df[[cluster_column]])
mapped_level1 <- unname(level1_map[cluster_values])
keep_cells <- !is.na(cluster_values) & !is.na(mapped_level1)

if (!any(keep_cells)) {
  stop(
    "No ArchR cells retained after mapping ",
    cluster_column,
    " to ",
    level1_column,
    " with ",
    annotation_csv,
    ".",
    call. = FALSE
  )
}

dropped_clusters <- sort(unique(cluster_values[!is.na(cluster_values) & is.na(mapped_level1)]))
if (length(dropped_clusters) > 0L) {
  dropped_counts <- table(cluster_values[cluster_values %in% dropped_clusters])
  cat("Dropping cells from clusters absent from annotation CSV:\n")
  print(dropped_counts)
}

if (any(is.na(cluster_values))) {
  cat("Dropping cells with missing ", cluster_column, ": ", sum(is.na(cluster_values)), "\n", sep = "")
}

cat("Retained cells after level1 mapping: ", sum(keep_cells), " / ", length(keep_cells), "\n", sep = "")

cells_pass <- proj$cellNames[keep_cells]
mapped_level1 <- mapped_level1[keep_cells]
proj <- proj[cells_pass, ]

proj <- addCellColData(
  ArchRProj = proj,
  data = mapped_level1,
  cells = cells_pass,
  name = group_by,
  force = TRUE
)

group_values <- as.character(getCellColData(
  ArchRProj = proj,
  select = group_by,
  drop = FALSE
)[[group_by]])

cat("Cell counts by ", group_by, ":\n", sep = "")
print(table(group_values, useNA = "ifany"))

marker_peaks <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  groupBy = group_by,
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

saveRDS(marker_peaks, file = marker_peaks_rds)

enrich_motifs <- peakAnnoEnrichment(
  seMarker = marker_peaks,
  ArchRProj = proj,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)

saveRDS(enrich_motifs, file = enrich_motifs_rds)

cat("Motif enrichment analysis complete.\n")
