# Load a saved ArchR project without its arrow files.
#
# The published ATAC project (data/ATAC/proj_peaks2_clean) has no ArrowFiles/ or GroupCoverages/,
# because they hold the fragments. ArchR::loadArchRProject() stops when the arrow files are missing,
# so this function repeats its path updates (ArchR 1.0.3) without that check. Cell metadata, the peak
# set, peak annotations (motif matches and positions), reduced dimensions and embeddings work.
# Functions that read counts from the arrow files (getMatrixFromProject, getMarkerFeatures,
# plotBrowserTrack) fail with a file-not-found error.
load_project <- function(path) {
  path2proj <- file.path(path, "Save-ArchR-Project.rds")
  if (!file.exists(path2proj)) {
    stop("No saved ArchR project at ", path2proj, call. = FALSE)
  }
  proj <- ArchR::recoverArchRProject(readRDS(path2proj))
  old_dir <- ArchR::getOutputDirectory(proj)
  new_dir <- normalizePath(path)
  repoint <- function(files, what) {
    new <- gsub(old_dir, new_dir, files, fixed = TRUE)
    missing <- new[!file.exists(new)]
    if (length(missing) > 0) {
      stop(what, " not found: ", paste(missing, collapse = ", "), call. = FALSE)
    }
    new
  }

  # Arrow files are repointed but not required
  proj@sampleColData$ArrowFiles <- file.path(new_dir, "ArrowFiles", basename(proj@sampleColData$ArrowFiles))

  for (i in seq_along(proj@peakAnnotation)) {
    name <- names(proj@peakAnnotation)[i]
    positions <- proj@peakAnnotation[[i]]$Positions
    if (!is.null(positions) && tolower(positions) != "none") {
      proj@peakAnnotation[[i]]$Positions <- repoint(positions, paste0("Positions of peak annotation '", name, "'"))
    }
    matches <- proj@peakAnnotation[[i]]$Matches
    if (!is.null(matches)) {
      proj@peakAnnotation[[i]]$Matches <- repoint(matches, paste0("Matches of peak annotation '", name, "'"))
    }
  }

  bgd_peaks <- S4Vectors::metadata(proj@peakSet)$bgdPeaks
  if (!is.null(bgd_peaks)) {
    S4Vectors::metadata(proj@peakSet)$bgdPeaks <- repoint(bgd_peaks, "Background peaks")
  }

  # Group coverages are repointed but not required
  for (z in seq_along(proj@projectMetadata$GroupCoverages)) {
    files <- proj@projectMetadata$GroupCoverages[[z]]$coverageMetadata$File
    proj@projectMetadata$GroupCoverages[[z]]$coverageMetadata$File <- gsub(old_dir, new_dir, files, fixed = TRUE)
  }

  proj@projectMetadata$outputDirectory <- new_dir
  message("Loaded ArchR project from ", new_dir, " (arrow files not required)")
  proj
}
