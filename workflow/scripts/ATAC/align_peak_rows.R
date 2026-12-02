# ArchR marker rows can be in a different chromosome order from getPeakSet().
# Match full coordinates, never row positions or chromosome-local `idx` values.
peak_coordinate_ids <- function(x, label) {
  if (methods::is(x, "GenomicRanges")) {
    coords <- data.frame(
      seqnames = as.character(GenomicRanges::seqnames(x)),
      start = BiocGenerics::start(x), end = BiocGenerics::end(x)
    )
  } else {
    required <- c("seqnames", "start", "end")
    if (!all(required %in% colnames(x))) {
      stop(label, " is missing seqnames/start/end coordinates.", call. = FALSE)
    }
    coords <- as.data.frame(x[, required, drop = FALSE])
    coords$seqnames <- as.character(coords$seqnames)
  }
  if (anyNA(coords) || any(!nzchar(coords$seqnames)) ||
      any(coords$start < 1 | coords$end < coords$start)) {
    stop(label, " contains missing or invalid peak coordinates.", call. = FALSE)
  }
  ids <- paste(coords$seqnames, coords$start, coords$end, sep = "_")
  if (anyDuplicated(ids)) stop(label, " contains duplicate peak coordinates.", call. = FALSE)
  ids
}

align_peak_rows <- function(x, peaks, label = "Peak matrix") {
  coordinates <- if (methods::is(x, "RangedSummarizedExperiment")) {
    SummarizedExperiment::rowRanges(x)
  } else {
    SummarizedExperiment::rowData(x)
  }
  source_ids <- peak_coordinate_ids(coordinates, label)
  target_ids <- peak_coordinate_ids(peaks, "ArchR peak set")
  index <- match(target_ids, source_ids)
  if (length(source_ids) != length(target_ids) || anyNA(index)) {
    stop(label, " coordinates do not match the ArchR peak set exactly.", call. = FALSE)
  }
  x[index, , drop = FALSE]
}
