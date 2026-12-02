if (exists("snakemake")) {
  rds_path <- snakemake@input[["rds"]]
  metadata_csv <- snakemake@input[["metadata"]]
  markers_csv <- snakemake@output[["csv"]]
} else {
  rds_path <- "results/seurat/subset_high_quality/sct_harmony.rds"
  metadata_csv <- "results/seurat/subset_high_quality/metadata_annotations.csv"
  markers_csv <- "results/seurat/subset_high_quality/markers/findmarkers_level2_aPT_vs_PT.csv"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(Seurat)
  library(tibble)
})

clean_label <- function(x) {
  x <- trimws(as.character(x))
  x <- dplyr::na_if(x, "")
  dplyr::na_if(x, "NA")
}

validate_columns <- function(tbl, required_cols, tbl_name) {
  missing_cols <- setdiff(required_cols, colnames(tbl))
  if (length(missing_cols) > 0L) {
    stop(
      tbl_name,
      " is missing required column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

group_column <- "level2"
ident_1 <- "aPT"
ident_2 <- "PT"

cat("rds_path: ", rds_path, "\n", sep = "")
cat("metadata_csv: ", metadata_csv, "\n", sep = "")
cat("markers_csv: ", markers_csv, "\n", sep = "")
cat("group_column: ", group_column, "\n", sep = "")
cat("ident_1: ", ident_1, "\n", sep = "")
cat("ident_2: ", ident_2, "\n", sep = "")

obj <- readRDS(rds_path)
metadata <- readr::read_csv(metadata_csv, show_col_types = FALSE)

validate_columns(metadata, c("cellid", group_column), "Metadata CSV")

cell_groups <- metadata %>%
  dplyr::transmute(
    cell = as.character(.data$cellid),
    group = clean_label(.data[[group_column]])
  ) %>%
  dplyr::filter(
    !is.na(.data$cell),
    .data$cell != "",
    .data$group %in% c(ident_1, ident_2)
  ) %>%
  dplyr::distinct(.data$cell, .keep_all = TRUE) %>%
  dplyr::filter(.data$cell %in% colnames(obj))

if (nrow(cell_groups) == 0L) {
  stop("No aPT/PT cells matched the Seurat object.", call. = FALSE)
}

observed_groups <- sort(unique(cell_groups$group))
missing_groups <- setdiff(c(ident_1, ident_2), observed_groups)
if (length(missing_groups) > 0L) {
  stop(
    "Missing required group(s) after filtering metadata: ",
    paste(missing_groups, collapse = ", "),
    call. = FALSE
  )
}

cat("Cell counts by ", group_column, ":\n", sep = "")
print(table(cell_groups$group))

obj <- obj[, cell_groups$cell]
cell_group_lookup <- stats::setNames(cell_groups$group, cell_groups$cell)
obj[[group_column]] <- unname(cell_group_lookup[colnames(obj)])

obj <- Seurat::PrepSCTFindMarkers(obj)
Seurat::Idents(obj) <- obj[[group_column, drop = TRUE]]

markers <- Seurat::FindMarkers(
  object = obj,
  ident.1 = ident_1,
  ident.2 = ident_2,
  assay = "SCT",
  only.pos = FALSE,
  logfc.threshold = 0.25,
  min.pct = 0.1,
  recorrect_umi = FALSE,
  verbose = TRUE
)

if (is.null(markers) || ncol(markers) == 0L) {
  markers <- tibble::tibble()
} else {
  markers <- markers %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::mutate(
      ident.1 = ident_1,
      ident.2 = ident_2,
      group_column = group_column
    )
}

readr::write_csv(markers, markers_csv)

cat("Marker rows: ", nrow(markers), "\n", sep = "")
