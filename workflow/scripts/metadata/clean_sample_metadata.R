library(readxl)
library(readr)

if (exists("snakemake")) {
  xlsx <- snakemake@input[["xlsx"]]
  csv <- snakemake@output[["csv"]]
  sheet <- snakemake@params[["sheet"]]
} else {
  xlsx <- "data/metadata/Sample_clinical_Data_Metadata.xlsx"
  csv <- "results/metadata/sample_metadata_final.csv"
  sheet <- "Samples"
}

meta <- as.data.frame(read_excel(xlsx, sheet = sheet, guess_max = 10000),
                      check.names = FALSE)
# Column names: any run of non-alphanumeric characters becomes one underscore
# (e.g. "eGFR slope (plot)" -> "eGFR_slope_plot")
names(meta) <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", trimws(names(meta))))
stopifnot("duplicate column names after cleaning" = !anyDuplicated(names(meta)))
message("Read ", nrow(meta), " rows x ", ncol(meta), " columns from sheet '", sheet, "'")

# Orphan rows have no sample ID. In the current workbook they are blank rows plus
# a stray block of disease labels that spilled into the 'eGFR_slope' column.
meta$sample <- trimws(meta$sample)
orphan <- is.na(meta$sample) | meta$sample == ""
message("Dropping ", sum(orphan), " orphan rows without a sample ID (",
        sum(rowSums(!is.na(meta[orphan, , drop = FALSE])) == 0), " fully blank)")
meta <- meta[!orphan, , drop = FALSE]

# A blank modality flag means no data for that modality (e.g. K68 has no snATAC-seq)
for (col in c("rna", "atac", "xenium")) {
  meta[[col]] <- as.logical(meta[[col]])
  if (anyNA(meta[[col]])) {
    message("Blank '", col, "' set to FALSE for: ", paste(meta$sample[is.na(meta[[col]])], collapse = ", "))
    meta[[col]][is.na(meta[[col]])] <- FALSE
  }
}

stopifnot(
  "duplicate sample IDs" = !anyDuplicated(meta$sample),
  "rows without patient_ID" = !anyNA(meta$patient_ID),
  "rows without disease" = !anyNA(meta$disease)
)

# Composite endpoint. The workbook only fills endpoint_composite for the Utrecht (K) cohort. Rule
# (reproduces all K values): "yes" if any component endpoint is yes; "no" if the eGFR 40% decline and
# creatinine doubling endpoints are both evaluable; otherwise "not evaluable". It is derived for samples
# that have component endpoints but a blank composite (the Leiden samples).
components <- c("endpoint_krt", "endpoint_egfr40_decline", "endpoint_crea_doubling", "endpoint_pcr_increase")
evaluable <- function(x) as.character(x) %in% c("yes", "no")
derived_composite <- ifelse(
  Reduce(`|`, lapply(components, function(col) as.character(meta[[col]]) %in% "yes")), "yes",
  ifelse(evaluable(meta$endpoint_egfr40_decline) & evaluable(meta$endpoint_crea_doubling),
         "no", "not evaluable"))
has_composite <- !is.na(meta$endpoint_composite)
mismatch <- has_composite & derived_composite != meta$endpoint_composite
if (any(mismatch)) {
  stop("Derived composite differs from the workbook for: ", paste(meta$sample[mismatch], collapse = ", "))
}
fill <- !has_composite & Reduce(`|`, lapply(components, function(col) !is.na(meta[[col]])))
meta$endpoint_composite[fill] <- derived_composite[fill]
message("Derived endpoint_composite for ", sum(fill), " samples without one in the workbook (",
        paste(names(table(derived_composite[fill])), table(derived_composite[fill]), collapse = ", "),
        "); the ", sum(has_composite), " workbook values agree with the rule")

# Numeric guessing in readxl leaves dates as POSIXct; write them as plain ISO dates.
for (col in names(meta)[vapply(meta, inherits, logical(1), "POSIXct")]) {
  meta[[col]] <- format(as.Date(meta[[col]]), "%Y-%m-%d")
}

# Controls and Xenium cores only have a year. Keep that in biopsy_year and leave
# date_of_biopsy as NA unless it is a full date, so biopsy age is never computed
# from a bare year.
full_date <- grepl("^\\d{4}-\\d{2}-\\d{2}$", meta$date_of_biopsy)
meta$biopsy_year <- suppressWarnings(as.integer(substr(meta$date_of_biopsy, 1, 4)))
meta$biopsy_year[!full_date & !grepl("^\\d{4}$", meta$date_of_biopsy)] <- NA
meta$date_of_biopsy[!full_date] <- NA

# Libraries from the same donor share its biopsy year (K97 and K98 have none in the
# workbook; their donors' other libraries, K94 and K95, date from 2000).
patient_years <- tapply(meta$biopsy_year, meta$patient_ID, function(y) unique(na.omit(y)))
missing_year <- is.na(meta$biopsy_year) & !is.na(meta$patient_ID)
donor_year <- lapply(patient_years[meta$patient_ID[missing_year]], function(y) if (length(y) == 1) y else NA)
meta$biopsy_year[missing_year] <- as.integer(unlist(donor_year))
filled <- missing_year & !is.na(meta$biopsy_year)
message("Filled biopsy_year from the same patient for: ", paste(meta$sample[filled], collapse = ", "))

# Sequencing year: all snRNA-seq and snATAC-seq data were generated in 2021; Xenium-only
# samples are assumed to be 2025 for now. A sample with RNA/ATAC data counts as 2021.
meta$sequencing_year <- ifelse(meta$rna | meta$atac, 2021L,
                               ifelse(meta$xenium, 2025L, NA_integer_))

# Biopsy age is based on the year only (the most complete version): years from the
# biopsy year to the sequencing year.
meta$biopsy_age_years <- meta$sequencing_year - meta$biopsy_year
stopifnot("negative biopsy age" = all(meta$biopsy_age_years >= 0, na.rm = TRUE))
bin_width <- 5
lower <- floor(meta$biopsy_age_years / bin_width) * bin_width
meta$biopsy_age_bin <- ifelse(is.na(lower), NA, paste0(lower, "-", lower + bin_width))

new_cols <- c("biopsy_year", "sequencing_year", "biopsy_age_years", "biopsy_age_bin")
meta <- meta[, append(setdiff(names(meta), new_cols), new_cols,
                      after = match("date_of_biopsy", names(meta)))]

message("Kept ", nrow(meta), " samples: ", sum(grepl("^K[0-9]+$", meta$sample)),
        " K samples, ", sum(!grepl("^K[0-9]+$", meta$sample)), " Xenium-only samples")
write_csv(meta, csv, na = "NA")
