# Source data for Fig 1b: one row per patient (in plotted order) with the number of samples per
# modality, disease, biopsy age (5-year bin) and follow-up (years and the 5-year bin shown in the figure).
# Biopsy age comes in 5-year bins (biopsy_age_bin: "0-5" = 0 to 4 completed years); a patient's bin is that of
# their most recent biopsy (the lowest bin). Follow-up bins (followup_bin, same labels) come from the exact
# follow-up; a patient's bin is the highest. followup_years (SD1, rounded to 0.1) is kept in the table only.
library(dplyr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/Figure1/Fig1b_modalities.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control", "control_preKTX")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "AKI (control)", "control", "pre-KTX control")

# One row per patient; value = number of samples of that patient with the modality
# (0, 1 or 2; the Rotterdam control pairs have two samples)
df <- read.csv(metadata_path)
blank <- df$sample[is.na(df$rna) | is.na(df$atac) | is.na(df$xenium)]
if (length(blank) > 0) {
  message("Blank modality flag treated as FALSE: ", paste(blank, collapse = ", "))
}
df <- df %>%
  dplyr::mutate(across(c(rna, atac, xenium), ~ dplyr::coalesce(.x, FALSE))) %>%
  dplyr::filter(rna | atac | xenium) %>%
  dplyr::summarise(disease = dplyr::first(disease), rna = sum(rna), atac = sum(atac),
                   xenium = sum(xenium),
                   biopsy_age_lower = suppressWarnings(min(as.integer(sub("-.*", "", biopsy_age_bin)),
                                                           na.rm = TRUE)),
                   followup_years = suppressWarnings(max(followup_total_years, na.rm = TRUE)),
                   followup_lower = suppressWarnings(max(as.integer(sub("-.*", "", followup_bin)), na.rm = TRUE)),
                   .by = patient_ID) %>%
  dplyr::mutate(across(c(biopsy_age_lower, followup_years, followup_lower), ~ ifelse(is.finite(.x), .x, NA))) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_levels, labels = disease_labels),
                # Order within disease: RNA+ATAC+Xenium, RNA+ATAC, ATAC+Xenium, RNA+Xenium, RNA, ATAC, Xenium
                order_key = dplyr::case_when(rna > 0 & atac > 0 & xenium > 0 ~ 1,
                                             rna > 0 & atac > 0 ~ 2,
                                             atac > 0 & xenium > 0 ~ 3,
                                             rna > 0 & xenium > 0 ~ 4,
                                             rna > 0 ~ 5,
                                             atac > 0 ~ 6,
                                             TRUE ~ 7)) %>%
  dplyr::arrange(disease, order_key, patient_ID)

# Biopsy age (to sequencing year) and follow-up in 5-year bins of completed years
bin_levels <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29")
to_bin <- function(x) {
  factor(bin_levels[floor(floor(x) / 5) + 1], levels = bin_levels)
}
df$biopsy_age_bin <- to_bin(df$biopsy_age_lower)
df$followup_bin <- to_bin(df$followup_lower)
message("Patients: ", nrow(df), "; biopsy age NA: ", sum(is.na(df$biopsy_age_bin)),
        "; follow-up available: ", sum(!is.na(df$followup_bin)))

readr::write_csv(dplyr::select(df, -order_key, -biopsy_age_lower, -followup_lower), csv_path)
