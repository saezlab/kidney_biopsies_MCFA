# Source data for Fig 1e: eGFR at biopsy and eGFR slope per kidney-disease sample, with the
# marker for kidney replacement therapy within 4 years.
library(dplyr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/Figure1/Fig1e_egfr_vs_slope.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")

# eGFR_slope_plot is the collaborator's slope for figures: K cohort only, and KRT-within-4-years
# patients only if the slope rests on >= 5 values over >= 6 months (K3, K4, K30, K117 are blank). Samples with
# RNA, ATAC and/or Xenium data only, as in Fig 1b-d and Supplementary Data 1
df <- read.csv(metadata_path) %>%
  dplyr::filter(coalesce(rna, FALSE) | coalesce(atac, FALSE) | coalesce(xenium, FALSE),
                disease %in% disease_levels) %>%
  tidyr::drop_na(egfr_at_biopsy_final, eGFR_slope_plot) %>%
  dplyr::select(sample, patient_ID, disease, egfr_at_biopsy_final, eGFR_slope_plot,
                eGFR_slope_plot_marker)
message("Samples: ", nrow(df), "; patients: ", dplyr::n_distinct(df$patient_ID))

readr::write_csv(df, csv_path)
