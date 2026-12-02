# Source data for Extended Data Fig 2e: CLR-transformed proportions of aPT, PT and Immune per sample, with
# condition, eGFR at biopsy and IF/TA (raw and in the plotted bins).
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
  cell_types <- unlist(snakemake@params[["cell_types"]])
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2e_clr_compositions.csv"
  cell_types <- c("aPT", "PT", "Immune")
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")

to_plot <- read.csv(factors_obs_path) %>%
  dplyr::select(Sample, disease, egfr_at_biopsy_final, IFTA, proteinuria_at_biopsy_final_gg,
                dplyr::all_of(paste0(cell_types, "_clr"))) %>%
  tidyr::pivot_longer(dplyr::ends_with("_clr"), names_to = "group", values_to = "clr") %>%
  dplyr::mutate(
    group = factor(sub("_clr$", "", group), levels = cell_types),
    disease = factor(disease, levels = disease_levels, labels = disease_labels),
    eGFR = cut(egfr_at_biopsy_final, breaks = c(-Inf, 30, 60, 90, Inf), right = FALSE,
               labels = c("< 30", "30-60", "60-90", "\u2265 90")),
    eGFR = factor(eGFR, levels = c("\u2265 90", "60-90", "30-60", "< 30")),
    IFTA_levels = cut(IFTA, breaks = c(-Inf, 10, 50, Inf), right = FALSE,
                      labels = c("< 10%", "10-50%", "\u2265 50%"))
  )

readr::write_csv(dplyr::rename(to_plot, cell_type = group, condition = disease, eGFR_bin = eGFR, IFTA_bin = IFTA_levels), csv_path)
