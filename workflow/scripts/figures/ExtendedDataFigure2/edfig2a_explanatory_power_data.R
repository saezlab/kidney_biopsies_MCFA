# Source data for Extended Data Fig 2a: model explanatory power per view and number of factors (3-30):
# the 0.95 quantile of the sample-level R2 (negative R2 set to 0) per view and factor, averaged over the
# factors of the model.
library(dplyr)
library(readr)

if (exists("snakemake")) {
  r2_by_sample_path <- snakemake@input[["r2_by_sample"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  r2_by_sample_path <- "results/MCFA/robustness_r2_by_sample~hvg.csv"
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.csv"
}

r2_sample <- readr::read_csv(r2_by_sample_path, show_col_types = FALSE)

to_plot <- r2_sample %>%
  dplyr::filter(.data$Factor != "All") %>%
  dplyr::filter(!stringr::str_detect(.data$View, "&")) %>%
  dplyr::mutate(
    R2 = pmax(0, as.numeric(.data$R2)),
    n_factors = as.integer(.data$n_factors)
  ) %>%
  dplyr::group_by(.data$View, .data$Factor, .data$n_factors) %>%
  dplyr::summarise(
    quantile_R2 = stats::quantile(.data$R2, 0.95, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::group_by(.data$View, .data$n_factors) %>%
  dplyr::summarise(
    average_95_quantile = mean(.data$quantile_R2, na.rm = TRUE),
    .groups = "drop"
  )

view_order <- c("PT", "TAL", "DCT", "CNT_PC", "IC", "PEC", "POD", "EC", "Immune", "Stromal")
to_plot <- to_plot %>%
  dplyr::mutate(View = factor(.data$View, levels = intersect(view_order, unique(.data$View))))

readr::write_csv(to_plot, csv_path)

