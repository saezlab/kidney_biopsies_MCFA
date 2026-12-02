# Source data for Fig 5j: CollecTRI TF activities (ULM) in PT for Factor 1 (MCFA, act_F1 / padj_F1) and
# for RelA KO vs control PT (bulk RNA-seq, act_KO / padj_KO), TFs tested in both; padj_group colours the
# points and label marks the TFs labelled in the plot.
if (exists("snakemake")) {
  rela_tfs_path <- snakemake@input[["rela_tfs"]]
  factor_tfs_path <- snakemake@input[["factor_tfs"]]
  csv_path <- snakemake@output[["csv"]]
  selected_view <- snakemake@params[["view"]]
  factor_label <- snakemake@params[["factor_label"]]
} else {
  rela_tfs_path <- "results/RelA_KO/collectri_TFs.csv"
  factor_tfs_path <- "results/MCFA/acts_collectri.csv"
  csv_path <- "results/figures/Figure5/Fig5j_rela_tfs.csv"
  selected_view <- "PT"
  factor_label <- "Factor 1"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

rela_tfs <- readr::read_csv(rela_tfs_path, show_col_types = FALSE)
factor_tfs <- readr::read_csv(factor_tfs_path, show_col_types = FALSE) %>%
  dplyr::filter(.data$view == selected_view)

to_plot <- dplyr::full_join(rela_tfs, factor_tfs, by = "TF", suffix = c("_KO", "_F1")) %>%
  dplyr::mutate(
    `padj < 0.05` = dplyr::case_when(
      .data$padj_F1 < 0.05 & .data$padj_KO < 0.05 ~ paste(factor_label, "& RelA KO"),
      .data$padj_F1 < 0.05 ~ factor_label,
      .data$padj_KO < 0.05 ~ "RelA KO",
      TRUE ~ "NS"
    ),
    `padj < 0.05` = factor(
      .data$`padj < 0.05`,
      levels = c(paste(factor_label, "& RelA KO"), factor_label, "RelA KO", "NS")
    ),
    lab = ifelse(.data$`padj < 0.05` %in% c(factor_label, paste(factor_label, "& RelA KO")), .data$TF, "")
  ) %>%
  tidyr::drop_na(act_F1, act_KO)

readr::write_csv(
  dplyr::transmute(to_plot, TF, act_F1, padj_F1, act_KO, padj_KO,
                   padj_group = as.character(.data$`padj < 0.05`), label = lab),
  csv_path
)
