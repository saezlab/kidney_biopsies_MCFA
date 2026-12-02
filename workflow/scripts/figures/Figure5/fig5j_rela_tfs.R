# Fig 5j: TF activities in PT, Factor 1 (MCFA) vs RelA KO (bulk RNA-seq), with linear fit and Pearson
# correlation, drawn from fig5j_rela_tfs_data.R.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
  selected_view <- snakemake@params[["view"]]
  factor_label <- snakemake@params[["factor_label"]]
} else {
  csv_path <- "results/figures/Figure5/Fig5j_rela_tfs.csv"
  pdf_path <- "plots/figures/Figure5/Fig5j_rela_tfs.pdf"
  png_path <- "plots/figures/Figure5/Fig5j_rela_tfs.png"
  selected_view <- "PT"
  factor_label <- "Factor 1"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(readr)
})

group_levels <- c(paste(factor_label, "& RelA KO"), factor_label, "RelA KO", "NS")
to_plot <- readr::read_csv(csv_path, show_col_types = FALSE) %>%
  dplyr::mutate(`padj < 0.05` = factor(.data$padj_group, levels = group_levels),
                lab = dplyr::coalesce(.data$label, ""))

pal <- c(scales::pal_brewer(palette = "Dark2")(3), "#F0F0F0")

p <- to_plot %>%
  ggplot2::ggplot(ggplot2::aes(x = .data$act_F1, y = .data$act_KO)) +
  ggplot2::geom_vline(xintercept = 0, alpha = 0.3) +
  ggplot2::geom_hline(yintercept = 0, alpha = 0.3) +
  ggplot2::geom_point(ggplot2::aes(color = .data$`padj < 0.05`), size = 1) +
  ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "darkgray", linewidth = 0.5) +
  ggrepel::geom_text_repel(
    ggplot2::aes(label = .data$lab),
    size = 8 / ggplot2::.pt, segment.size = 0.3, box.padding = 0.3, force = 2,
    max.overlaps = 10, min.segment.length = 0, seed = 1
  ) +
  # Room on the right for the crowded Factor 1 & RelA KO labels
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.2))) +
  ggpubr::stat_cor(label.x.npc = "left", r.accuracy = 0.01, p.accuracy = 0.001, size = 8 / ggplot2::.pt) +
  ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
  ggplot2::labs(
    x = paste("Estimated TF activities,", factor_label, selected_view),
    y = "Estimated TF activities, RelA KO PT",
    color = "padj < 0.05"
  ) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 2, title.position = "top")) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    text = ggplot2::element_text(size = 8),
    axis.text = ggplot2::element_text(size = 8, colour = "black"),
    legend.text = ggplot2::element_text(size = 8),
    legend.position = "bottom",
    legend.key.size = ggplot2::unit(3, "mm"),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.spacing = ggplot2::unit(2, "mm"),
    aspect.ratio = 1
  )

if (!exists("snakemake")) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
}

ggplot2::ggsave(pdf_path, p, width = 8.3, height = 9.5, units = "cm")
ggplot2::ggsave(png_path, p, width = 8.3, height = 9.5, units = "cm", dpi = 300)
