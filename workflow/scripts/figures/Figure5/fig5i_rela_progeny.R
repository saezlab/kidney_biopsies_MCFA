# Fig 5i: PROGENy pathway activities, RelA KO vs control after injury (bulk RNA-seq), drawn from
# fig5i_rela_progeny_data.R; * = adjusted P < 0.05.
if (exists("snakemake")) {
  pathways_path <- snakemake@input[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
} else {
  pathways_path <- "results/figures/Figure5/Fig5i_rela_progeny.csv"
  pdf_path <- "plots/figures/Figure5/Fig5i_rela_progeny.pdf"
  png_path <- "plots/figures/Figure5/Fig5i_rela_progeny.png"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(readr)
})

pathways <- readr::read_csv(pathways_path, show_col_types = FALSE)

p <- pathways %>%
  dplyr::mutate(sig = ifelse(.data$padj < 0.05, "*", "")) %>%
  ggplot2::ggplot(ggplot2::aes(x = .data$act, y = forcats::fct_reorder(.data$Pathway, .data$act))) +
  ggplot2::geom_col(fill = "#214C9B") +
  # Asterisks are deliberately larger than 8 pt
  ggplot2::geom_text(
    ggplot2::aes(label = .data$sig, hjust = ifelse(.data$act < 0, 1.25, -0.25)),
    vjust = 0.8,
    size = 12 / ggplot2::.pt
  ) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.15)) +
  ggplot2::labs(x = "Enrichment score", y = "PROGENy Pathway") +
  ggplot2::theme_classic() +
  ggplot2::theme(
    text = ggplot2::element_text(size = 8),
    axis.text = ggplot2::element_text(size = 8, colour = "black")
  )

if (!exists("snakemake")) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
}

ggplot2::ggsave(pdf_path, p, width = 8.3, height = 7.5, units = "cm")
ggplot2::ggsave(png_path, p, width = 8.3, height = 7.5, units = "cm", dpi = 300)
