# Extended Data Fig 2a: model explanatory power vs number of factors, one line per view, drawn from
# edfig2a_explanatory_power_data.R.
library(dplyr)
library(ggplot2)
library(readr)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.csv"
  pdf_path <- "plots/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.pdf"
  png_path <- "plots/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.png"
}

view_order <- c("PT", "TAL", "DCT", "CNT_PC", "IC", "PEC", "POD", "EC", "Immune", "Stromal")
to_plot <- readr::read_csv(csv_path, show_col_types = FALSE) %>%
  dplyr::mutate(View = factor(.data$View, levels = intersect(view_order, unique(.data$View))))

p <- ggplot(to_plot, aes(x = .data$n_factors, y = .data$average_95_quantile, color = .data$View)) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 0.7) +
  scale_x_continuous(breaks = sort(unique(to_plot$n_factors))) +
  labs(
    x = "Number of factors in model",
    y = "Model explanatory power*",
    color = "View",
    caption = "*Calculated as the 0.95 quantile of sample-level R2,\nmean averaged over all factors in model."
  ) +
  theme_classic(base_size = 6) +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.25, "cm"),
    axis.text = element_text(size = 5),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25)
  )

# Half the former width and height (6.5 x 4.5 in)
ggsave(pdf_path, p, width = 3.25, height = 2.25, units = "in")
ggsave(png_path, p, width = 3.25, height = 2.25, units = "in", dpi = 300)
