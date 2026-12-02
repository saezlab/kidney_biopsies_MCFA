# Extended Data Fig 2e: CLR abundance of aPT, PT and Immune by condition, eGFR and IF/TA with t-tests,
# drawn from edfig2e_clr_compositions_data.R. Jitter now seeded and horizontal only.
library(magrittr)
library(dplyr)
library(ggplot2)
library(patchwork)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
  cell_types <- unlist(snakemake@params[["cell_types"]])
} else {
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2e_clr_compositions.csv"
  plot_path <- "plots/figures/ExtendedDataFigure2/EDFig2e_clr_compositions.pdf"
  cell_types <- c("aPT", "PT", "Immune")
}

disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")
disease_colors <- setNames(
  c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494"),
  disease_labels
)

# One row per sample and cell type (edfig2e_clr_compositions_data.R)
to_plot <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE) %>%
  dplyr::rename(group = cell_type, disease = condition, eGFR = eGFR_bin, IFTA_levels = IFTA_bin) %>%
  dplyr::mutate(
    group = factor(group, levels = cell_types),
    disease = factor(disease, levels = disease_labels),
    eGFR = factor(eGFR, levels = c("\u2265 90", "60-90", "30-60", "< 30")),
    IFTA_levels = factor(IFTA_levels, levels = c("< 10%", "10-50%", "\u2265 50%"))
  )

y_limits <- range(to_plot$clr, na.rm = TRUE) + c(-0.5, 3.5)

box_theme <- theme_classic(base_size = 9, base_family = "DejaVu Sans") +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

boxplot_panel <- function(df, x, comparisons, colors, subtitle) {
  ggplot(df, aes(x = .data[[x]], y = clr, color = .data[[x]])) +
    geom_hline(yintercept = 0, colour = "lightgray") +
    facet_wrap(~ group, nrow = 1) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(size = 0.5, width = 0.2, height = 0) +  # horizontal jitter only: y is the CLR value
    colors +
    ggpubr::stat_compare_means(method = "t.test", comparisons = comparisons, size = 2.3, family = "DejaVu Sans",
                               label = "p.format", tip.length = 0.01) +
    coord_cartesian(ylim = y_limits) +
    labs(x = NULL, y = "CLR-transformed proportion", subtitle = subtitle) +
    box_theme
}

# Disease groups compared with controls; the two AKI controls are shown but not tested
set.seed(1)  # fixed jitter positions
p1 <- boxplot_panel(
  to_plot,
  "disease",
  lapply(c("DN", "FSGS", "IgAN", "MN", "TIN"), function(d) c("Control", d)),
  scale_colour_manual(values = disease_colors),
  "Cell type abundance by condition"
)

p2 <- boxplot_panel(
  to_plot %>% tidyr::drop_na(eGFR),
  "eGFR",
  list(c("\u2265 90", "60-90"), c("\u2265 90", "30-60"), c("\u2265 90", "< 30")),
  scale_colour_brewer(palette = "Set1"),
  "Cell type abundance by eGFR at biopsy (ml/min/1.73 m\u00b2)"
)

p3 <- boxplot_panel(
  to_plot %>% tidyr::drop_na(IFTA_levels),
  "IFTA_levels",
  list(c("< 10%", "10-50%"), c("< 10%", "\u2265 50%")),
  scale_colour_brewer(palette = "Set1"),
  "Cell type abundance by IF/TA"
)

p <- p1 + p2 + p3 + plot_layout(nrow = 1, widths = c(1, 1, 1))

ggsave(plot_path, p, width = 36, height = 9, units = "cm", device = cairo_pdf)
