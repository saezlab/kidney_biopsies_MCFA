library(magrittr)
library(dplyr)
library(ggplot2)
library(patchwork)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure2/Fig2e_egfr_factor1_apt_pt.csv"
  plot_path <- "plots/figures/Figure2/Fig2e_egfr_factor1_apt_pt.pdf"
}

disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")
disease_colors <- setNames(
  c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494"),
  disease_labels
)

# One row per sample (fig2e_egfr_factor1_apt_pt_data.R); column names are the axis titles
df <- read.csv(csv_path, check.names = FALSE) %>%
  dplyr::mutate(Group = factor(Group, levels = disease_labels))

scatter <- function(x, y) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(aes(color = Group), size = 0.8) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 0.5) +
    ggpubr::stat_cor(method = "pearson", size = 2.2, label.sep = "\n", r.accuracy = 0.01, p.accuracy = 0.001, label.x.npc = "left", label.y.npc = "top") +
    scale_colour_manual(values = disease_colors, drop = FALSE) +
    labs(x = x, y = y, color = "Condition") +
    theme_classic(base_size = 7) +
    theme(aspect.ratio = 1)
}

p1 <- scatter("Log ratio aPT to PT", "Baseline eGFR")
p2 <- scatter("Factor1", "Baseline eGFR") + labs(x = "Factor 1 score")
p3 <- scatter("Factor1", "Log ratio aPT to PT") + labs(x = "Factor 1 score")

design <-
"
21
43
"
p <- patchwork::wrap_plots(p1, p2, guide_area(), p3, design = design) +
  plot_layout(guides = "collect")

# 2/3 of the former size (16 x 14 cm); panels are square
ggsave(plot_path, p, width = 10.67, height = 9.33, units = "cm", useDingbats = FALSE)
