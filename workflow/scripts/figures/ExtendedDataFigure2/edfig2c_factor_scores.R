# Extended Data Fig 2c: factor scores per condition (boxplots with samples), one panel per factor,
# drawn from edfig2c_factor_scores_data.R. Jitter now seeded and vertical only.
library(magrittr)
library(ggplot2)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2c_factor_scores.csv"
  plot_path <- "plots/figures/ExtendedDataFigure2/EDFig2c_factor_scores.pdf"
  width <- 18
  height <- 6
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")
disease_colors <- setNames(
  c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494"),
  disease_labels
)

# One row per sample and factor (edfig2c_factor_scores_data.R)
factors_obs <- read.csv(csv_path) %>%
  dplyr::mutate(Group = factor(disease, levels = disease_levels, labels = disease_labels)) %>%
  dplyr::mutate(Factor = sub("Factor", "Factor ", Factor))

set.seed(1)  # fixed jitter positions

p <- ggplot(factors_obs, aes(y = forcats::fct_rev(Group), x = Value, color = Group)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  geom_jitter(alpha = 0.7, size = 0.8, width = 0, height = 0.15) +  # vertical jitter only: x is the score
  scale_color_manual(values = disease_colors) +
  facet_wrap(~ Factor, scales = "free_x", nrow = 1) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        strip.text = element_text(size = 7), strip.background = element_blank(),
        legend.position = "none") +
  labs(y = "Condition", x = "Factor score")

ggsave(plot_path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
