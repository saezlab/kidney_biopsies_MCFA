if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/SupplementaryFigure4/SuppFig4a_factor_scores.csv"
  width <- 6.5
  height <- 9.5
  plot_path <- "plots/figures/SupplementaryFigure4/SuppFig4a_factor_scores.pdf"
}

# Supplementary Fig 4a (formerly RebuttalOtherFactors a), drawn from suppfig4a_factor_scores_data.R: factor scores per condition, one facet per factor over two columns (free x), conditions on the
# y axis of each row. Colours and condition order as in Extended Data Fig 2c.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")
disease_colors <- setNames(
  c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494"),
  disease_labels
)

# One row per sample and factor (suppfig4a_factor_scores_data.R)
factors_obs <- read.csv(csv_path) %>%
  mutate(Group = factor(disease, levels = disease_levels, labels = disease_labels)) %>%
  mutate(Factor = sub("Factor", "Factor ", Factor))

set.seed(1)  # fixed jitter positions

p <- ggplot(factors_obs, aes(Value, forcats::fct_rev(Group), colour = Group)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, width = 0.7) +
  geom_jitter(alpha = 0.7, size = 0.5, height = 0.15, width = 0) +
  scale_colour_manual(values = disease_colors) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3), labels = scales::label_number(drop0trailing = TRUE)) +
  facet_wrap(~ Factor, ncol = 2, scales = "free_x") +
  labs(x = "Factor score", y = NULL) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        strip.text = element_text(size = 7), strip.background = element_blank(),
        legend.position = "none", panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(1.5, "mm"))

ggsave(plot_path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
