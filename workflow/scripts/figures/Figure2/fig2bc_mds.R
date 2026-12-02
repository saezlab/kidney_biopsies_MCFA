library(magrittr)
library(ggplot2)
library(patchwork)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure2/Fig2bc_mds.csv"
  plot_path <- "plots/figures/Figure2/Fig2bc_mds.pdf"
}

disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)")
disease_colors <- setNames(
  c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494"),
  disease_labels
)

# MDS coordinates per sample (fig2bc_mds_data.R)
mds_df <- read.csv(csv_path) %>%
  dplyr::mutate(Condition = factor(Condition, levels = disease_labels))

# All text 7 pt Arial, set per element (base_size would make legend text 0.8 x)
mds_theme <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7), axis.title = element_text(size = 7),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        axis.text = element_blank(), axis.ticks = element_blank(), aspect.ratio = 1)

p1 <- ggplot(mds_df, aes(x = Dim1, y = Dim2)) +
  geom_point(aes(color = Condition), size = 1.5) +
  scale_colour_manual(values = disease_colors, drop = FALSE) +
  labs(color = "Condition", x = "MDS 1", y = "MDS 2") +
  mds_theme

p2 <- ggplot(mds_df, aes(x = Dim1, y = Dim2)) +
  geom_point(aes(color = egfr_at_biopsy_final), size = 1.5) +
  scale_color_viridis_c() +
  labs(color = "Baseline eGFR\n(ml/min/1.73m2)", x = "MDS 1", y = "MDS 2") +
  mds_theme

p <- p1 + p2

# Full A4 width (17 cm), same 18:8 aspect ratio as before
ggsave(plot_path, p, width = 17, height = 17 * 8 / 18, units = "cm", device = cairo_pdf, family = "Arial")
