library(magrittr)
library(dplyr)
library(ggplot2)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure1/Fig1e_egfr_vs_slope.csv"
  plot_path <- "plots/figures/Figure1/Fig1e_egfr_vs_slope.pdf"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN")
disease_colors <- setNames(c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854"), disease_labels)

# eGFR_slope_plot is the collaborator's slope for figures: K cohort only, and KRT-within-4-years
# patients only if the slope rests on >= 5 values over >= 6 months (K3, K4, K30, K117 are blank)
marker_levels <- c("standard", "KRT within 4 years")
krt_label <- "Kidney replacement therapy\nwithin 4 years"
marker_labels <- c("Standard", krt_label)

# One row per sample with eGFR at biopsy and slope (fig1e_egfr_vs_slope_data.R)
df <- read.csv(csv_path) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_levels, labels = disease_labels),
                marker = factor(eGFR_slope_plot_marker, levels = marker_levels, labels = marker_labels))

message("Samples plotted: ", nrow(df), "; patients: ", dplyr::n_distinct(df$patient_ID))
print(table(df$disease, df$marker))

# 6.5 x 6.5 cm; all text 7 pt Arial, set per element (base_size would make ticks 0.8 x)
p <- ggplot(df, aes(x = egfr_at_biopsy_final, y = eGFR_slope_plot)) +
  geom_hline(yintercept = 0, alpha = 0.3) +
  geom_point(aes(color = disease, shape = marker), size = 1.2) +
  scale_color_manual(values = disease_colors) +
  # only the KRT triangle gets a legend entry; standard patients are plain circles
  scale_shape_manual(values = setNames(c(16, 17), marker_labels), breaks = krt_label) +
  labs(x = "eGFR at biopsy\n(ml/min/1.73 m\u00b2)",
       y = "eGFR slope\n(ml/min/1.73 m\u00b2/y)") +
  guides(color = guide_legend(nrow = 1, order = 1, title = NULL),
         shape = guide_legend(nrow = 1, order = 2, title = NULL)) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7), axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 7), legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
        legend.justification = "left", legend.location = "plot", plot.margin = margin(1, 2, 1, 1, unit = "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "mm"),
        legend.key.size = unit(3, "mm"), legend.key.spacing.x = unit(0.5, "mm"),
        legend.text = element_text(size = 7, margin = margin(l = 0.5, r = 1.5, unit = "mm")))

ggsave(plot_path, p, width = 6.5, height = 6.5, units = "cm", device = cairo_pdf, family = "Arial")
