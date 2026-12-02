# Binned alternative of Extended Data Fig 1b: number of samples per age group at biopsy (Supplementary Data 1) by
# condition, stacked bars, drawn from edfig1b_age_group_binned_data.R.
library(magrittr)
library(dplyr)
library(ggplot2)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1b_age_group_binned.csv"
  plot_path <- "plots/figures/ExtendedDataFigure1/EDFig1b_age_group_binned.pdf"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control", "control_preKTX")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control\n(AKI)", "Control", "Control\n(pre-KTX)")
age_levels <- c("<40", "40-59", ">=60")
age_labels <- c("<40", "40-59", "≥60")

d <- read.csv(csv_path) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_levels, labels = disease_labels),
                age_group = factor(age_group, levels = age_levels, labels = age_labels))
message("age_group: samples plotted ", nrow(d), "; patients ", dplyr::n_distinct(d$patient_ID))

p <- ggplot(d, aes(y = forcats::fct_rev(disease), fill = forcats::fct_rev(age_group))) +
  geom_bar(width = 0.6) +
  scale_fill_manual(values = setNames(c("#C6DBEF", "#6BAED6", "#08519C"), age_labels), breaks = age_labels,
                    name = "Age at biopsy (y)") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  guides(fill = guide_legend(title.position = "top", nrow = 1)) +
  labs(y = NULL, x = "Samples") +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.text.y = element_text(lineheight = 0.85),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        legend.position = "bottom", legend.key.size = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

# 1/3 of the usable A4 width (17 cm), as Extended Data Fig 1b
ggsave(plot_path, p, width = 17 / 3, height = 5.5, units = "cm", device = cairo_pdf, family = "Arial")
