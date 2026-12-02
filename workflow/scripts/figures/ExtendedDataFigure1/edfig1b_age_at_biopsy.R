# Extended Data Fig 1b: age at biopsy by condition (boxplot with jittered samples), drawn from
# edfig1b_age_at_biopsy_data.R. The jitter is
# seeded and vertical only.
library(magrittr)
library(dplyr)
library(ggplot2)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1b_age_at_biopsy.csv"
  plot_path <- "plots/figures/ExtendedDataFigure1/EDFig1b_age_at_biopsy.pdf"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control", "control_preKTX")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control\n(AKI)", "Control", "Control\n(pre-KTX)")

d <- read.csv(csv_path) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_levels, labels = disease_labels))
message("age_at_biopsy: samples plotted ", nrow(d), "; patients ", dplyr::n_distinct(d$patient_ID))

# All text 8 pt (set explicitly, base_size would shrink the ticks)
text_theme <- theme(text = element_text(size = 8), axis.text = element_text(size = 8, colour = "black"),
                    axis.title = element_text(size = 8), axis.text.y = element_text(size = 8, lineheight = 0.85))

set.seed(1)  # fixed jitter positions
p <- ggplot(d, aes(y = forcats::fct_rev(disease), x = age_at_biopsy)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3) +
  geom_jitter(size = 0.5, alpha = 0.5, width = 0, height = 0.2) +  # vertical jitter only: x is the age
  labs(y = NULL, x = "Age at biopsy (y)") +
  theme_classic() + text_theme

# 1/3 of the usable A4 width (17 cm)
ggsave(plot_path, p, width = 17 / 3, height = 5.5, units = "cm", useDingbats = FALSE)
