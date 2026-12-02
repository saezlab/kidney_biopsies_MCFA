library(dplyr)
library(ggplot2)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure1/Fig1c_followup.csv"
  plot_path <- "plots/figures/Figure1/Fig1c_followup.pdf"
}

set.seed(1)  # fixed jitter positions

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")

# One row per kidney-disease sample with follow-up (fig1c_followup_data.R)
df <- read.csv(csv_path) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_levels))
message("Samples plotted: ", nrow(df), "; patients: ", dplyr::n_distinct(df$patient_ID))

# 1/5 of the 17 cm A4 page width (3.4 x 4 cm); all text 7 pt Arial, set per element because
# base_size would make ticks 0.8 x
p <- ggplot(df, aes(y = forcats::fct_rev(disease), x = followup_years)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3) +
  geom_jitter(size = 0.5, width = 0, height = 0.2) +  # vertical jitter only: x is the follow-up
  scale_x_continuous(breaks = seq(0, 20, 10)) +
  labs(y = NULL, x = "Follow-up (y)") +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7),
        axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 7))

ggsave(plot_path, p, width = 3.4, height = 4, units = "cm", device = cairo_pdf, family = "Arial")
