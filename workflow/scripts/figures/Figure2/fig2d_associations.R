library(ggplot2)
library(dplyr)
library(magrittr)
library(patchwork)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure2/Fig2d_associations.csv"
  plot_path <- "plots/figures/Figure2/Fig2d_associations.pdf"
}

# One stacked table (fig2d_associations_data.R); table says which heatmap a row belongs to
associations <- read.csv(csv_path, check.names = FALSE)
corr_results <- associations[associations$table == "continuous", ]
anova_results <- associations[associations$table == "categorical", ]
clr_results <- associations[associations$table == "composition", ]

# Explicit sizes (base_size would derive 0.8 x base for ticks and legend labels): 7 pt titles,
# 6 pt for the dense tick and legend labels; Arial throughout
heatmap_theme <- theme_minimal() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.title = element_text(size = 7),
        axis.text = element_text(size = 6, colour = "black"),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        plot.caption = element_text(size = 6),
        panel.grid = element_blank(),
        legend.key.size = unit(0.3, "cm"))

# One colour scale for both correlation panels so patchwork collects a single legend
max_abs_r <- ceiling(10 * max(abs(c(corr_results$Correlation, clr_results$Correlation)), na.rm = TRUE)) / 10
correlation_scale <- scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0,
                                          limits = c(-max_abs_r, max_abs_r), name = "Pearson correlation")
star <- "\u2217"
star_layer <- function() {
  geom_text(aes(label = ifelse(is.na(annotation) | annotation == "", "", star)),
            color = "black", size = 2.5, family = "DejaVu Sans")
}

# Pearson correlation heatmap (continuous metadata)
p1 <- ggplot(corr_results, aes(y=forcats::fct_rev(factor(Metadata,
                                        levels = c("age_at_biopsy", "age_group_rank",
                                                   "egfr_at_biopsy_final",
                                                   "IFTA",
                                                   "prop_gs",
                                                   "proteinuria_at_biopsy_final_gg",
                                                   "eGFR_slope_plot"),
                                        labels = c("Age", "Age group",
                                                   "Baseline eGFR",
                                                   "IFTA",
                                                   "Glomerulosclerosis",
                                                   "PCR",
                                                   "eGFR slope"))), x=Factor, fill=Correlation)) +
  geom_tile() +
  star_layer() +
  correlation_scale +
  labs(x="Metadata", y="Metadata (continuous)") +
  heatmap_theme +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank())

# ANOVA heatmap (categorical metadata)
p2 <- ggplot(anova_results, aes(y=forcats::fct_rev(factor(Metadata,
                                         levels = c("sex_clinical",
                                                    "DN", "FSGS", "IgAN", "MN", "TIN", "control", "control_AKI",
                                                    "dialysis", "transplant",
                                                    "ace_inhibition", "angiotensin_ii_inhibition", "corticosteroids_clinical", "statin",
                                                    "disease_progression"),
                                         labels = c("Sex",
                                                    "DN", "FSGS", "IgAN", "MN", "TIN", "Control", "Control (AKI)",
                                                    "Dialysis", "Transplant",
                                                    "ACE inhibition", "Angiotensin II inhibition", "Corticosteroids", "Statin",
                                                    "Disease progression"))),
                                x=Factor,
                                fill=F_statistic)) +
  geom_tile() +
  star_layer() +
  # F has no direction, so a neutral white-to-amber scale (not the red end of the correlation scale)
  scale_fill_gradient(low = "white", high = "#FFAE00") +
  labs(x="Factor", y="Metadata (categorical)", fill="F statistic") +
  heatmap_theme + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

# Composition correlation heatmap (level2 CLR abundances)
p3 <- clr_results %>%
  dplyr::mutate(Metadata = stringr::str_remove(Metadata, "_clr")) %>%
  ggplot(aes(y=forcats::fct_rev(Metadata), x=Factor, fill=Correlation)) +
  geom_tile() +
  star_layer() +
  correlation_scale +
  labs(x="Factor", y="Cell type abundance (CLR)", caption=paste(star, "Adjusted p-value < 0.05")) +
  heatmap_theme + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
                        plot.caption = element_text(family = "DejaVu Sans"))

design <- "
13
23
"

# Square tiles of the same size in all panels: absolute panel sizes from the number of rows and columns
# (coord_fixed keeps the CLR panel, which spans both rows, square too). Legends below on one row
tile_mm <- 3.5
n_factors <- n_distinct(corr_results$Factor)
p <- patchwork::wrap_plots(p1, p2, p3, design=design) +
  plot_layout(guides = "collect",
              widths = unit(rep(n_factors * tile_mm, 2), "mm"),
              heights = unit(c(n_distinct(corr_results$Metadata), n_distinct(anova_results$Metadata)) * tile_mm, "mm")) &
  coord_fixed() &
  theme(legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "top",
        legend.key.width = unit(0.5, "cm"), legend.key.height = unit(0.25, "cm"))

# Same width as before; height fits the fixed 3.5 mm tiles, the x labels and the legend row
ggsave(plot_path, p, width = 9.33, height = 12.5, units = "cm", device = cairo_pdf)
