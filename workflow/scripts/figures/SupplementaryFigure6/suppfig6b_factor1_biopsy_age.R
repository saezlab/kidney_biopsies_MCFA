if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.csv"
  plot_out <- "plots/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.pdf"
}

# Supplementary Fig 6b (formerly RebuttalBiopsyAge c [F03]), drawn from suppfig6b_factor1_biopsy_age_data.R: Factor 1 score versus biopsy age in the full model and in biopsy-age refits
# (refit factor matched and sign-aligned to the full-model Factor 1), controls
# coloured. Spearman rho for all samples and disease biopsies only: BH-adjusted over the
# five factors for the full model, unadjusted for the refits (one test each). The linear
# fit is for visualisation only.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2g", p))
stat_line <- function(s, p_col, p_label) sprintf("rho = %.2f\n%s = %s", s$rho, p_label, fmt_p(s[[p_col]]))
panel_label <- function(all, disease, p_col, p_label) {
  sprintf("All, n = %d: %s\nDisease, n = %d: %s", all$n_samples, stat_line(all, p_col, p_label),
          disease$n_samples, stat_line(disease, p_col, p_label))
}
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 7, hjust = 0.5),
        legend.text = element_text(size = 7), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"), legend.key.size = unit(3, "mm"))

# 5-year bins of completed years, by bin rank (binned alternative)
bin_labels <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29")
scatter <- function(df, label, title, y_lab) {
  if ("biopsy_age_bin_rank" %in% names(df)) {
    # Binned alternative: boxplot per 5-year bin, points jittered along the bin axis only (seeded)
    df$bin <- factor(bin_labels[df$biopsy_age_bin_rank + 1], levels = bin_labels)
    set.seed(1)
    return(ggplot(df, aes(bin, score)) +
      annotation_custom(grid::textGrob(label, x = unit(1, "mm"), y = unit(1, "npc") - unit(0.5, "mm"), hjust = 0, vjust = 1,
                                       gp = grid::gpar(fontsize = 7, fontfamily = "Arial", lineheight = 0.9))) +
      geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
      geom_jitter(aes(colour = group), size = 1, width = 0.2, height = 0) +
      scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"), name = NULL) +
      scale_x_discrete(drop = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.64))) +
      labs(x = "Biopsy age (years, 5-year bins)", y = y_lab, title = title) +
      theme_7pt)
  }
  ggplot(df, aes(biopsy_age_years, score)) +
    annotation_custom(grid::textGrob(label, x = unit(1, "mm"), y = unit(1, "npc") - unit(0.5, "mm"), hjust = 0, vjust = 1,
                                     gp = grid::gpar(fontsize = 7, fontfamily = "Arial", lineheight = 0.9))) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50") +
    geom_point(aes(colour = group), size = 1) +
    scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.64))) +
    labs(x = "Biopsy age (years)", y = y_lab, title = title) +
    theme_7pt
}

# One row per model and sample with the model's statistics (suppfig6b_factor1_biopsy_age_data.R), in panel order
src <- read_csv(csv_in, show_col_types = FALSE)
models <- unique(src$model)
panels <- lapply(models, function(m) {
  df <- src %>% filter(model == m)
  st <- df %>% distinct(n_all, rho_all, p_all, n_disease, rho_disease, p_disease, p_type)
  p_label <- if (st$p_type == "unadjusted") "P" else "adj. P"
  st_all <- list(n_samples = st$n_all, rho = st$rho_all, p = st$p_all)
  st_dis <- list(n_samples = st$n_disease, rho = st$rho_disease, p = st$p_disease)
  scatter(df, panel_label(st_all, st_dis, "p", p_label), m, "Factor 1 score")
})

p <- wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
# Panel width as in a three-panel row of 17 cm
ggsave(plot_out, p, width = 17 / 3 * length(panels), height = 6.5, units = "cm", device = cairo_pdf, family = "Arial")
