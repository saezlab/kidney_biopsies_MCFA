if (exists("snakemake")) {
  egfr_csv <- snakemake@input[["egfr_csv"]]
  scores_csv <- snakemake@input[["scores_csv"]]
  loadings_in_csv <- snakemake@input[["loadings_csv"]]
  views_csv <- snakemake@input[["views_csv"]]
  scatter_view <- snakemake@params[["view"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  egfr_csv <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_egfr.csv"
  scores_csv <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_scores.csv"
  loadings_in_csv <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_pt_loadings.csv"
  views_csv <- "results/figures/SupplementaryFigure6/SuppFig6c_refit_loading_r_per_view.csv"
  scatter_view <- "PT"
  plot_out <- "plots/figures/SupplementaryFigure6/SuppFig6c_refit_under10.pdf"
}

# Supplementary Fig 6c (formerly RebuttalBiopsyAge d [F04]), drawn from suppfig6c_refit_under10_data.R: Factor 1 in a biopsy-age refit. Refit Factor 1 versus eGFR (Pearson r, as in
# Figure 2e), refit versus full-model Factor 1 scores and loadings in one
# view (Pearson r), and the per-view loading r, views ordered by full-model Factor 1 R².
# The refit factor is the one matched and sign-aligned to the full-model Factor 1.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2g", p))
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        legend.key.size = unit(3, "mm"))
corner_label <- function(label) {
  annotation_custom(grid::textGrob(label, x = unit(1, "mm"), y = unit(1, "npc") - unit(0.5, "mm"), hjust = 0, vjust = 1,
                                   gp = grid::gpar(fontsize = 7, fontfamily = "Arial", lineheight = 0.9)))
}
fit_line <- geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50")
group_colours <- scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"), name = NULL)

# One CSV per component (suppfig6c_refit_under10_data.R)
egfr <- read_csv(egfr_csv, show_col_types = FALSE)
egfr_stats <- egfr %>% distinct(n, pearson_r, p_value)
egfr_ct <- list(estimate = egfr_stats$pearson_r, p.value = egfr_stats$p_value)
p_egfr <- ggplot(egfr, aes(score, egfr)) +
  corner_label(sprintf("n = %d\nr = %.2f\nP = %s", nrow(egfr), unname(egfr_ct$estimate), fmt_p(egfr_ct$p.value))) +
  fit_line + geom_point(aes(colour = group), size = 1) + group_colours +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Factor 1 score, refit", y = "eGFR at biopsy\n(ml/min/1.73 m²)") +
  theme_7pt

scores <- read_csv(scores_csv, show_col_types = FALSE)
score_r <- unique(scores$pearson_r)
p_scores <- ggplot(scores, aes(base_score, new_score)) +
  corner_label(sprintf("n = %d\nr = %.2f", nrow(scores), score_r)) +
  fit_line + geom_point(aes(colour = group), size = 1) + group_colours +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Factor 1 score, full model", y = "Factor 1 score, refit") +
  theme_7pt

loading_r <- read_csv(views_csv, show_col_types = FALSE)
loadings <- read_csv(loadings_in_csv, show_col_types = FALSE) %>%
  filter(view == scatter_view) %>% transmute(variable = gene, base = loading_full_model, new = loading_refit)
view_r <- loading_r %>% filter(view == scatter_view)
p_loadings <- ggplot(loadings, aes(base, new)) +
  corner_label(sprintf("%s, %d genes\nr = %.2f", scatter_view, nrow(loadings), view_r$loading_r)) +
  geom_point(size = 0.3, colour = "grey30", alpha = 0.5) +
  fit_line +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = "Factor 1 loading, full model", y = "Factor 1 loading, refit") +
  theme_7pt

view_order <- loading_r %>% arrange(factor1_r2_full_model) %>% pull(view)
# Square cells; the heatmap height sets the scatter height. Values printed beside the cells
cell_mm <- 3.8
p_heatmap <- ggplot(loading_r %>% mutate(view = factor(view, levels = view_order)), aes(x = 1, y = view, fill = loading_r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", loading_r)), x = 1.6, hjust = 0, size = 7 / .pt, family = "Arial") +
  scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0.5, 1), oob = scales::squish,
                      name = "Loading r", breaks = c(0.5, 1), guide = guide_colourbar(title.vjust = 0.9)) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_fixed(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_7pt +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        plot.margin = margin(5.5, 22, 5.5, 2), legend.key.width = unit(4, "mm"), legend.key.height = unit(2.5, "mm"))

panel_mm <- cell_mm * nrow(loading_r)
p <- p_egfr + p_scores + p_loadings + p_heatmap +
  plot_layout(nrow = 1, guides = "collect",
              widths = unit(c(1, 1, 1, cell_mm), c("null", "null", "null", "mm")), heights = unit(panel_mm, "mm")) &
  theme(legend.position = "bottom")
ggsave(plot_out, p, width = 17, height = 6, units = "cm", device = cairo_pdf, family = "Arial")
