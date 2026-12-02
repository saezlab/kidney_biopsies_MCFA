if (exists("snakemake")) {
  egfr_csv <- snakemake@input[["egfr_csv"]]
  scores_csv <- snakemake@input[["scores_csv"]]
  loadings_in_csv <- snakemake@input[["loadings_csv"]]
  views_csv <- snakemake@input[["views_csv"]]
  scatter_view <- snakemake@params[["view"]]
  egfr_out <- snakemake@output[["egfr_plot"]]
  scores_out <- snakemake@output[["scores_plot"]]
  loadings_out <- snakemake@output[["loadings_plot"]]
  views_out <- snakemake@output[["views_plot"]]
} else {
  egfr_csv <- "results/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.csv"
  scores_csv <- "results/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.csv"
  loadings_in_csv <- "results/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.csv"
  views_csv <- "results/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.csv"
  scatter_view <- "PT"
  egfr_out <- "plots/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.pdf"
  scores_out <- "plots/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.pdf"
  loadings_out <- "plots/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.pdf"
  views_out <- "plots/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.pdf"
}

# Supplementary Fig 5a-d (formerly RebuttalExcludeControls a-d), drawn from suppfig5_exclude_controls_data.R: Factor 1 in the MCFA model with and without controls. a, Factor 1
# versus eGFR in each model (Pearson r, on all samples of each model), controls coloured; b, c, Factor 1 scores
# and loadings in one view between the models (Pearson r, shared samples); d, the loading r per
# view, ordered by Factor 1 R² with controls. The refit's factor is the one matched and
# sign-aligned to Factor 1 with controls.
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
# Three scatters share 17 cm, so axis titles take two lines and score axes get about three breaks
score_x <- scale_x_continuous(breaks = scales::breaks_extended(n = 3))
with_controls <- "with controls"
without_controls <- "without controls"
axis_title <- function(what, model) sprintf("Factor 1 %s,\n%s", what, model)

group_colours <- scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"), name = NULL)

# Pearson r, as in Figure 2e
egfr_scatter <- function(df, model) {
  ct <- cor.test(df$score, df$egfr, method = "pearson")
  ggplot(df, aes(score, egfr)) +
    corner_label(sprintf("n = %d\nr = %.2f\nP = %s", nrow(df), unname(ct$estimate), fmt_p(ct$p.value))) +
    fit_line + geom_point(aes(colour = group), size = 1) + group_colours + score_x +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
    labs(x = axis_title("score", model), y = "eGFR at biopsy\n(ml/min/1.73 m²)") +
    theme_7pt
}
# Samples per model (suppfig5_exclude_controls_data.R)
egfr_all <- read_csv(egfr_csv, show_col_types = FALSE)
egfr_refit <- egfr_all %>% filter(model == without_controls) %>% select(score, egfr, group)
egfr_base <- egfr_all %>% filter(model == with_controls) %>% select(score, egfr, group)
# The refit has no controls, so only the full model's scatter carries the legend
p_egfr_refit <- egfr_scatter(egfr_refit, without_controls) +
  guides(colour = "none")
p_egfr_base <- egfr_scatter(egfr_base, with_controls)

scores <- read_csv(scores_csv, show_col_types = FALSE)
score_r <- unique(scores$pearson_r)
p_scores <- ggplot(scores, aes(base_score, new_score)) +
  corner_label(sprintf("n = %d\nr = %.2f", nrow(scores), score_r)) +
  fit_line + geom_point(size = 1, colour = "grey30") + score_x +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = axis_title("score", with_controls), y = axis_title("score", without_controls)) +
  theme_7pt

loading_r <- read_csv(views_csv, show_col_types = FALSE)
loadings <- read_csv(loadings_in_csv, show_col_types = FALSE) %>%
  filter(view == scatter_view) %>% transmute(variable = gene, base = loading_with_controls, new = loading_without_controls)
view_r <- loading_r %>% filter(view == scatter_view)
p_loadings <- ggplot(loadings, aes(base, new)) +
  corner_label(sprintf("%s, %d genes\nr = %.2f", scatter_view, nrow(loadings), view_r$loading_r)) +
  geom_point(size = 0.3, colour = "grey30", alpha = 0.5) +
  fit_line +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = axis_title("loading", with_controls), y = axis_title("loading", without_controls)) +
  theme_7pt

# Both models have the same ten cell-type views
r2 <- loading_r %>% transmute(View = view, R2 = factor1_r2_with_controls) %>% arrange(R2)
view_order <- r2$View
# The heatmap height sets the height of every panel; cells are wide enough for the r values inside them
cell_mm <- 3.8
cell_width_mm <- 7
p_heatmap <- ggplot(loading_r %>% mutate(view = factor(view, levels = view_order)), aes(x = 1, y = view, fill = loading_r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", loading_r), colour = loading_r > 0.8), size = 7 / .pt, family = "Arial") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0.5, 1), oob = scales::squish,
                      name = "Loading r", breaks = c(0.5, 1), guide = guide_colourbar(
                        title.position = "top",
                        theme = theme(legend.key.width = unit(2.5, "mm"), legend.key.height = unit(8, "mm")))) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_7pt +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        plot.margin = margin(5.5, 2, 5.5, 2), legend.position = "right", legend.direction = "vertical")

# Bar annotation: Factor 1 R² of each view with controls, rows aligned with the heatmap
p_r2 <- ggplot(r2 %>% mutate(View = factor(View, levels = view_order)), aes(R2, View)) +
  geom_col(fill = "grey60", width = 0.8) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)), breaks = scales::breaks_extended(n = 3)) +
  labs(x = sprintf("Factor 1 R² (%%),\n%s", with_controls), y = NULL) +
  theme_7pt +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())

# Panels are saved at their natural size around fixed plot bodies, so the scatters match in
# size across panels and the heatmap rows are cell_mm high
panel_mm <- cell_mm * nrow(loading_r)
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
scatter_size <- plot_layout(widths = unit(panel_mm, "mm"), heights = unit(panel_mm, "mm"))
# Control legend below the pair
save_fixed(p_egfr_base + p_egfr_refit +
             plot_layout(widths = unit(c(panel_mm, panel_mm), "mm"), heights = unit(panel_mm, "mm"), guides = "collect") &
             theme(legend.position = "bottom"), egfr_out)
save_fixed(p_scores + scatter_size, scores_out)
save_fixed(p_loadings + scatter_size, loadings_out)
# Heatmap and R² bars side by side, loading r legend to their right
save_fixed(p_heatmap + p_r2 + plot_layout(widths = unit(c(cell_width_mm, 18), "mm"), heights = unit(panel_mm, "mm"),
                                          guides = "collect"), views_out)
