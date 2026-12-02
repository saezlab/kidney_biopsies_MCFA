if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  base_factors_obs_csv <- snakemake@input[["base_factors_obs"]]
  check_csv <- snakemake@input[["check"]]
  score_pairs_csv <- snakemake@input[["score_pairs"]]
  base_loadings_csv <- snakemake@input[["base_loadings"]]
  loadings_csv <- snakemake@input[["loadings"]]
  loading_correlations_csv <- snakemake@input[["loading_correlations"]]
  r2_csv <- snakemake@input[["r2"]]
  scatter_view <- snakemake@params[["view"]]
  egfr_out <- snakemake@output[["egfr_plot"]]
  scores_out <- snakemake@output[["scores_plot"]]
  loadings_out <- snakemake@output[["loadings_plot"]]
  views_out <- snakemake@output[["views_plot"]]
} else {
  factors_obs_csv <- "results/MCFA/factors_obs~liana_hvg~5.csv"
  base_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  check_csv <- "results/rebuttal/lr_views/factor1_check.csv"
  score_pairs_csv <- "results/rebuttal/lr_views/score_pairs.csv"
  base_loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  loadings_csv <- "results/MCFA/loadings~liana_hvg~5.csv"
  loading_correlations_csv <- "results/rebuttal/lr_views/loading_correlations.csv"
  r2_csv <- "results/MCFA/r2_total~hvg~5.csv"
  scatter_view <- "PT"
  egfr_out <- "plots/figures/RebuttalLRViews/a_factor1_egfr.pdf"
  scores_out <- "plots/figures/RebuttalLRViews/b_factor1_scores.pdf"
  loadings_out <- "plots/figures/RebuttalLRViews/c_view_loadings.pdf"
  views_out <- "plots/figures/RebuttalLRViews/d_loading_r_per_view.pdf"
}

# RebuttalLRViews a-d: Factor 1 in the MCFA model with and without L-R views. a, Factor 1 versus
# eGFR in each model (Pearson r); b, c, Factor 1 scores and loadings in one view between the models
# (Pearson r); d, the loading r per cell-type view shared by both models, ordered by Factor 1 R²
# without L-R views. The L-R model's factor is the one matched and sign-aligned to Factor 1 without L-R views.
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
with_lr <- "with L-R views"
without_lr <- "without L-R views"
axis_title <- function(what, model) sprintf("Factor 1 %s,\n%s", what, model)

check <- read_csv(check_csv, show_col_types = FALSE)
orientation <- if (check$sign_flipped) -1 else 1

# Pearson r, as in Figure 2e
egfr_scatter <- function(df, model) {
  ct <- cor.test(df$score, df$egfr, method = "pearson")
  ggplot(df, aes(score, egfr)) +
    corner_label(sprintf("n = %d\nr = %.2f\nP = %s", nrow(df), unname(ct$estimate), fmt_p(ct$p.value))) +
    fit_line + geom_point(size = 1, colour = "grey30") + score_x +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
    labs(x = axis_title("score", model), y = "eGFR at biopsy\n(ml/min/1.73 m²)") +
    theme_7pt
}
egfr_lr <- read_csv(factors_obs_csv, show_col_types = FALSE) %>%
  transmute(score = .data[[check$new_factor]] * orientation, egfr = egfr_at_biopsy_final) %>%
  filter(is.finite(score), is.finite(egfr))
egfr_base <- read_csv(base_factors_obs_csv, show_col_types = FALSE) %>%
  transmute(score = Factor1, egfr = egfr_at_biopsy_final) %>%
  filter(is.finite(score), is.finite(egfr))
p_egfr_lr <- egfr_scatter(egfr_lr, with_lr)
p_egfr_base <- egfr_scatter(egfr_base, without_lr)

scores <- read_csv(score_pairs_csv, show_col_types = FALSE)
p_scores <- ggplot(scores, aes(base_score, new_score)) +
  corner_label(sprintf("n = %d\nr = %.2f", nrow(scores), check$score_cross_run_r)) +
  fit_line + geom_point(size = 1, colour = "grey30") + score_x +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = axis_title("score", without_lr), y = axis_title("score", with_lr)) +
  theme_7pt

loading_r <- read_csv(loading_correlations_csv, show_col_types = FALSE)
read_loadings <- function(path, factor, value) {
  read_csv(path, show_col_types = FALSE) %>%
    filter(view == scatter_view, Factor == factor) %>%
    transmute(variable, !!value := Loading)
}
loadings <- read_loadings(base_loadings_csv, "Factor1", "base") %>%
  inner_join(read_loadings(loadings_csv, check$new_factor, "new") %>% mutate(new = new * orientation), by = "variable")
view_r <- loading_r %>% filter(view == scatter_view)
p_loadings <- ggplot(loadings, aes(base, new)) +
  corner_label(sprintf("%s, %d genes\nr = %.2f", scatter_view, nrow(loadings), view_r$loading_r)) +
  geom_point(size = 0.3, colour = "grey30", alpha = 0.5) +
  fit_line +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = axis_title("loading", without_lr), y = axis_title("loading", with_lr)) +
  theme_7pt

# L-R views have no counterpart without L-R views, so only the shared cell-type views are compared
r2 <- read_csv(r2_csv, show_col_types = FALSE) %>% filter(Factor == "Factor1") %>% arrange(R2)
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

# Bar annotation: Factor 1 R² of each view without L-R views, rows aligned with the heatmap
p_r2 <- ggplot(r2 %>% mutate(View = factor(View, levels = view_order)), aes(R2, View)) +
  geom_col(fill = "grey60", width = 0.8) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)), breaks = scales::breaks_extended(n = 3)) +
  labs(x = sprintf("Factor 1 R² (%%),\n%s", without_lr), y = NULL) +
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
save_fixed(p_egfr_lr + p_egfr_base +
             plot_layout(widths = unit(c(panel_mm, panel_mm), "mm"), heights = unit(panel_mm, "mm")), egfr_out)
save_fixed(p_scores + scatter_size, scores_out)
save_fixed(p_loadings + scatter_size, loadings_out)
# Heatmap and R² bars side by side, loading r legend to their right
save_fixed(p_heatmap + p_r2 + plot_layout(widths = unit(c(cell_width_mm, 18), "mm"), heights = unit(panel_mm, "mm"),
                                          guides = "collect"), views_out)
