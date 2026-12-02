if (exists("snakemake")) {
  similarity_csv <- snakemake@input[["similarity_csv"]]
  scores_csv <- snakemake@input[["scores_csv"]]
  r2_csv <- snakemake@input[["r2_csv"]]
  c_layout_csv <- snakemake@input[["c_layout"]]
  refits <- snakemake@params[["refits"]]
  scores_out <- snakemake@output[["scores_plot"]]
  r2_scatter_out <- snakemake@output[["r2_scatter_plot"]]
  similarity_out <- snakemake@output[["similarity_plot"]]
} else {
  refits <- c("MN", "IgAN", "FSGS", "DN", "TIN")
  d <- "results/figures/SupplementaryFigure26/"
  similarity_csv <- paste0(d, "SuppFig26a_factor_similarity.csv")
  scores_csv <- paste0(d, "SuppFig26b_factor1_scores.csv")
  r2_csv <- paste0(d, "SuppFig26d_r2_vs_loading_r.csv")
  c_layout_csv <- "results/rebuttal/disease_refits_union/c_heatmap_body.csv"
  p <- "plots/figures/SupplementaryFigure26/"
  scores_out <- paste0(p, "SuppFig26b_factor1_scores.pdf")
  r2_scatter_out <- paste0(p, "SuppFig26d_r2_vs_loading_r.pdf")
  similarity_out <- paste0(p, "SuppFig26a_factor_similarity.pdf")
}

# Supplementary Fig 26a, b, d (formerly RebuttalDiseaseRefits a, b, d), drawn from suppfig26abd_disease_refits_data.R: Factor 1 in five-factor MCFA refits on one disease plus the
# controls. In each refit, the factor matched to full-model Factor 1 (compare_disease_refit)
# is sign-aligned to it. a, similarity (score r x loading r, as in the factor robustness
# figure) of every refit factor to every full-model factor, with the mean R² of each refit
# factor above; b, matched factor versus full-model Factor 1 scores (Pearson r), one scatter
# per refit under its block in a (a and b are drawn as one grid so that their columns line up,
# then saved as two panels); d, the matched factor's R² in each view versus its loading r with
# full-model Factor 1, one point per view and refit, with its plot body aligned with the
# heatmap body of c. Panel c is drawn by suppfig26c_refit_overview.R.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        plot.title = element_text(size = 7, hjust = 0.5), strip.text = element_text(size = 7),
        strip.background = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        legend.key.size = unit(3, "mm"))
corner_label <- function(label) {
  annotation_custom(grid::textGrob(label, x = unit(1, "mm"), y = unit(1, "npc") - unit(0.5, "mm"), hjust = 0, vjust = 1,
                                   gp = grid::gpar(fontsize = 7, fontfamily = "Arial", lineheight = 0.9)))
}
fit_line <- geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50")
group_colours <- scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"), name = NULL)
factor_number <- function(f) sub("Factor", "", f)

# Similarity table, refit vs full-model scores and per-view R2 / loading r (suppfig26abd_disease_refits_data.R)
similarity <- read_csv(similarity_csv, show_col_types = FALSE)
refit_obs <- read_csv(scores_csv, show_col_types = FALSE)
refit_obs <- refit_obs %>% select(refit, Sample, score, group, base_score)

# b: matched factor versus full-model Factor 1 on the samples of the refit; small panels, so
# only r in the corner; the grid collects the axis titles
score_scatter <- function(r) {
  df <- refit_obs %>% filter(refit == r)
  score_r <- cor(df$base_score, df$score)
  ggplot(df, aes(base_score, score)) +
    corner_label(sprintf("r = %.2f", score_r)) +
    fit_line + geom_point(aes(colour = group), size = 0.8) + group_colours +
    scale_x_continuous(limits = range(refit_obs$base_score), breaks = c(-0.4, 0, 0.4), labels = c("−0.4", "0", "0.4")) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3), labels = function(x) sub("^-", "−", x),
                       expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = "Full-model Factor 1 score", y = "Matched refit\nfactor score") +
    theme_7pt
}

# d: the matched factor's R² in each view versus loading r, coloured by cell type with the
# level-1 colours of Figure 1
view_colours <- c(PT = "#C05A3A", TAL = "#C2B35A", DCT = "#3F8D3A", CNT_PC = "#6BD868", IC = "#3D8F93",
                  Stromal = "#7C55A5", EC = "#5E8FBA", Immune = "#C83FA8", POD = "#D8908C", PEC = "#E8B1AA")
share_points <- read_csv(r2_csv, show_col_types = FALSE) %>%
  select(refit, view, loading_r, R2) %>%
  mutate(view = factor(view, levels = names(view_colours)))
# The extremes discussed in the text are labelled with their refit; the other points get an
# empty label so the labels avoid them
share_points <- share_points %>%
  mutate(label = if_else((view == "POD" & refit %in% c("TIN", "FSGS")) | (view == "PT" & refit %in% c("DN", "TIN")),
                         paste0(refit, ": ", view), ""),
         # The two PT labels are pushed apart (up / down) so that their leaders do not cross
         nudge_x = if_else(view == "PT" & refit %in% c("DN", "TIN"), -4, 0),
         nudge_y = case_when(view == "PT" & refit == "TIN" ~ 0.07, view == "PT" & refit == "DN" ~ -0.07, TRUE ~ 0))
p_r2_scatter <- ggplot(share_points, aes(R2, loading_r)) +
  geom_point(aes(colour = view), size = 1) +
  ggrepel::geom_text_repel(aes(label = label), nudge_x = share_points$nudge_x, nudge_y = share_points$nudge_y,
                           size = 6 / .pt, family = "Arial", min.segment.length = 0,
                           segment.size = 0.2, box.padding = 0.5, point.padding = 0.2, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = view_colours, name = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  scale_x_continuous(limits = c(0, NA)) +
  scale_y_continuous(limits = c(0.3, 1), breaks = c(0.4, 0.6, 0.8, 1)) +
  labs(x = "Matched refit factor R² (%)", y = "Loading r with\nfull-model Factor 1") +
  theme_7pt +
  theme(legend.position = "right", legend.key.spacing.y = unit(0, "mm"))

# a: one small heatmap per refit (rows full-model factors, columns refit factors in MOFA order)
# with the refit factors' mean R² above. The product is independent of the arbitrary sign of
# each MOFA factor
similarity_fill <- scale_fill_gradient2(low = "blue", mid = "#EEEEEE", high = "red", limits = c(-1, 1),
                                        name = "Similarity", breaks = c(-1, 0, 1))
similarity_block <- function(r, first, middle) {
  df <- similarity %>% filter(refit == r) %>%
    mutate(base_factor = factor(factor_number(base_factor), levels = 5:1),
           refit_factor = factor(factor_number(refit_factor), levels = 1:5))
  bars <- df %>% distinct(refit_factor, refit_mean_r2)
  p_bars <- ggplot(bars, aes(refit_factor, refit_mean_r2)) +
    geom_col(fill = "grey60", width = 0.8) +
    scale_y_continuous(limits = c(0, max(similarity$refit_mean_r2)), expand = expansion(mult = c(0, 0.05)),
                       breaks = scales::breaks_extended(n = 2)) +
    labs(title = r, x = NULL, y = if (first) "Mean\nR² (%)" else NULL) +
    theme_7pt +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
  p_tiles <- ggplot(df, aes(refit_factor, base_factor, fill = similarity)) +
    geom_tile(colour = "white") +
    similarity_fill +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = if (middle) "Refit factor" else NULL, y = if (first) "Full-model\nfactor" else NULL) +
    theme_7pt +
    theme(axis.line = element_blank(), axis.ticks = element_blank())
  if (!first) {
    p_bars <- p_bars + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    p_tiles <- p_tiles + theme(axis.text.y = element_blank())
  }
  list(p_bars, p_tiles)
}

# Panels are saved at their natural size around fixed plot bodies
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
# d: square plot body as high as the heatmap body of c and starting at the same height on the
# page (the assembler aligns the tops of c and d)
c_body <- read.csv(c_layout_csv)
# (the margin is set on the plot only, and the outer patchwork margin is removed)
save_fixed(p_r2_scatter + theme(plot.margin = margin(c_body$top_mm, 2, 2, 2, unit = "mm")) +
             plot_layout(widths = unit(c_body$height_mm, "mm"), heights = unit(c_body$height_mm, "mm")) +
             plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0))), r2_scatter_out)

# a and b: one grid with a column per refit (bars, similarity heatmap, spacer, score scatter)
# and a legend column on the right, so the scatters sit under their heatmaps. The grid is drawn
# once and cut in the middle of the spacer row into the two panel PDFs.
block_mm <- 21.5
spacer_mm <- 6
legend_of <- function(p) {
  g <- ggplotGrob(p + theme(legend.position = "right"))
  boxes <- which(grepl("guide-box", g$layout$name) & vapply(g$grobs, inherits, logical(1), "gtable"))
  g$grobs[[boxes[1]]]
}
blocks <- lapply(seq_along(refits), function(i) similarity_block(refits[i], i == 1, i == ceiling(length(refits) / 2)))
middle_refit <- refits[ceiling(length(refits) / 2)]
scatters <- lapply(seq_along(refits), function(i) {
  p <- score_scatter(refits[i])
  p + labs(x = if (refits[i] == middle_refit) "Full-model Factor 1 score" else NULL,
           y = if (i == 1) "Matched refit\nfactor score" else NULL)
})
no_legend <- theme(legend.position = "none")
cells <- c(
  lapply(blocks, function(b) b[[1]] + no_legend), list(plot_spacer()),
  lapply(blocks, function(b) b[[2]] + no_legend), list(wrap_elements(full = legend_of(blocks[[1]][[2]]))),
  rep(list(plot_spacer()), length(refits) + 1),
  lapply(scatters, function(p) p + no_legend),
  # The legend column is narrow, so the disease label takes two lines
  list(wrap_elements(full = legend_of(scatters[[1]] + scale_colour_manual(
    values = c("Control" = "#E69F00", "Disease biopsy" = "grey30"),
    labels = c("Control" = "Control", "Disease biopsy" = "Disease\nbiopsy"), name = NULL))))
)
ab <- wrap_plots(cells, ncol = length(refits) + 1, byrow = TRUE) +
  plot_layout(widths = unit(c(rep(block_mm, length(refits)), 14), "mm"),
              heights = unit(c(10, block_mm, spacer_mm, block_mm), "mm")) +
  plot_annotation(title = "Refit (+ controls)",
                  theme = theme(plot.title = element_text(family = "Arial", size = 7, hjust = 0.5))) &
  theme(plot.margin = margin(2, 3, 2, 2))
g_ab <- patchwork::patchworkGrob(ab)
heights_mm <- grid::convertHeight(g_ab$heights, "mm", valueOnly = TRUE)
width_mm <- grid::convertWidth(sum(g_ab$widths), "mm", valueOnly = TRUE)
spacer_row <- which(abs(heights_mm - spacer_mm) < 1e-6)
stopifnot(length(spacer_row) == 1)
cut_mm <- sum(heights_mm[seq_len(spacer_row - 1)]) + spacer_mm / 2
draw_part <- function(path, top_mm, height_mm) {
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width_mm / 10, height_mm / 10))
  cairo_pdf(path, width = width_mm / 25.4, height = height_mm / 25.4, family = "Arial")
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(x = 0, y = unit(1, "npc") + unit(top_mm, "mm"), just = c("left", "top"),
                                    width = unit(width_mm, "mm"), height = unit(sum(heights_mm), "mm")))
  grid::grid.draw(g_ab)
  grid::popViewport()
  invisible(dev.off())
}
draw_part(similarity_out, 0, cut_mm)
draw_part(scores_out, cut_mm, sum(heights_mm) - cut_mm)
