if (exists("snakemake")) {
  factors_obs_csv <- snakemake@input[["factors_obs"]]
  checks <- unlist(snakemake@input[["checks"]])
  loadings <- unlist(snakemake@input[["loadings"]])
  models <- unlist(snakemake@params[["models"]])
  views <- unlist(snakemake@params[["views"]])
  top_n <- snakemake@params[["top_n"]]
  out <- snakemake@output
} else {
  models <- c("uncorrected~unmasked", "soupx~unmasked")
  factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  checks <- sprintf("results/ambient/compare/factor1_check~%s.csv", models)
  loadings <- sprintf("results/ambient/mcfa/loadings~%s.csv", models)
  views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "IC", "Stromal", "EC", "Immune", "POD")
  top_n <- 50
  out <- list(b = "plots/figures/RebuttalAmbient1/b_factor1_egfr.pdf",
              c = "plots/figures/RebuttalAmbient1/c_view_loading_r.pdf",
              d = "plots/figures/RebuttalAmbient1/d_view_jaccard.pdf",
              csv = "results/ambient/compare/view_similarity.csv")
}

# RebuttalAmbient1 b-d: ambient RNA correction (panel a is Supplementary Fig 7a).
# b, paper-model Factor 1 vs eGFR (Pearson);
# c, d, similarity of Factor 1 loadings between views, on uncorrected vs SoupX-corrected counts (same
#    nuclei, genes and settings): per view, the mean over the other views of c, Pearson r of the
#    loadings (genes in both views) and d, Jaccard index of the top 50 genes by |loading|.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

model_label <- c("uncorrected~unmasked" = "Uncorrected", "soupx~unmasked" = "SoupX")
model_colour <- c(Uncorrected = "grey60", SoupX = "black")
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        strip.text = element_text(size = 7), strip.background = element_blank(), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2f", p))
corner <- function(label) {
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1, label = label, size = 7 / .pt,
           family = "Arial", lineheight = 0.9)
}
scatter_mm <- 28

# b: paper-model Factor 1 vs eGFR
obs <- read_csv(factors_obs_csv, show_col_types = FALSE) %>%
  select(Sample, score = Factor1, egfr = egfr_at_biopsy_final)
egfr <- obs %>% filter(is.finite(egfr))
ct <- cor.test(egfr$score, egfr$egfr)
p_b <- ggplot(egfr, aes(score, egfr)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.6, colour = "grey30") +
  corner(sprintf("n = %d\nr = %.2f\nP = %s", nrow(egfr), unname(ct$estimate), fmt_p(ct$p.value))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Factor 1 score", y = "eGFR (ml/min/1.73 m²)") +
  theme_7pt
save_fixed(p_b + plot_layout(widths = unit(scatter_mm, "mm"), heights = unit(scatter_mm, "mm")), out$b)

# c, d: between-view similarity of Factor 1 loadings per model (matched and oriented to the paper model)
factor1_loadings <- function(i) {
  ck <- read_csv(checks[i], show_col_types = FALSE)
  read_csv(loadings[i], show_col_types = FALSE) %>%
    filter(Factor == ck$new_factor, view %in% views) %>%
    transmute(model = models[i], view, gene = variable, loading = Loading * ifelse(ck$sign_flipped, -1, 1))
}
pair_values <- function(df) {
  wide <- df %>% select(gene, view, loading) %>% pivot_wider(names_from = view, values_from = loading)
  r <- cor(as.matrix(wide[, views]), use = "pairwise.complete.obs")
  top <- lapply(setNames(views, views), function(v) {
    df %>% filter(view == v) %>% slice_max(abs(loading), n = top_n, with_ties = FALSE) %>% pull(gene)
  })
  expand_grid(a = views, b = views) %>% filter(a != b) %>%
    mutate(r = r[cbind(a, b)],
           jaccard = mapply(function(x, y) length(intersect(top[[x]], top[[y]])) / length(union(top[[x]], top[[y]])), a, b))
}
pairs <- bind_rows(lapply(seq_along(models), function(i) pair_values(factor1_loadings(i)) %>% mutate(model = models[i])))
per_view <- pairs %>% group_by(model, view = a) %>%
  summarise(mean_r = mean(r), mean_jaccard = mean(jaccard), .groups = "drop")
overall <- pairs %>% filter(match(a, views) < match(b, views)) %>% group_by(model) %>%
  summarise(view = "all pairs", mean_r = mean(r), mean_jaccard = mean(jaccard), .groups = "drop")
write_csv(bind_rows(per_view, overall), out$csv)
print(overall)

dot_df <- per_view %>% mutate(model = factor(model_label[model], levels = model_label),
                              view = factor(view, levels = rev(views)))
similarity_panel <- function(value, xlab, show_views) {
  p <- ggplot(dot_df, aes(.data[[value]], view)) +
    geom_line(aes(group = view), linewidth = 0.3, colour = "grey75") +
    geom_point(aes(colour = model), size = 1) +
    scale_colour_manual(values = model_colour, name = NULL, guide = guide_legend(ncol = 1)) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 3)) +
    labs(x = xlab, y = NULL) +
    theme_7pt + theme(legend.position = "bottom", panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey92"))
  # One legend for c and d, under c
  if (!show_views) p <- p + theme(axis.text.y = element_blank(), legend.position = "none")
  p + plot_layout(widths = unit(22, "mm"), heights = unit(length(views) * 3.4, "mm"))
}
save_fixed(similarity_panel("mean_r", "Mean loading r\nwith other views", TRUE), out$c)
save_fixed(similarity_panel("mean_jaccard", sprintf("Mean top-%d Jaccard\nwith other views", top_n), FALSE), out$d)
