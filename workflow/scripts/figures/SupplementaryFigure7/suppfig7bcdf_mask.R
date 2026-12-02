if (exists("snakemake")) {
  views <- unlist(snakemake@params[["views"]])
  scatter_views <- unlist(snakemake@params[["scatter_views"]])
  inp <- snakemake@input
  out <- snakemake@output
} else {
  views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "IC", "Stromal", "EC", "Immune", "POD")
  scatter_views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
  d <- "results/figures/SupplementaryFigure7/"
  inp <- list(b_csv = paste0(d, "SuppFig7b_mask_genes.csv"), c_csv = paste0(d, "SuppFig7c_masked_score.csv"),
              d_csv = paste0(d, "SuppFig7d_masked_egfr.csv"), f_csv = paste0(d, "SuppFig7f_masked_loadings.csv"))
  p <- "plots/figures/SupplementaryFigure7/"
  out <- list(b = paste0(p, "SuppFig7b_mask_genes.pdf"), c = paste0(p, "SuppFig7c_masked_score.pdf"),
              d = paste0(p, "SuppFig7d_masked_egfr.pdf"), f = paste0(p, "SuppFig7f_masked_loadings.pdf"))
}

# Supplementary Fig 7b, c, d, f (formerly RebuttalAmbient2 a, b, c, e), drawn from suppfig7bcdf_mask_data.R: strict feature mask (expected ambient share of the pseudobulk counts >= 0.25,
# markers of the view's own cell type exempt), SoupX-corrected counts.
# b, genes kept and removed per view, with the removed genes of largest |Factor 1 loading|;
# c, Factor 1 score of the masked model vs the unmasked model; d, masked Factor 1 vs eGFR;
# f, Factor 1 loadings of the masked vs the unmasked model per view (genes in both), with the
#    removed genes below at their unmasked loading.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

red <- "#b2182b"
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

# f: genes kept and removed per view
per_view <- read_csv(inp$b_csv, show_col_types = FALSE)
counts <- bind_rows(per_view %>% transmute(view, masked = FALSE, n = n_kept),
                    per_view %>% transmute(view, masked = TRUE, n = n_removed)) %>%
  filter(n > 0) %>% arrange(view, masked) %>%
  mutate(status = factor(ifelse(masked, "Removed", "Kept"), levels = c("Removed", "Kept")),
         view = factor(view, levels = rev(views)))
removed_top <- per_view %>% filter(!is.na(top_removed_genes)) %>% transmute(view, genes = top_removed_genes)
totals <- counts %>% group_by(view) %>% summarise(total = sum(n), removed = sum(n[masked]), .groups = "drop") %>%
  left_join(removed_top %>% mutate(view = factor(view, levels = rev(views))), by = "view") %>%
  mutate(label = sprintf("%d%%  %s", round(100 * removed / total), genes))
p_f <- ggplot(counts, aes(n, view)) +
  geom_col(aes(fill = status), width = 0.7) +
  geom_text(data = totals, aes(x = total, label = label), hjust = 0, nudge_x = 80, size = 6 / .pt, family = "Arial") +
  scale_fill_manual(values = c(Removed = red, Kept = "grey70"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02)), breaks = scales::breaks_extended(n = 3)) +
  coord_cartesian(clip = "off") +
  labs(x = "Genes (HVGs)", y = NULL) +
  theme_7pt + theme(legend.position = "bottom", plot.margin = margin(2, 105, 2, 2))
save_fixed(p_f + plot_layout(widths = unit(22, "mm"), heights = unit(length(views) * 3.4, "mm")), out$b)

# g, h: masked Factor 1 vs unmasked Factor 1 and vs eGFR
scores <- read_csv(inp$c_csv, show_col_types = FALSE)
score_wide <- scores %>% transmute(Sample, unmasked = score_soupx, masked = score_soupx_masked)
score_r <- unique(scores$pearson_r)
p_g <- ggplot(score_wide, aes(unmasked, masked)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey60") +
  geom_point(size = 0.6, colour = "grey30") +
  corner(sprintf("n = %d\nr = %.2f", nrow(score_wide), score_r)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(x = "Factor 1 score (SoupX)", y = "Factor 1 score\n(SoupX + mask)") +
  theme_7pt
save_fixed(p_g + plot_layout(widths = unit(scatter_mm, "mm"), heights = unit(scatter_mm, "mm")), out$c)

egfr_src <- read_csv(inp$d_csv, show_col_types = FALSE)
egfr <- egfr_src %>% transmute(Sample, masked = score_soupx_masked, egfr)
st_h <- egfr_src %>% distinct(n, pearson_r, p_value)
ct_h <- list(estimate = st_h$pearson_r, p.value = st_h$p_value)
p_h <- ggplot(egfr, aes(masked, egfr)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.6, colour = "grey30") +
  corner(sprintf("n = %d\nr = %.2f\nP = %s", nrow(egfr), unname(ct_h$estimate), fmt_p(ct_h$p.value))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Factor 1 score\n(SoupX + mask)", y = "eGFR (ml/min/1.73 m²)") +
  theme_7pt
save_fixed(p_h + plot_layout(widths = unit(scatter_mm, "mm"), heights = unit(scatter_mm, "mm")), out$d)

# i: loadings per view; removed genes in a strip below, at their unmasked loading
f_src <- read_csv(inp$f_csv, show_col_types = FALSE)
unmasked <- f_src %>% transmute(view, gene, unmasked = loading_soupx, masked = removed, labelled)
shared <- f_src %>% filter(!is.na(loading_soupx_masked)) %>%
  transmute(view, gene, unmasked = loading_soupx, masked = removed, masked_loading = loading_soupx_masked)
loading_scatter <- function(v, first) {
  s <- shared %>% filter(view == v)
  rm <- unmasked %>% filter(view == v, masked)
  x_lim <- range(c(s$unmasked, rm$unmasked))
  top_rm <- rm %>% filter(labelled) %>% arrange(desc(abs(unmasked)))  # slice_max order, as when selected
  p_top <- ggplot(s, aes(unmasked, masked_loading)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey85") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey85") +
    geom_point(size = 0.3, colour = "grey30", alpha = 0.5, stroke = 0) +
    corner(sprintf("r = %.2f", cor(s$unmasked, s$masked_loading))) +
    scale_x_continuous(limits = x_lim, breaks = scales::breaks_extended(n = 3)) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 3), expand = expansion(mult = c(0.05, 0.2))) +
    labs(title = v, x = NULL, y = if (first) "Loading\n(SoupX + mask)" else NULL) +
    theme_7pt + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
                      plot.title = element_text(size = 7, hjust = 0.5))
  p_rm <- ggplot(rm, aes(unmasked, 0)) +
    geom_point(size = 0.3, colour = red, alpha = 0.6, stroke = 0, position = position_jitter(width = 0, height = 0.25, seed = 1)) +
    geom_text_repel(data = top_rm, aes(label = gene), size = 5 / .pt, family = "Arial", fontface = "italic", colour = red,
                    segment.size = 0.2, min.segment.length = 0, box.padding = 0.15, max.overlaps = Inf, seed = 1,
                    bg.color = "white", bg.r = 0.15, direction = "both", nudge_y = 1) +
    scale_x_continuous(limits = x_lim, breaks = scales::breaks_extended(n = 3)) +
    scale_y_continuous(limits = c(-0.4, 1.6), breaks = 0, labels = if (first) "Removed" else "") +
    labs(x = "Loading (SoupX)", y = NULL) +
    theme_7pt + theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), axis.text.y = element_text(colour = red))
  list(p_top, p_rm)
}
# One grid (scatters above, removed genes below): patchwork cannot nest layouts of fixed size
cells <- lapply(seq_along(scatter_views), function(k) loading_scatter(scatter_views[k], k == 1))
p_i <- wrap_plots(c(lapply(cells, `[[`, 1), lapply(cells, `[[`, 2)), nrow = 2) +
  plot_layout(widths = unit(rep(17, length(cells)), "mm"), heights = unit(c(scatter_mm - 6, 7), "mm"))
save_fixed(p_i, out$f)

