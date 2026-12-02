# Supplementary Fig 27a-c (formerly RebuttalAmbient3 a-c), drawn from suppfig27_xenium_factor1_data.R: a, overall
# Xenium Factor 1 score vs snRNA-seq Factor 1 of the same biopsies; b, vs eGFR, controls marked; c, per-cell-type
# Factor 1 scores correlated between the cell types of Figure 3a (all Spearman).
if (exists("snakemake")) {
  inp <- snakemake@input
  heat_views <- unlist(snakemake@params[["heat_views"]])
  out <- snakemake@output
} else {
  d <- "results/figures/SupplementaryFigure27/"
  inp <- list(a_csv = paste0(d, "SuppFig27a_xenium_snrna.csv"), b_csv = paste0(d, "SuppFig27b_xenium_egfr.csv"),
              c_csv = paste0(d, "SuppFig27c_xenium_view_r.csv"))
  heat_views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
  p <- "plots/figures/SupplementaryFigure27/"
  out <- list(a = paste0(p, "SuppFig27a_xenium_snrna.pdf"), b = paste0(p, "SuppFig27b_xenium_egfr.pdf"),
              c = paste0(p, "SuppFig27c_xenium_view_scores.pdf"))
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

red <- "#b2182b"
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        strip.text = element_text(size = 7), strip.background = element_blank(), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
heat_theme <- theme(axis.line = element_blank(), axis.ticks = element_blank(),
                    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
bottom_bar <- theme(legend.position = "bottom", legend.key.width = unit(5, "mm"), legend.key.height = unit(2, "mm"),
                    legend.margin = margin(0, 3, 0, 3))
# Text is measured on a cairo device with Arial, as in the saved PDFs (the default pdf device cannot
# measure plotmath labels in Arial)
invisible(cairo_pdf(tempfile(fileext = ".pdf"), family = "Arial"))
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.0e", p), sprintf("%.2g", p))

corner <- function(x, y) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1, size = 7 / .pt, family = "Arial", lineheight = 0.9,
           label = sprintf("n = %d\nr = %.2f\nP = %s", sum(is.finite(x) & is.finite(y)), unname(ct$estimate), fmt_p(ct$p.value)))
}
score_mm <- 28
g_df <- read_csv(inp$a_csv, show_col_types = FALSE) %>% transmute(sample_id, snrna = snrna_factor1, overall = xenium_factor1)
p_g <- ggplot(g_df, aes(snrna, overall)) +
  geom_point(size = 0.6, colour = "grey30", stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "black") +
  corner(g_df$snrna, g_df$overall) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "snRNA-seq Factor 1 score", y = "Xenium Factor 1 score") +
  theme_7pt
save_fixed(p_g + plot_layout(widths = unit(score_mm, "mm"), heights = unit(score_mm, "mm")), out$a)

h_df <- read_csv(inp$b_csv, show_col_types = FALSE) %>% transmute(sample_id, overall = xenium_factor1, eGFR_at_biopsy, group)
p_h <- ggplot(h_df, aes(overall, eGFR_at_biopsy)) +
  geom_point(aes(colour = group), size = 0.6, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "black") +
  corner(h_df$overall, h_df$eGFR_at_biopsy) +
  scale_colour_manual(values = c(Control = "#E69F00", Disease = "grey30"), name = NULL,
                      guide = guide_legend(override.aes = list(size = 1.5))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "Xenium Factor 1 score", y = "eGFR (ml/min/1.73 m²)") +
  theme_7pt + theme(legend.position = "bottom")
save_fixed(p_h + plot_layout(widths = unit(score_mm, "mm"), heights = unit(score_mm, "mm")), out$b)

# c: Spearman r between views (lower triangle), as drawn
i_df <- read_csv(inp$c_csv, show_col_types = FALSE) %>%
  transmute(a = factor(view_row, levels = heat_views), b = factor(view_column, levels = heat_views), r = spearman_r)
message(sprintf("Median Spearman r between views: %.2f", median(i_df$r)))
p_i <- ggplot(i_df, aes(b, a, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r), colour = r > 0.7), size = 6 / .pt, family = "Arial") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_gradient(low = "white", high = red, limits = c(0, 1.001), breaks = c(0, 0.5, 1), name = "Spearman r",
                      guide = guide_colourbar(title.position = "top")) +
  scale_x_discrete(limits = heat_views[-length(heat_views)]) +
  scale_y_discrete(limits = rev(heat_views[-1])) +
  labs(x = NULL, y = NULL) +
  theme_7pt + heat_theme + bottom_bar
n_tiles <- length(heat_views) - 1
save_fixed(p_i + plot_layout(widths = unit(n_tiles * 6, "mm"), heights = unit(n_tiles * 6, "mm")), out$c)
