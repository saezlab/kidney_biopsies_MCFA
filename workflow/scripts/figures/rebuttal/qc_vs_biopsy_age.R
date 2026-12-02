if (exists("snakemake")) {
  # The data rule writes the plotted values with their statistics (source); the plot rule draws from it
  csv <- snakemake@input[["csv"]]
  stats_csv <- snakemake@input[["stats"]]
  source_in <- snakemake@input[["source"]]
  source_out <- snakemake@output[["source"]]
  plot_out <- snakemake@output[["plot"]]
  # biopsy_age_years (exact, not published) or biopsy_age_bin_rank (5-year bins, published)
  age_column <- if (is.null(snakemake@params[["age_column"]])) "biopsy_age_years" else snakemake@params[["age_column"]]
} else {
  csv <- NULL
  stats_csv <- NULL
  source_in <- "results/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age.csv"
  source_out <- NULL
  plot_out <- "plots/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age.pdf"
  age_column <- "biopsy_age_years"
}
stopifnot(age_column %in% c("biopsy_age_years", "biopsy_age_bin_rank"))
# 5-year bins of completed years, by bin rank
bin_labels <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29")

# Supplementary Fig 2c / 6a: per-sample snRNA-seq library quality versus biopsy age, one scatter per metric
# (Spearman rho, BH-adjusted P from the upstream test; linear fit for visualisation only).
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.2g", p))
stat_line <- function(rho, p_adj) sprintf("rho = %.2f\nadj. P = %s", rho, fmt_p(p_adj))

labels <- c(nCount_RNA = "Median UMIs per nucleus", nFeature_RNA = "Median genes per nucleus",
            n_cells = "Nuclei per sample", pct_counts_mt = "Median mitochondrial fraction",
            scDblFinder.score = "Median doublet score")

if (is.null(source_in)) {
  # n_cells is stored as its own metric row; pct_counts_mt is a percentage, shown as a fraction
  values <- read_csv(csv, show_col_types = FALSE) %>%
    transmute(sample, metric, value = if_else(metric == "pct_counts_mt", median / 100, median), !!age_column := .data[[age_column]]) %>%
    mutate(group = "Disease biopsy")
  stats <- read_csv(stats_csv, show_col_types = FALSE) %>%
    filter(metric %in% names(labels))
  title <- sprintf("snRNA-seq (n = %d samples)", stats$n_samples[1])
  stats <- stats %>% mutate(label = stat_line(rho, p_adj_bh))
  # Plotted values per sample and metric, with the metric's statistics and the drawn label and title
  write_csv(values %>% filter(metric %in% names(labels)) %>%
              select(sample, metric, all_of(age_column), value, group) %>%
              mutate(metric_label = unname(labels[metric])) %>%
              left_join(stats %>% select(metric, n_samples, rho, p_value, p_adj_bh, stat_label = label), by = "metric") %>%
              mutate(title = title), source_out)
  quit(save = "no")
}

# Plotted values and statistics as written above
src <- read_csv(source_in, show_col_types = FALSE)
binned <- "biopsy_age_bin_rank" %in% names(src)
values <- src %>% select(sample, metric, value, any_of(c("biopsy_age_years", "biopsy_age_bin_rank")), group)
stats <- src %>% distinct(metric, label = stat_label)
title <- src$title[1]

values <- values %>% filter(metric %in% names(labels)) %>%
  mutate(metric = factor(labels[metric], levels = labels))
stats <- stats %>% mutate(metric = factor(labels[metric], levels = labels))

if (binned) {
  # Binned alternative: boxplot per 5-year bin, points jittered along the bin axis only (seeded)
  values <- values %>% mutate(bin = factor(bin_labels[biopsy_age_bin_rank + 1], levels = bin_labels))
  set.seed(1)
  p <- ggplot(values, aes(bin, value)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
    geom_jitter(aes(colour = group), size = 0.6, width = 0.2, height = 0) +
    geom_text(data = stats, aes(label = label), x = 0.5, y = Inf, hjust = 0, vjust = 1.1,
              size = 7 / .pt, family = "Arial", lineheight = 0.9) +
    labs(x = "Biopsy age (years, 5-year bins)")
} else {
  p <- ggplot(values, aes(biopsy_age_years, value)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50") +
    geom_point(aes(colour = group), size = 0.8) +
    geom_text(data = stats, aes(label = label), x = min(values$biopsy_age_years), y = Inf, hjust = 0, vjust = 1.1,
              size = 7 / .pt, family = "Arial", lineheight = 0.9) +
    labs(x = "Biopsy age (years)")
}
p <- p +
  facet_wrap(~ metric, scales = "free_y", nrow = 1, labeller = label_wrap_gen(width = 18)) +
  scale_colour_manual(values = c("Control" = "#E69F00", "Disease biopsy" = "grey20"), name = NULL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.4))) +
  labs(y = NULL, title = title) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        strip.text = element_text(size = 7), strip.background = element_blank(),
        plot.title = element_text(size = 7),
        legend.text = element_text(size = 7), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"), legend.key.size = unit(3, "mm"))

if (binned) p <- p + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot_out, p, width = 17, height = 5, units = "cm", device = cairo_pdf, family = "Arial")
