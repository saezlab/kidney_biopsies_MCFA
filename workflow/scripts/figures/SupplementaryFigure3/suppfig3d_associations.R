if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure3/SuppFig3d_associations.csv"
  plot_out <- "plots/figures/SupplementaryFigure3/SuppFig3d_associations.pdf"
  width <- 17
  height <- 5.1
}

# Supplementary Fig 3d (formerly RebuttalPT d [F43]), drawn from suppfig3d_associations_data.R: aPT2 (formerly dPT) share of each sample's nuclei (dpt_pct) against biopsy age, SoupX and eGFR, and
# share of its PT-lineage nuclei (dpt_pct_pt) against eGFR; all samples. One point per sample; n, Spearman rho and the
# Benjamini-Hochberg adjusted P (across these four tests) come from correlations.csv and are not recomputed here.
# Grey lines, least-squares fits.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# One block of samples per scatter plot, with its statistics (suppfig3d_associations_data.R)
src <- read_csv(csv_in, show_col_types = FALSE)

# Plotmath subtitle: italic n and P_adj, Greek rho, true minus signs, P below 0.001 as m x 10^e
minus <- function(s) gsub("-", "−", s)
stats_label <- function(n, rho, p) {
  r <- minus(sprintf("%.2f", rho))
  ptxt <- if (p >= 0.001) bquote(italic(P)[adj] == .(sprintf("%.2g", p))) else {
    e <- floor(log10(p)); bquote(italic(P)[adj] == .(sprintf("%.1f", p / 10^e)) %*% 10^.(minus(e)))
  }
  list(title = bquote(list(italic(n) == .(n), rho == .(r))), subtitle = ptxt)
}
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 7, hjust = 0.5, margin = margin(0, 0, 0.5, 0, "mm")),
        plot.subtitle = element_text(size = 7, hjust = 0.5, margin = margin(0, 0, 1, 0, "mm")), aspect.ratio = 1)

# 5-year bins of completed years, by bin rank (binned alternative)
bin_labels <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29")
association <- function(i, x_label, y_label) {
  d <- src %>% filter(association == i)
  stats <- d %>% distinct(n, rho, p_adj)
  lab <- stats_label(stats$n, stats$rho, stats$p_adj)
  if (d$x_variable[1] == "biopsy_age_bin_rank") {
    # Binned alternative: boxplot per 5-year bin, points jittered along the bin axis only (seeded)
    d$bin <- factor(bin_labels[d$x + 1], levels = bin_labels)
    set.seed(1)
    return(ggplot(d, aes(bin, y)) +
      geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
      geom_jitter(colour = "grey30", size = 0.8, width = 0.2, height = 0) +
      labs(x = "Biopsy age (years, 5-year bins)", y = y_label, title = lab$title, subtitle = lab$subtitle) + theme_7pt +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  }
  ggplot(d, aes(x, y)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50") +
    geom_point(colour = "grey30", size = 0.8) +
    labs(x = x_label, y = y_label, title = lab$title, subtitle = lab$subtitle) + theme_7pt
}

all_lab <- "aPT2 (% of nuclei)"
pt_lab <- "aPT2 (% of PT-lineage nuclei)"
egfr_lab <- "eGFR (ml/min/1.73 m²)"
p <- association(1, "Biopsy age (years)", all_lab) |
  (association(2, "SoupX contamination fraction", all_lab) +
     scale_x_continuous(breaks = c(0.1, 0.2, 0.3))) |
  association(3, egfr_lab, all_lab) |
  association(4, egfr_lab, pt_lab)
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
