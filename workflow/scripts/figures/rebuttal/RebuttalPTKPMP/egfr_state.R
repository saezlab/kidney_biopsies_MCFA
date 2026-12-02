if (exists("snakemake")) {
  donors_csv <- snakemake@input[["donors"]]
  states_csv <- snakemake@input[["states"]]
  plot_out <- snakemake@output[["plot"]]
  state <- snakemake@params[["state"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  donors_csv <- "results/rebuttal/kpmp_v2/donors.csv"
  states_csv <- "results/rebuttal/kpmp_v2/egfr_states.csv"
  plot_out <- "plots/figures/RebuttalPTKPMP/egfr_dPT.pdf"
  state <- "dPT"
  width <- 5.6
  height <- 5.8
}

# RebuttalPTKPMP e-g: one KPMP v2 PT state as % of PT-lineage nuclei per donor against the binned eGFR (included
# donors of kpmp_pt_states.py; bins from 90 upwards grouped, KDIGO G1). Box plot per bin (median, quartiles,
# whiskers to 1.5 x IQR, outliers as points). Subtitle: n, Spearman rho and the BH-adjusted P across the three
# states, from egfr_states.csv.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

st <- read_csv(states_csv, show_col_types = FALSE) %>% filter(.data$state == !!state)
donors <- read_csv(donors_csv, show_col_types = FALSE) %>% filter(included)
bins <- donors %>% distinct(egfr_bin_grouped, egfr_mid_grouped) %>% arrange(egfr_mid_grouped) %>% pull(egfr_bin_grouped)
donors <- donors %>% mutate(egfr_bin = factor(egfr_bin_grouped, levels = bins, labels = sub(">=", "\u2265", bins)),
                            y = .data[[st$column]])

minus <- function(x) gsub("-", "−", x)
p_txt <- function(p) {
  if (p >= 0.001) return(bquote(italic(P)[adj] == .(sprintf("%.2g", p))))
  e <- floor(log10(p))
  bquote(italic(P)[adj] == .(sprintf("%.1f", p / 10^e)) %*% 10^.(minus(e)))
}
label <- bquote(list(italic(n) == .(st$n_donors), rho == .(minus(sprintf("%.2f", st$rho))), .(p_txt(st$p_adj))))

p <- ggplot(donors, aes(egfr_bin, y)) +
  geom_boxplot(fill = "#D1D1D1", linewidth = 0.25, width = 0.65, outlier.size = 0.4, outlier.stroke = 0.2) +
  labs(x = "eGFR (ml/min/1.73 m²)", y = paste0(state, " (% of PT-lineage nuclei)"), subtitle = label) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        plot.subtitle = element_text(size = 7, margin = margin(0, 0, 1, 0, "mm")))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
