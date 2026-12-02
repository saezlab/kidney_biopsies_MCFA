if (exists("snakemake")) {
  qc_csv <- snakemake@input[["qc"]]
  plot_out <- snakemake@output[["plot"]]
  metric_id <- snakemake@params[["metric"]]
  y_label <- snakemake@params[["y_label"]]
  log_axis <- snakemake@params[["log_axis"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  qc_csv <- "results/rebuttal/kpmp_v2/qc.csv"
  plot_out <- "plots/figures/RebuttalPTKPMP/a_umis.pdf"
  metric_id <- "nCount_RNA"
  y_label <- "UMIs per nucleus"
  log_axis <- TRUE
  width <- 8.3
  height <- 4.6
}

# RebuttalPTKPMP a-c: one KPMP v2 nucleus quality metric per group (kpmp_pt_states.py): median, quartiles and
# whiskers to the most extreme value within 1.5 x IQR, outliers omitted; optional pseudo-log10 axis. All groups
# in one colour; the PT-lineage states (PT, aPT, dPT, frPT, cycPT) are shaded as in RebuttalPT a-c.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

order <- c("PT", "aPT", "dPT", "frPT", "cycPT", "DTL", "ATL", "TAL", "DCT", "CNT", "PC", "IC", "PapE", "POD",
           "PEC", "EC", "VSM/P", "FIB", "Lymphoid", "Myeloid", "Ad", "NEU")
d <- read_csv(qc_csv, show_col_types = FALSE) %>% filter(metric == metric_id)
d <- d %>% mutate(group = factor(group, levels = order))

n_pt <- 5  # PT, aPT, dPT, frPT, cycPT
p <- ggplot(d, aes(group)) +
  annotate("rect", xmin = 0.5, xmax = n_pt + 0.5, ymin = -Inf, ymax = Inf, fill = "#F3EBE4") +
  geom_boxplot(aes(ymin = lower, lower = q1, middle = median, upper = q3, ymax = upper),
               stat = "identity", fill = "#D1D1D1", linewidth = 0.25, width = 0.65) +
  labs(x = NULL, y = y_label) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
if (isTRUE(log_axis)) p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                                                  breaks = c(300, 1000, 3000, 10000), labels = scales::label_comma())
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
