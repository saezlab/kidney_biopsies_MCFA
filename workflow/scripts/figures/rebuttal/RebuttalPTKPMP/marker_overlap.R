if (exists("snakemake")) {
  overlap_csv <- snakemake@input[["overlap"]]
  plot_out <- snakemake@output[["plot"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  overlap_csv <- "results/rebuttal/kpmp_v2/marker_overlap.csv"
  plot_out <- "plots/figures/RebuttalPTKPMP/d_marker_overlap.pdf"
  width <- 8.3
  height <- 4.6
}

# RebuttalPTKPMP d: marker-list over-representation between our PT states (rows) and the KPMP v2 PT
# states (columns), from kpmp_marker_overlap.py (adjusted P < 0.05, log2 fold change >= 0.5, Ensembl-ID
# universe shared by both datasets, one-sided Fisher test, BH across the 21 pairs). Fill and label, log2 of the
# sample odds ratio (k (N - n1 - n2 + k)) / ((n1 - k)(n2 - k)), with k shared genes, n1 and n2 the list sizes and
# N the universe; * BH-adjusted P < 0.05. Pairs without shared genes (odds ratio 0) are grey, labelled "0 shared".
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

ours_order <- c("PT", "aPT", "aPT2")
kpmp_order <- c("PT-S1", "PT-S2", "PT-S3", "aPT", "frPT", "dPT", "cycPT")
ov <- read_csv(overlap_csv, show_col_types = FALSE)
ov <- ov %>%
  mutate(odds = (n_shared * (universe - n_ours - n_kpmp + n_shared)) / ((n_ours - n_shared) * (n_kpmp - n_shared)),
         log2_or = ifelse(n_shared == 0, NA_real_, log2(odds)),
         label = ifelse(n_shared == 0, "0 shared",
                        paste0(gsub("-", "−", sprintf("%.1f", log2_or)), ifelse(p_adj < 0.05, "*", ""))),
         ours = factor(ours, levels = rev(ours_order)), kpmp = factor(kpmp, levels = kpmp_order))
max_abs <- max(abs(ov$log2_or), na.rm = TRUE)
message("Pairs without shared genes: ", paste(paste(ov$ours, ov$kpmp)[ov$n_shared == 0], collapse = ", "))

p <- ggplot(ov, aes(kpmp, ours, fill = log2_or)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label), size = 6 / .pt, family = "Arial") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-max_abs, max_abs),
                       na.value = "grey85",
                       breaks = c(-4, 0, 4), labels = function(x) gsub("-", "−", x),
                       name = expression(log[2] ~ "odds ratio")) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "KPMP v2", y = "This study") +
  guides(fill = guide_colourbar(theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(2, "mm")))) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7), legend.position = "bottom",
        legend.title.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
