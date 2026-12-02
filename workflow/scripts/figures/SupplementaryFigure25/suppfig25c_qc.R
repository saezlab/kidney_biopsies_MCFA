if (exists("snakemake")) {
  boxes_csv <- snakemake@input[["csv"]]
  simpson_in <- snakemake@input[["simpson_csv"]]
  metric_labels <- unlist(snakemake@params[["metric_labels"]])
  colours <- unlist(snakemake@params[["colours"]])
  y_label <- snakemake@params[["y_label"]]
  n_breaks <- snakemake@params[["n_breaks"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  boxes_csv <- "results/figures/SupplementaryFigure25/SuppFig25c_qc_boxes.csv"
  simpson_in <- "results/figures/SupplementaryFigure25/SuppFig25c_qc_nuclei_simpson.csv"
  metric_labels <- c(nFrags = "Fragments (log10)", TSSEnrichment = "TSS enrichment", NucleosomeRatio = "Nucleosome (log10)",
                     PromoterRatio = "Promoter ratio", BlacklistRatio = "Blacklist ratio",
                     DoubletEnrichment = "Doublet enrichment")
  colours <- c(pt_C1 = "#E69F00", pt_C2 = "#CC79A7", pt_C3 = "#0072B2", pt_C4 = "#56B4E9",
               pt_C5 = "#666666", pt_C6 = "#D55E00")
  y_label <- "ATAC cluster"
  n_breaks <- 3
  width <- 17
  height <- 4.3
  plot_out <- "plots/figures/SupplementaryFigure25/SuppFig25c_qc.pdf"
}

# Supplementary Fig 25c (formerly RebuttalATACPT c), drawn from suppfig25c_qc_data.R: nuclei, sample specificity and QC metrics per PT cluster of one modality, rows ordered by nuclei.
# Simpson index = sum(share of the cluster's nuclei from each sample ^ 2). Boxes: quartiles and median; whiskers: the
# most extreme values within 1.5 x IQR; outliers are not drawn. ArchR DoubletEnrichment is pooled across samples,
# although a sample's mean is 10,000 / nuclei, so differences between clusters partly reflect their sample make-up.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# Box statistics and Simpson index / nuclei per cluster (suppfig25c_qc_data.R)
boxes <- read_csv(boxes_csv, show_col_types = FALSE) %>% select(-metric_label)
simpson_table <- read_csv(simpson_in, show_col_types = FALSE)
metrics <- simpson_table %>% filter(cluster != "All PT")

panels <- c("Nuclei", "Simpson index", unname(metric_labels))
boxes <- boxes %>% mutate(panel = factor(metric_labels[metric], levels = panels))
counts <- metrics %>% transmute(cluster, n = n_nuclei) %>% arrange(cluster) %>% mutate(panel = factor("Nuclei", levels = panels))
simpson <- metrics %>% mutate(panel = factor("Simpson index", levels = panels))
# The y axis runs upwards, so the cluster with the most nuclei comes last
cluster_order <- counts$cluster[order(counts$n)]

p <- ggplot(mapping = aes(y = factor(cluster, levels = cluster_order), fill = cluster)) +
  geom_col(data = counts, aes(x = n), width = 0.7) +
  geom_text(data = counts, aes(x = n, label = format(n, big.mark = ",", trim = TRUE)), hjust = -0.1, size = 6 / .pt,
            family = "Arial") +
  geom_blank(data = counts, aes(x = 1.9 * n)) +
  geom_col(data = simpson, aes(x = simpson_index), width = 0.7) +
  # Values in one column to the right of the bars
  geom_text(data = simpson, aes(x = 1.05 * max(simpson_index), label = sprintf("%.3f", simpson_index)),
            hjust = 0, size = 6 / .pt, family = "Arial") +
  geom_blank(data = simpson, aes(x = 1.55 * max(simpson_index))) +
  geom_boxplot(data = boxes, aes(xmin = whisker_low, xlower = q25, xmiddle = median, xupper = q75, xmax = whisker_high),
               stat = "identity", orientation = "y", width = 0.7, linewidth = 0.25) +
  facet_wrap(~panel, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = colours, guide = "none") +
  scale_x_continuous(n.breaks = n_breaks, labels = function(x) format(x, scientific = FALSE, trim = TRUE)) +
  labs(x = NULL, y = y_label) +
  theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 6, colour = "black"),
        axis.title = element_text(size = 7), strip.text = element_text(size = 6), strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.spacing.x = unit(1.5, "mm"), plot.margin = margin(1, 3, 1, 1))
ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
