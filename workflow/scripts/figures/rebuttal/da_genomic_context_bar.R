if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  # The data rule writes the plotted rows as csv (source); the plot rule draws from it
  source_in <- snakemake@input[["source"]]
  source_out <- snakemake@output[["source"]]
  plot_out <- snakemake@output[["plot"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv <- NULL
  source_in <- "results/figures/ExtendedDataFigure3/EDFig3e_peak_types.csv"
  source_out <- NULL
  plot_out <- "plots/figures/ExtendedDataFigure3/EDFig3e_peak_types.pdf"
  width <- 5.4
  height <- 5.5
}

# Extended Data Fig 3e: ArchR peak type of all tested, PT-open and aPT-open pseudobulk DA peaks
# (ATAC.smk da_peak_genomic_context). Segments under 5% are labelled above the bar; legend below.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

types <- c("Promoter", "Exonic", "Intronic", "Distal")
type_cols <- c(Promoter = "#B2182B", Exonic = "#F4A582", Intronic = "#92C5DE", Distal = "#2166AC")
set_labels <- c(tested = "All\ntested", "PT-open" = "PT-open", "aPT-open" = "aPT-open")

if (is.null(source_in)) {
  df <- fread(csv)[set %in% names(set_labels)]
  readr::write_csv(df[, .(set, set_size, peakType, n, percent)], source_out)
  quit(save = "no")
}
df <- fread(source_in)
df[, label := sprintf("%s\n(%s)", set_labels[set], format(set_size, big.mark = ",", trim = TRUE))]
df[, label := factor(label, levels = unique(label[order(match(set, names(set_labels)))]))]
df[, peakType := factor(peakType, levels = types)]

p <- ggplot(df, aes(label, percent, fill = peakType)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = ifelse(percent >= 5, sprintf("%.0f%%", percent), "")), position = position_stack(vjust = 0.5),
            size = 7 / .pt, family = "Arial", colour = ifelse(df$peakType %in% c("Promoter", "Distal"), "white", "black")) +
  geom_text(data = df[percent < 5], aes(label, 100, label = sprintf("%.0f%%", percent), colour = peakType),
            vjust = -0.4, size = 7 / .pt, family = "Arial", show.legend = FALSE) +
  scale_fill_manual(values = type_cols, name = NULL) +
  scale_colour_manual(values = type_cols, guide = "none") +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Peaks (%)") +
  guides(fill = guide_legend(nrow = 2)) +
  theme_classic() +
  theme(text = element_text(size = 7, family = "Arial", colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), legend.text = element_text(size = 7),
        # 6 pt so that the three set labels fit next to the legend
        axis.text.x = element_text(size = 6, colour = "black"),
        legend.position = "bottom", legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-4, 0, 0, 0))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
