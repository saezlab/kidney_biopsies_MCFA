# ArchR peak type (Promoter: summit within -2 kb / +100 bp of a gene start; Exonic; Intronic; Distal) of
# PT-open and aPT-open pseudobulk DA peaks against all tested peaks. Per set and class: share, enrichment over
# the tested peaks, and Fisher's exact test of the class in the DA set vs the non-DA tested peaks.
# Non-promoter classes are annotation categories, not validated enhancers.
if (exists("snakemake")) {
  da_csv <- snakemake@input[["csv"]]
  out_csv <- snakemake@output[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  out_csv <- "results/ATAC/PT_aPT_DA_genomic_context.csv"
  plot_path <- "plots/ATAC/PT_aPT_DA_genomic_context.pdf"
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

types <- c("Promoter", "Exonic", "Intronic", "Distal")
type_cols <- c(Promoter = "#B2182B", Exonic = "#F4A582", Intronic = "#92C5DE", Distal = "#2166AC")
set_labels <- c(tested = "All tested", "PT-open" = "PT-open", "aPT-open" = "aPT-open")

# The image has no R.utils, so the gzipped table is read through zcat
da <- fread(cmd = paste("zcat", shQuote(da_csv)), select = c("peak", "peakType", "direction"))

summary <- rbindlist(lapply(names(set_labels), function(s) {
  in_set <- if (s == "tested") rep(TRUE, nrow(da)) else da$direction == s
  rbindlist(lapply(types, function(ty) {
    is_type <- da$peakType == ty
    row <- data.table(set = s, peakType = ty, n = sum(in_set & is_type), set_size = sum(in_set),
                      tested_percent = 100 * mean(is_type))
    row[, percent := 100 * n / set_size]
    row[, enrichment := percent / tested_percent]
    if (s != "tested") {
      # DA set vs tested peaks that are not DA
      background <- da$direction == "ns"
      ft <- fisher.test(table(factor(is_type[in_set | background], c(TRUE, FALSE)),
                              factor(in_set[in_set | background], c(TRUE, FALSE))))
      row[, `:=`(odds_ratio = unname(ft$estimate), p = ft$p.value)]
    }
    row
  }), fill = TRUE)
}), fill = TRUE)
summary[, padj := p.adjust(p, "BH")]
fwrite(summary, out_csv)
print(summary[, .(set, peakType, n, set_size, percent = round(percent, 1), enrichment = round(enrichment, 2),
                  odds_ratio = round(odds_ratio, 2), padj = signif(padj, 2))])

plot_df <- copy(summary)
plot_df[, label := sprintf("%s\n(n = %s)", set_labels[set], format(set_size, big.mark = ",", trim = TRUE))]
plot_df[, label := factor(label, levels = unique(label[match(names(set_labels), set)]))]
plot_df[, peakType := factor(peakType, levels = types)]
p <- ggplot(plot_df, aes(label, percent, fill = peakType)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(percent >= 5, sprintf("%.0f%%", percent), "")), position = position_stack(vjust = 0.5), size = 8 / .pt,
            colour = ifelse(plot_df$peakType %in% c("Promoter", "Distal"), "white", "black")) +
  # Segments under 5% are too thin for an 8 pt label: print it above the bar, in the segment's colour
  geom_text(data = plot_df[percent < 5], aes(label, 100, label = sprintf("%.0f%%", percent), colour = peakType),
            vjust = -0.4, size = 8 / .pt, show.legend = FALSE) +
  scale_fill_manual(values = type_cols, name = NULL) +
  scale_colour_manual(values = type_cols, guide = "none") +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Peaks (%)") +
  theme_classic() +
  theme(text = element_text(size = 8), axis.text = element_text(size = 8, colour = "black"),
        legend.text = element_text(size = 8), legend.position = "bottom",
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))
ggsave(plot_path, p, width = 8.3, height = 7, units = "cm")
