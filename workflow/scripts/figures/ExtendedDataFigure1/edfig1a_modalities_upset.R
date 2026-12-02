library(dplyr)
library(ggplot2)
library(patchwork)

# Extended Data Fig 1a: UpSet plot of samples per modality combination, drawn from
# edfig1a_modalities_upset_data.R.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1a_modalities_upset.csv"
  plot_path <- "plots/figures/ExtendedDataFigure1/EDFig1a_modalities_upset.pdf"
}

sets <- c("RNA", "ATAC", "Xenium")

# One row per modality combination, in plotted order
combos <- read.csv(csv_path) %>%
  dplyr::rename(n = n_samples) %>%
  dplyr::arrange(combo)
message("Samples plotted: ", sum(combos$n))

# Row labels show the number of samples per modality, e.g. "RNA (63)"
set_sizes <- sapply(sets, function(s) sum(combos$n[combos[[s]]]))
set_labels <- paste0(sets, " (", set_sizes[sets], ")")

dots <- combos %>%
  tidyr::pivot_longer(all_of(sets), names_to = "set", values_to = "member") %>%
  dplyr::mutate(set = factor(set, levels = rev(sets), labels = rev(set_labels)))
lines <- dots %>% dplyr::filter(member) %>%
  dplyr::summarise(ymin = min(as.integer(set)), ymax = max(as.integer(set)), .by = combo)

# 1/3 of the usable A4 width (5.67 cm); all text 8 pt
base <- theme_classic() +
  theme(text = element_text(size = 8), axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8), plot.margin = margin(1, 1, 1, 1, unit = "mm"))
y_max <- max(combos$n)

p_bars <- ggplot(combos, aes(x = combo, y = n)) +
  geom_col(width = 0.7, fill = "grey25") +
  geom_text(aes(label = n), vjust = -0.3, size = 8 / .pt) +
  scale_x_continuous(expand = expansion(add = 0.5)) +
  scale_y_continuous(breaks = c(0, 40, 80), limits = c(0, y_max * 1.15),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = NULL) +
  base + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
               axis.line.x = element_line(linewidth = 0.3))

p_matrix <- ggplot() +
  geom_point(data = dots, aes(x = combo, y = set, color = member), size = 1.6) +
  geom_segment(data = lines, aes(x = combo, xend = combo, y = ymin, yend = ymax), linewidth = 0.5) +
  scale_color_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey85"), guide = "none") +
  scale_x_continuous(expand = expansion(add = 0.5)) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(axis.text.y = element_text(size = 8, colour = "black", hjust = 1,
                                   margin = margin(r = 1, unit = "mm")),
        plot.margin = margin(1, 1, 1, 1, unit = "mm"))

p <- p_bars / p_matrix + plot_layout(heights = c(2.3, 1.3))
ggsave(plot_path, p, width = 17 / 3, height = 4.2, units = "cm", useDingbats = FALSE)
