if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  gene_sets <- unlist(snakemake@params[["gene_sets"]])
  gene_set_labels <- unlist(snakemake@params[["gene_set_labels"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv_in <- "results/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.csv"
  plot_out <- "plots/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.pdf"
  gene_sets <- c("nfkb_all")
  gene_set_labels <- c("NF-kB motif")
  width <- 8.3
  height <- 5.5
}

# Extended Data Fig 6g (formerly RebuttalNFkB d), drawn from edfig6g_rela_ko_gsea_data.R: GSEA running enrichment score of candidate NF-kB-regulated aPT genes along the RelA KO
# versus control DESeq2 Wald statistic (RelA_KO.smk nfkb_candidates_in_ko). The gene set is aPT-up genes linked
# to aPT-open peaks with an NF-kB family motif. The running sum is recomputed (weighted, p = 1, as
# decoupler); NES and P are read from the results table.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

colours <- setNames(c("#D55E00", "grey40", "#0072B2")[seq_along(gene_sets)], gene_sets)

# One row per gene set and gene in rank order (edfig6g_rela_ko_gsea_data.R)
src <- fread(csv_in)[gene_set %in% gene_sets]
scores <- unique(src[, .(rank, gene, score = wald_stat)])[order(rank)][, .(gene, score)]
n <- nrow(scores)
genes <- unique(src[in_set == TRUE, .(gene_set, gene)])
gsea <- unique(src[, .(gene_set, n_tested_in_ko, NES, gsea_p, n_permutations)])

running_sum <- function(in_set) {
  w <- abs(scores$score)
  cumsum(ifelse(in_set, w / sum(w[in_set]), -1 / (n - sum(in_set))))
}

# Keep the minimum and maximum of every bin of 10 ranks: same curve at this size, far fewer points
thin <- function(es) {
  bins <- (seq_along(es) - 1L) %/% 10L
  keep <- unique(c(tapply(seq_along(es), bins, function(i) i[which.min(es[i])]),
                   tapply(seq_along(es), bins, function(i) i[which.max(es[i])]), length(es)))
  sort(keep)
}

curves <- list()
hits <- list()
for (s in gene_sets) {
  in_set <- scores$gene %in% genes[gene_set == s, gene]
  es <- running_sum(in_set)
  keep <- thin(es)
  curves[[s]] <- data.table(gene_set = s, rank = keep, es = es[keep])
  hits[[s]] <- data.table(gene_set = s, rank = which(in_set))
}
curves <- rbindlist(curves)
hits <- rbindlist(hits)

# Hit rugs in one band per set below the curves
lo <- min(curves$es, 0)
hi <- max(curves$es, 0)
span <- hi - lo
band <- 0.09 * span
gap <- 0.03 * span
hits[, ymax := lo - gap - (match(gene_set, gene_sets) - 1) * (band + gap)]
hits[, ymin := ymax - band]

fmt_p <- function(p, n_perm) ifelse(p == 0, sprintf("P < %s", sub("e-0", "e-", format(1 / n_perm, scientific = TRUE))),
                                    sprintf("P = %s", signif(p, 2)))
labels <- gsea[, .(gene_set, label = sprintf("%s (n = %d): NES %.2f, %s", gene_set_labels[match(gene_set, gene_sets)],
                                              n_tested_in_ko, NES, fmt_p(gsea_p, n_permutations)))]
labels[, `:=`(x = n, y = hi + span * (0.14 - 0.11 * (match(gene_set, gene_sets) - 1)))]

x_breaks <- pretty(c(1, n), 4)
x_breaks <- x_breaks[x_breaks > 0 & x_breaks < n]
y_breaks <- pretty(c(lo, hi), 4)
y_breaks <- y_breaks[y_breaks >= lo - 1e-9]

p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_vline(xintercept = sum(scores$score > 0) + 0.5, colour = "grey60", linewidth = 0.25, linetype = "dashed") +
  geom_segment(data = hits, aes(x = rank, xend = rank, y = ymin, yend = ymax, colour = gene_set), linewidth = 0.1) +
  geom_line(data = curves, aes(rank, es, colour = gene_set), linewidth = 0.4) +
  geom_text(data = labels, aes(x, y, label = label, colour = gene_set), hjust = 1, size = 7 / .pt, family = "Arial") +
  scale_colour_manual(values = colours, guide = "none") +
  scale_x_continuous(limits = c(1, n), breaks = x_breaks, expand = c(0, 0),
                     labels = function(x) format(x, big.mark = ",", trim = TRUE)) +
  scale_y_continuous(breaks = y_breaks) +
  labs(x = "Gene rank (RelA KO vs control, Wald statistic)", y = "Running enrichment score") +
  theme_classic() +
  theme(text = element_text(size = 7, family = "Arial", colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), plot.margin = margin(2, 6, 2, 2))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
