if (exists("snakemake")) {
  gene_sets_csv <- snakemake@input[["gene_sets"]]
  # The data rule writes per-gene ranks, set membership and running scores with the GSEA statistics as csv
  # (source); the plot rule draws from it
  source_in <- snakemake@input[["source"]]
  source_out <- snakemake@output[["source"]]
  scores_csv <- snakemake@input[["scores"]]
  gsea_csv <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  ranking <- snakemake@params[["ranking"]]
  definitions <- unlist(snakemake@params[["definitions"]])
  definition_labels <- unlist(snakemake@params[["definition_labels"]])
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  ranking <- "de"
  source_in <- "results/figures/ExtendedDataFigure3/EDFig3g_gsea_de.csv"
  source_out <- NULL
  plot_out <- "plots/figures/ExtendedDataFigure3/EDFig3g_gsea_de.pdf"
  definitions <- "promoter"
  definition_labels <- "ArchR promoter"
  width <- 5.4
  height <- 5.5
}

# Extended Data Fig 3g, h: GSEA running enrichment score of the genes linked to aPT-open / PT-open DA peaks
# (da_linked_gene_sets.py) along a gene ranking, one facet per peak-to-gene definition. The running sum is
# recomputed as in da_linked_gene_gsea.py (weighted, p = 1); NES and P are read from its results table.
# Facets are stacked in a narrow panel; the labels give direction and NES only, without set size or P (all
# tested sets have P < 1 / n_permutations; state both in the legend), above the curves.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

directions <- c("aPT-open", "PT-open")
colours <- c("aPT-open" = "#D55E00", "PT-open" = "#0072B2")
rank_labels <- c(de = "Gene rank (RNA DE t, aPT vs PT)", factor1 = "Gene rank (PT Factor 1 loading)")

running_sum <- function(in_set) {
  w <- abs(scores$score)
  cumsum(ifelse(in_set, w / sum(w[in_set]), -1 / (n - sum(in_set))))
}

if (is.null(source_in)) {
  # Gene scores, ranked high to low
  if (ranking == "factor1") {
    scores <- fread(scores_csv)[view == "PT" & Factor == "Factor1", .(gene = variable, score = Loading)]
  } else {
    scores <- fread(cmd = paste("zcat", shQuote(scores_csv)), select = c("gene", "t"))[, .(gene, score = t)]
  }
  scores <- scores[order(-score)]
  n <- nrow(scores)
  sets <- fread(gene_sets_csv)[definition %in% definitions]
  gsea <- fread(gsea_csv)[definition %in% definitions]
  src <- rbindlist(lapply(definitions, function(d) rbindlist(lapply(directions, function(dir) {
    in_set <- scores$gene %in% sets[definition == d & direction == dir, gene]
    stat <- gsea[definition == d & direction == dir]
    data.table(definition = d, direction = dir, rank = seq_len(n), gene = scores$gene, score = scores$score,
               in_set = in_set, running_es = if (any(in_set)) running_sum(in_set) else NA_real_,
               n_ranked = stat$n_ranked, ES = stat$ES, NES = stat$NES, gsea_p = stat$gsea_p,
               n_permutations = stat$n_permutations)
  }))))
  readr::write_csv(src, source_out)
  quit(save = "no")
}

# One row per gene (rank order) and definition x direction, with the GSEA statistics of that set
src <- fread(source_in)
scores <- unique(src[, .(rank, gene, score)])[order(rank)][, .(gene, score)]
n <- nrow(scores)
sets <- unique(src[in_set == TRUE, .(definition, direction, gene)])
gsea <- unique(src[, .(definition, direction, n_ranked, ES, NES, gsea_p, n_permutations)])

# Keep the minimum and maximum of every bin of 10 ranks: same curve at this size, far fewer points
thin <- function(es) {
  bins <- (seq_along(es) - 1L) %/% 10L
  keep <- unique(c(tapply(seq_along(es), bins, function(i) i[which.min(es[i])]),
                   tapply(seq_along(es), bins, function(i) i[which.max(es[i])]), length(es)))
  sort(keep)
}

curves <- list()
hits <- list()
for (d in definitions) for (dir in directions) {
  in_set <- scores$gene %in% sets[definition == d & direction == dir, gene]
  if (!any(in_set)) next
  es <- running_sum(in_set)
  stat <- gsea[definition == d & direction == dir]
  keep <- thin(es)
  # Sets too small for decoupler to test (no NES) are shown by their hits only
  if (!is.na(stat$NES)) curves[[length(curves) + 1L]] <- data.table(definition = d, direction = dir, rank = keep, es = es[keep])
  hits[[length(hits) + 1L]] <- data.table(definition = d, direction = dir, rank = which(in_set))
}
curves <- rbindlist(curves)
hits <- rbindlist(hits)

# Hit rugs in two bands below the curves
lo <- min(curves$es, 0)
span <- max(curves$es, 0) - lo
band <- 0.09 * span
gap <- 0.03 * span
hits[, ymax := lo - gap - (match(direction, directions) - 1) * (band + gap)]
hits[, ymin := ymax - band]

labels <- gsea[, .(definition, direction,
                   label = ifelse(is.na(NES), sprintf("%s: too few genes", direction),
                                  sprintf("%s: NES %.2f", direction, NES)))]
labels[, y := max(curves$es, 0) + span * (0.36 - 0.17 * (match(direction, directions) - 1))]
labels[, x := n]

facet <- function(x) factor(x, levels = definitions, labels = definition_labels)
curves[, definition := facet(definition)]
hits[, definition := facet(definition)]
labels[, definition := facet(definition)]
zero_rank <- sum(scores$score > 0) + 0.5
# Tick labels only where they do not collide with the next facet or the hit rugs
x_breaks <- pretty(c(1, n), 2)
x_breaks <- x_breaks[x_breaks > 0 & x_breaks < 0.85 * n]
y_breaks <- pretty(c(lo, max(curves$es, 0)), 4)
y_breaks <- y_breaks[y_breaks >= lo - 1e-9 & y_breaks <= max(curves$es, 0) + 1e-9]

p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_vline(xintercept = zero_rank, colour = "grey60", linewidth = 0.25, linetype = "dashed") +
  geom_segment(data = hits, aes(x = rank, xend = rank, y = ymin, yend = ymax, colour = direction),
               linewidth = 0.1) +
  geom_line(data = curves, aes(rank, es, colour = direction), linewidth = 0.4) +
  geom_text(data = labels, aes(x, y, label = label, colour = direction), hjust = 1, size = 7 / .pt,
            family = "Arial") +
  facet_wrap(~definition, ncol = 1) +
  scale_colour_manual(values = colours, guide = "none") +
  scale_x_continuous(limits = c(1, n), breaks = x_breaks, expand = c(0, 0),
                     labels = function(x) format(x, big.mark = ",", trim = TRUE)) +
  scale_y_continuous(breaks = y_breaks) +
  labs(x = sub(" (", "\n(", rank_labels[[ranking]], fixed = TRUE),
       y = "Running enrichment score") +
  theme_classic() +
  theme(text = element_text(size = 7, family = "Arial", colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), strip.text = element_text(size = 7),
        strip.background = element_blank(), panel.spacing = unit(4, "mm"),
        plot.margin = margin(2, 6, 2, 2))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
