if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  label_genes <- unlist(snakemake@params[["label_genes"]])
  fdr_max <- snakemake@params[["fdr_max"]]
  log2fc_min <- snakemake@params[["log2fc_min"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
} else {
  csv_in <- "results/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.csv"
  plot_out <- "plots/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.pdf"
  label_genes <- c("RELA", "NFKBIA", "TNFAIP3", "RHEX")
  fdr_max <- 0.05
  log2fc_min <- 0.5
  width <- 8.3
  height <- 5.5
}

# Extended Data Fig 6f (formerly RebuttalNFkB c), drawn from edfig6f_rela_ko_volcano_data.R: RelA knockout (EC_AB) versus non-targeting control (EC_AA), DESeq2. Genes are called
# down / up at adjusted P < fdr_max and |log2FC| > log2fc_min, as in the DA/DE volcanoes (volcano.R). Points beyond
# the axis caps (C3 at -log10 adj. P 265; non-significant low-count genes at log2FC > 3) are drawn as triangles at
# the edge. Points that fall on the same 0.02 x 0.05 grid cell are drawn once to keep the PDF small.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

# One row per gene (edfig6f_rela_ko_volcano_data.R), in DESeq2 table order
ko <- fread(csv_in)
ko[, mlog10p := -log10(padj)]
x_cap <- c(-6, 3)
y_cap <- 130
ko[, capped := logFC < x_cap[1] | logFC > x_cap[2] | mlog10p > y_cap]
ko[, `:=`(logFC = pmin(pmax(logFC, x_cap[1]), x_cap[2]), mlog10p = pmin(mlog10p, y_cap))]
ko[, group := fifelse(padj < fdr_max & logFC > log2fc_min, "up",
                      fifelse(padj < fdr_max & logFC < -log2fc_min, "down", "ns"))]
counts <- ko[, .N, by = group]
drawn <- unique(ko[, `:=`(gx = round(logFC / 0.02), gy = round(mlog10p / 0.05))], by = c("group", "gx", "gy"))
labels <- ko[gene %in% label_genes]

colours <- c(up = "#B2182B", down = "#2166AC", ns = "grey75")
n_of <- function(g) format(counts[group == g, N], big.mark = ",")
p <- ggplot(drawn, aes(logFC, mlog10p, colour = group)) +
  geom_point(data = drawn[group == "ns" & !capped], size = 0.3, stroke = 0) +
  geom_point(data = drawn[group != "ns" & !capped], size = 0.3, stroke = 0) +
  geom_point(data = drawn[capped == TRUE], size = 0.8, shape = 17, stroke = 0) +
  geom_point(data = labels, size = 0.8, colour = "black") +
  geom_text_repel(data = labels, aes(label = gene), colour = "black", bg.colour = "white", bg.r = 0.15,
                  size = 7 / .pt, family = "Arial", min.segment.length = 0, segment.size = 0.25,
                  box.padding = 0.3, seed = 1) +
  annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = 1.2, size = 7 / .pt, family = "Arial",
           colour = colours[["up"]], label = sprintf("Up: %s", n_of("up"))) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.02, vjust = 1.2, size = 7 / .pt, family = "Arial",
           colour = colours[["down"]], label = sprintf("Down: %s", n_of("down"))) +
  scale_colour_manual(values = colours, guide = "none") +
  scale_x_continuous(limits = x_cap, breaks = seq(-6, 3, 3)) +
  scale_y_continuous(limits = c(0, y_cap), expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = "log2 fold change (RelA KO vs control)", y = "-log10 adj. P", title = "RelA KO, bulk RNA-seq") +
  theme_classic() +
  theme(text = element_text(size = 7, family = "Arial", colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), plot.title = element_text(size = 7))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
