if (exists("snakemake")) {
  csv <- snakemake@input[["csv"]]
  # The data rule writes the tested features as csv (source); the plot rule draws from it
  source_in <- snakemake@input[["source"]]
  source_out <- snakemake@output[["source"]]
  title <- snakemake@params[["title"]]
  width <- snakemake@params[["width"]]
  height <- snakemake@params[["height"]]
  x_label <- snakemake@params[["x_label"]]
  plot_out <- snakemake@output[["plot"]]
} else {
  csv <- NULL
  source_in <- "results/figures/ExtendedDataFigure3/EDFig3c_rna_volcano.csv"
  source_out <- NULL
  title <- "snRNA-seq pseudobulk, aPT vs PT"
  width <- 5.3
  height <- 6.2
  x_label <- "log2 FC (aPT vs PT)"
  plot_out <- "plots/figures/ExtendedDataFigure3/EDFig3c_rna_volcano.pdf"
}

# Extended Data Fig 3c, d: pseudobulk limma-voom volcano (aPT vs PT, donor-paired). Calls come from the
# upstream `direction` column (FDR < 0.05 and |log2FC| > 0.5). Points that fall on the same
# 0.02 x 0.05 grid cell are drawn once to keep the PDF small (no visible change at this size).
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(ggplot2)
})

if (is.null(source_in)) {
  df <- fread(cmd = paste("zcat", shQuote(csv))) %>% as_tibble()
  readr::write_csv(df %>% select(any_of(c("gene", "peak")), logFC, adj.P.Val, direction), source_out)
  quit(save = "no")
}
# Tested genes or peaks as written above
df <- fread(source_in) %>% as_tibble()
df <- df %>%
  mutate(mlog10p = -log10(adj.P.Val), group = ifelse(direction == "ns", "ns", sub("-.*", "", direction)))
counts <- df %>% count(direction)
up_label <- unique(df$direction[grepl("^aPT", df$direction)])
down_label <- unique(df$direction[grepl("^PT", df$direction)])
drawn <- df %>% distinct(group, x = round(logFC / 0.02), y = round(mlog10p / 0.05), .keep_all = TRUE)

colours <- c(aPT = "#D55E00", PT = "#0072B2", ns = "grey75")
p <- ggplot(drawn, aes(logFC, mlog10p, colour = group)) +
  geom_point(data = drawn %>% filter(group == "ns"), size = 0.3, stroke = 0) +
  geom_point(data = drawn %>% filter(group != "ns"), size = 0.3, stroke = 0) +
  scale_colour_manual(values = colours, guide = "none") +
  # Both counts top left, on two lines
  annotate("text", x = -Inf, y = Inf, hjust = -0.02, vjust = 2.5, size = 7 / .pt, family = "Arial", colour = colours[["aPT"]],
           label = sprintf("%s: %s", up_label, format(counts$n[counts$direction == up_label], big.mark = ","))) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.02, vjust = 1.2, size = 7 / .pt, family = "Arial", colour = colours[["PT"]],
           label = sprintf("%s: %s", down_label, format(counts$n[counts$direction == down_label], big.mark = ","))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(x = x_label, y = "-log10 adj. P", title = title) +
  theme_classic() +
  theme(text = element_text(size = 7, family = "Arial", colour = "black"),
        axis.text = element_text(size = 7, colour = "black"), plot.title = element_text(size = 7))

ggsave(plot_out, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
