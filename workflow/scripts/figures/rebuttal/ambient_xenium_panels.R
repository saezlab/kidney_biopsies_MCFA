if (exists("snakemake")) {
  nuclear_lognorm_csv <- snakemake@input[["nuclear_lognorm"]]
  obs_csv <- snakemake@input[["obs"]]
  mask_csv <- snakemake@input[["mask"]]
  xenium_scores_csv <- snakemake@input[["scores"]]
  snrna_factors_obs_csv <- snakemake@input[["factors_obs"]]
  reference_genes <- unlist(snakemake@params[["reference_genes"]])
  reference_label <- snakemake@params[["reference_label"]]
  a_gene <- snakemake@params[["a_gene"]]
  a_views <- unlist(snakemake@params[["a_views"]])
  out <- snakemake@output
} else {
  nuclear_lognorm_csv <- "results/xenium/pseudobulk_nuclear_lognorm.csv"
  obs_csv <- "results/xenium/pseudobulk_obs.csv"
  mask_csv <- "results/ambient/mask.csv"
  xenium_scores_csv <- "results/xenium/factor1_scores_nuclear.csv"
  snrna_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  reference_genes <- c("DDN", "TPPP3")
  reference_label <- "Podocyte markers"
  a_gene <- "ITGB6"
  a_views <- c("TAL", "DCT", "Stromal")
  out <- list(f = "plots/figures/RebuttalAmbient2/f_xenium_case_boxplots.pdf",
              g = "plots/figures/RebuttalAmbient2/g_xenium_itgb6.pdf",
              csv = "results/rebuttal/ambient/itgb6_case_study.csv")
}

# RebuttalAmbient2 f, g: Factor 1 in Xenium (TMA cores; no droplet ambient RNA), all on nuclear transcripts only
# (the compartment snRNA-seq measures), with Factor 1 projected on the nuclear pseudobulks.
# Case study on nuclear transcripts only (the compartment snRNA-seq measures): ITGB6 (induced with Factor 1)
#    in a cell type where the mask kept it (TAL), one where it removed it although it is expressed (DCT), and
#    Stromal. The reference genes (podocyte genes DDN, TPPP3; mean CP10k) are not expressed in these cell
#    types, so their level there is the core's misassignment background; unlike PT-only genes, it does not
#    change with Factor 1. A removed gene is flagged incorrectly if its median lies above that background
#    (per core), else correctly.
# RebuttalAmbient2 f, log(CP10k + 1) per core of the gene and of the reference genes, faceted by cell type;
# RebuttalAmbient2 g, log(CP10k + 1) of the gene against the core's overall Factor 1 score computed without the gene
#    (Spearman), with the reference genes' level per cell type, log(mean CP10k + 1), dashed.
# f is as wide as the two Supplementary Fig 27a, b scatters (built here only to measure them) plus the gap.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

red <- "#b2182b"
theme_7pt <- theme_classic() +
  theme(text = element_text(family = "Arial", size = 7, colour = "black"), axis.text = element_text(size = 7, colour = "black"),
        strip.text = element_text(size = 7), strip.background = element_blank(), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
# Text is measured on a cairo device with Arial, as in the saved PDFs (the default pdf device cannot
# measure plotmath labels in Arial)
invisible(cairo_pdf(tempfile(fileext = ".pdf"), family = "Arial"))
width_cm <- function(p) grid::convertWidth(sum(patchwork::patchworkGrob(p)$widths), "cm", valueOnly = TRUE)
save_fixed <- function(p, path) {
  g <- patchwork::patchworkGrob(p)
  width <- grid::convertWidth(sum(g$widths), "cm", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "cm", valueOnly = TRUE)
  message(sprintf("%s: %.1f x %.1f cm", basename(path), width, height))
  ggsave(path, p, width = width, height = height, units = "cm", device = cairo_pdf, family = "Arial")
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.0e", p), sprintf("%.2g", p))

# a, b: case studies on nuclear transcripts
obs <- read_csv(obs_csv, show_col_types = FALSE) %>% select(pseudobulk, sample_id, view = cell_type)
lognorm <- read_csv(nuclear_lognorm_csv, show_col_types = FALSE)
mask <- read_csv(mask_csv, show_col_types = FALSE)
xenium <- read_csv(xenium_scores_csv, show_col_types = FALSE)
# Misassignment background per pseudobulk: mean CP10k of the reference genes
background <- lognorm %>% transmute(pseudobulk, background = rowMeans(expm1(across(all_of(reference_genes)))))
colours <- c(Kept = "grey30", "Flagged correctly" = "#2166ac", "Flagged incorrectly" = red, "Not a model gene" = "grey60",
             "Podocyte genes" = "white")
# Expression of a gene per core in the given cell types, with mask status judged against the background
case_data <- function(gene, case_views) {
  lognorm %>% transmute(pseudobulk, y = .data[[gene]]) %>%
    inner_join(obs, by = "pseudobulk") %>% filter(view %in% case_views) %>%
    inner_join(background, by = "pseudobulk") %>%
    left_join(mask %>% filter(gene == !!gene) %>%
                transmute(view, status = ifelse(masked, "Removed", "Kept")), by = "view") %>%
    mutate(status = coalesce(status, "Not a model gene")) %>%
    inner_join(xenium %>% select(sample_id, score = all_of(paste0("overall_without_", gene))), by = "sample_id") %>%
    filter(is.finite(score)) %>%
    group_by(view) %>%
    mutate(status = case_when(status != "Removed" ~ status,
                              median(y - log1p(background)) > 0 ~ "Flagged incorrectly", TRUE ~ "Flagged correctly")) %>%
    ungroup() %>%
    mutate(gene = gene, view = factor(view, levels = case_views), status = factor(status, levels = names(colours)))
}
case_a <- case_data(a_gene, a_views)

# box: the gene and the reference genes in each cell type, faceted by cell type
box_df <- bind_rows(
  case_a,
  lognorm %>% transmute(pseudobulk) %>% inner_join(obs, by = "pseudobulk") %>% filter(view %in% a_views) %>%
    inner_join(background, by = "pseudobulk") %>%
    transmute(view, y = log1p(background), status = factor("Podocyte genes", levels = names(colours)), gene = "Podocyte")
) %>% mutate(gene = factor(gene, levels = c(a_gene, "Podocyte")), view = factor(as.character(view), levels = a_views))
print(box_df %>% group_by(view, gene, status) %>% summarise(n = n(), median = median(y), .groups = "drop"), n = Inf)
# Legend: the reference entry names the reference genes, in italics (e.g. "Podocyte markers DDN, TPPP3")
reference_entry <- parse(text = sprintf("'%s'~%s", reference_label,
                                        paste(sprintf("italic('%s')", reference_genes), collapse = "*','~")))
legend_labels <- function(breaks) do.call(expression, lapply(breaks, function(b)
  if (b == "Podocyte genes") reference_entry[[1]] else b))
p_box <- ggplot(box_df, aes(gene, y)) +
  geom_boxplot(aes(fill = status), linewidth = 0.25, outlier.size = 0.2, outlier.stroke = 0, width = 0.7) +
  facet_grid(~view) +
  scale_fill_manual(values = colours, name = NULL, guide = guide_legend(ncol = 1), labels = legend_labels) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  # Gene names italic, the reference label upright
  scale_x_discrete(labels = function(x) lapply(x, function(g) if (g == "Podocyte") reference_label else bquote(italic(.(g))))) +
  labs(x = NULL, y = "Xenium nuclear\nexpression (log1p)") +
  theme_7pt + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.spacing = unit(2, "mm"),
                    legend.position = "right")
# Saved after g and h: in the assembled figure, e spans g + h so that the panel next to it lines up with i

# a: expression against the Factor 1 score without the gene, background level dashed
case_scatter <- function(df, path) {
  gene <- unique(df$gene)
  stats <- df %>% group_by(view) %>%
    summarise(label = sprintf("n = %d\nr = %.2f", n(), cor(y, score, method = "spearman")), .groups = "drop")
  background_level <- df %>% group_by(view) %>% summarise(level = log1p(mean(background)), .groups = "drop")
  print(stats %>% left_join(background_level, by = "view"))
  p <- ggplot(df, aes(score, y)) +
    geom_hline(data = background_level, aes(yintercept = level), linewidth = 0.3, linetype = "dashed", colour = "grey50") +
    geom_point(aes(colour = status), size = 0.5, alpha = 0.8, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "black") +
    geom_text(data = stats, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.1,
              size = 7 / .pt, family = "Arial", lineheight = 0.9) +
    facet_wrap(~view, nrow = 1) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = sprintf("Factor 1 score without %s", gene), y = sprintf("Xenium nuclear\n%s (log1p)", gene)) +
    theme_7pt + theme(panel.spacing = unit(2, "mm"))
  n_views <- length(unique(df$view))
  save_fixed(p + plot_layout(widths = unit(n_views * 18 + (n_views - 1) * 2, "mm"), heights = unit(28, "mm")), path)
}
case_scatter(case_a, out$g)
# Numbers behind box and a (quoted in R2-10): per cell type, mask status, n cores, Spearman r with the score
# without the gene, median log(CP10k + 1) of the gene and of the reference genes, and the dashed background level
write_csv(case_a %>% group_by(gene, view, status) %>%
            summarise(n = n(), spearman_r = cor(y, score, method = "spearman"), median_gene = median(y),
                      median_reference = median(log1p(background)), background_level = log1p(mean(background)),
                      .groups = "drop"), out$csv)

# Supplementary Fig 27a, b: overall score vs snRNA-seq Factor 1 of the same biopsies, and vs eGFR (widths only)
corner <- function(x, y) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1, size = 7 / .pt, family = "Arial", lineheight = 0.9,
           label = sprintf("n = %d\nr = %.2f\nP = %s", sum(is.finite(x) & is.finite(y)), unname(ct$estimate), fmt_p(ct$p.value)))
}
score_mm <- 28
snrna <- read_csv(snrna_factors_obs_csv, show_col_types = FALSE) %>% select(sample_id = Sample, snrna = Factor1)
g_df <- xenium %>% inner_join(snrna, by = "sample_id")
p_g <- ggplot(g_df, aes(snrna, overall)) +
  geom_point(size = 0.6, colour = "grey30", stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "black") +
  corner(g_df$snrna, g_df$overall) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "snRNA-seq Factor 1 score", y = "Xenium Factor 1 score") +
  theme_7pt

h_df <- xenium %>% filter(is.finite(eGFR_at_biopsy)) %>% mutate(group = ifelse(condition == "CTRL", "Control", "Disease"))
p_h <- ggplot(h_df, aes(overall, eGFR_at_biopsy)) +
  geom_point(aes(colour = group), size = 0.6, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3, colour = "black") +
  corner(h_df$overall, h_df$eGFR_at_biopsy) +
  scale_colour_manual(values = c(Control = "#E69F00", Disease = "grey30"), name = NULL,
                      guide = guide_legend(override.aes = list(size = 1.5))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "Xenium Factor 1 score", y = "eGFR (ml/min/1.73 m²)") +
  theme_7pt + theme(legend.position = "bottom")

# box: as wide as g and h plus the 0.2 cm gap between panels in the assembled figure
target_cm <- width_cm(p_g + plot_layout(widths = unit(score_mm, "mm"), heights = unit(score_mm, "mm"))) +
  width_cm(p_h + plot_layout(widths = unit(score_mm, "mm"), heights = unit(score_mm, "mm"))) + 0.2
body_mm <- 30
overhead_cm <- width_cm(p_box + plot_layout(widths = unit(body_mm, "mm"), heights = unit(28, "mm"))) - body_mm / 10
save_fixed(p_box + plot_layout(widths = unit((target_cm - overhead_cm) * 10, "mm"), heights = unit(28, "mm")), out$f)
