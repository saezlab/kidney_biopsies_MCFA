# Cell type composition by condition, for snRNA-seq (level2 annotations) or snATAC-seq (shared level1 annotations).
# For snATAC-seq only the clusters listed in annotation_csv are counted. RNA level2 dPT is named aPT2.
# Modes: with annotations input, count nuclei per sample and label and write csv; with a source input,
# draw the plot from that table.
library(magrittr)
library(ggplot2)

if (exists("snakemake")) {
  annotations_path <- snakemake@input[["annotations"]]
  source_in <- snakemake@input[["source"]]
  metadata_path <- snakemake@input[["metadata"]]
  level1_path <- snakemake@input[["annotation_csv"]]
  plot_path <- snakemake@output[["plot"]]
  csv_path <- snakemake@output[["csv"]]
  modality <- snakemake@params[["modality"]]
} else {
  annotations_path <- "results/seurat/subset_high_quality/metadata_annotations.csv"
  source_in <- NULL
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  level1_path <- NULL
  plot_path <- "plots/figures/Figure1Ext/ext1f_rna_level2_composition.pdf"
  csv_path <- "results/figures/ext1f_rna_level2_composition.csv"
  modality <- "rna"
}

# Colours match the RNA and ATAC UMAPs
label_colors <- c(
  "PT" = "#C05A3A", "aPT" = "#D66F45", "aPT2" = "#8F4B2F",
  "TAL" = "#C2B35A", "DCT" = "#3F8D3A",
  "CNT" = "#6BD868", "PC" = "#4FAE78", "CNT_PC" = "#6BD868",
  "IC-A" = "#3D8F93", "IC-B" = "#8AD5CC", "IC" = "#3D8F93",
  "FIB" = "#7C55A5", "VSM-P" = "#5E3E88", "MES" = "#B38AD5", "Stromal" = "#7C55A5",
  "EC" = "#5E8FBA", "Immune" = "#C83FA8", "POD" = "#D8908C", "PEC" = "#E8B1AA"
)

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "control_AKI", "control")
disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "Control (AKI)", "Control")

legend_title <- if (modality == "rna") "Cell type (snRNA-seq, level2)" else "Cell type (snATAC-seq, level1)"

if (is.null(source_in)) {
  if (modality == "rna") {
    cells <- read.csv(annotations_path) %>%
      dplyr::transmute(sample, label = dplyr::recode(level2, dPT = "aPT2")) %>%
      dplyr::filter(!is.na(label), label != "")
  } else {
    level1 <- read.csv(level1_path)
    cells <- read.csv(annotations_path, row.names = 1) %>%
      tibble::rownames_to_column("cell") %>%
      dplyr::transmute(sample = sub("#.*", "", cell), cluster) %>%
      dplyr::inner_join(level1, by = "cluster") %>%
      dplyr::transmute(sample, label = level1)
  }

  metadata <- read.csv(metadata_path) %>%
    dplyr::select(sample, disease)

  counts <- cells %>%
    dplyr::count(sample, label, name = "n") %>%
    dplyr::left_join(metadata, by = "sample")

  excluded <- counts %>% dplyr::filter(!disease %in% disease_levels) %>% dplyr::distinct(sample, disease)
  if (nrow(excluded) > 0) {
    message("Samples without a plotted condition (excluded): ",
            paste0(excluded$sample, " (", excluded$disease, ")", collapse = ", "))
  }

  counts <- counts %>%
    dplyr::filter(disease %in% disease_levels) %>%
    dplyr::mutate(
      Condition = factor(disease, levels = disease_levels, labels = disease_labels),
      label = factor(label, levels = intersect(names(label_colors), unique(label)))
    )

  write.csv(counts, csv_path, row.names = FALSE)
} else {
  # Nuclei per sample and label (written above)
  counts <- read.csv(source_in, stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      Condition = factor(Condition, levels = disease_labels),
      label = factor(label, levels = intersect(names(label_colors), unique(label)))
    )
}
if (is.null(plot_path)) quit(save = "no")

by_condition <- counts %>%
  dplyr::group_by(Condition, label) %>%
  dplyr::summarise(n = sum(n), .groups = "drop_last") %>%
  dplyr::mutate(Proportion = n / sum(n)) %>%
  dplyr::ungroup()

# Compact keys so all 16 RNA level2 labels fit next to the panel
legend_theme <- theme(legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 7))

p1 <- ggplot(by_condition, aes(x = Condition, y = Proportion, fill = label)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = label_colors, drop = TRUE) +
  labs(x = NULL, y = "Proportion of nuclei", fill = legend_title) +
  theme_classic(base_size = 9) +
  legend_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(plot_path, p1, width = 9, height = 8, units = "cm", useDingbats = FALSE)
