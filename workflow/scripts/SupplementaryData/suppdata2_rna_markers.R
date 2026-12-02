# Supplementary Data 2: snRNA-seq marker genes of the level-1 cell types and the level-2 states, the full Seurat
# FindAllMarkers results (SCT assay, positive markers, log2FC >= 0.25, min.pct 0.1, Wilcoxon test, Bonferroni-
# adjusted P; seurat.smk find_celltype_markers / find_level2_markers). All rows in their original order; columns
# reordered, values unchanged; the level-2 state dPT is named aPT2.
if (exists("snakemake")) {
  level1_csv <- snakemake@input[["level1"]]
  level2_csv <- snakemake@input[["level2"]]
  level1_out <- snakemake@output[["level1"]]
  level2_out <- snakemake@output[["level2"]]
} else {
  level1_csv <- "results/seurat/subset_high_quality/markers/findallmarkers_level1.csv"
  level2_csv <- "results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
  level1_out <- "results/SupplementaryData/SupplementaryData2_rna_markers_level1.csv"
  level2_out <- "results/SupplementaryData/SupplementaryData2_rna_markers_level2.csv"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

columns <- c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val", "p_val_adj")
export <- function(path, out, relabel = character(0)) {
  # Read as text and written back unchanged: readr misreads numbers below ~1e-308 (e.g. p = 1.88e-319 as
  # 1.88e-303), and these tables contain p-values down to 2e-323
  x <- read_csv(path, col_types = cols(.default = col_character()), na = character())
  y <- x %>%
    select(all_of(columns)) %>%
    mutate(cluster = ifelse(cluster %in% names(relabel), unname(relabel[cluster]), cluster))
  message(basename(out), ": ", nrow(y), " rows, ", n_distinct(y$cluster), " groups (", paste(unique(y$cluster), collapse = ", "),
          "); adjusted P < 0.05: ", sum(as.numeric(y$p_val_adj) < 0.05))
  write_csv(y, out, na = "")
}
export(level1_csv, level1_out)
export(level2_csv, level2_out, relabel = c(dPT = "aPT2"))
