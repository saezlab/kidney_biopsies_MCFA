# Source data for Fig 5i: PROGENy pathway activities (ULM) for RelA KO vs control after injury
# (bulk RNA-seq), with adjusted P-values; copied unchanged from results/RelA_KO/progeny_pathways.csv.
if (exists("snakemake")) {
  pathways_path <- snakemake@input[["pathways"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  pathways_path <- "results/RelA_KO/progeny_pathways.csv"
  csv_path <- "results/figures/Figure5/Fig5i_rela_progeny.csv"
}

pathways <- readr::read_csv(pathways_path, show_col_types = FALSE)
readr::write_csv(dplyr::select(pathways, "Pathway", "act", "padj"), csv_path)
