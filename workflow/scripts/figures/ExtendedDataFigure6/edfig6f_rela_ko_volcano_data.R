# Source data for Extended Data Fig 6f: RelA knockout (EC_AB) versus non-targeting control (EC_AA) bulk RNA-seq,
# DESeq2: log2 fold change and adjusted P per gene (genes with an adjusted P, first row per gene name), in the
# order of the DESeq2 table.
if (exists("snakemake")) {
  degs_txt <- snakemake@input[["degs"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  degs_txt <- "data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt"
  csv_out <- "results/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.csv"
}

suppressPackageStartupMessages({
  library(data.table)
})

ko <- fread(degs_txt)[!is.na(padj)]
ko <- ko[!duplicated(rowname), .(gene = rowname, logFC = log2FoldChange, padj)]
message("Genes: ", nrow(ko))
readr::write_csv(ko, csv_out)
