# Source data for Extended Data Fig 6g: GSEA of candidate NF-kB-regulated aPT genes (aPT-up genes linked to
# aPT-open peaks with an NF-kB family motif; RelA_KO.smk nfkb_candidates_in_ko) along the RelA KO vs control
# DESeq2 Wald statistic: per gene its rank, statistic, set membership and the running enrichment score, with the
# set's NES and permutation P.
if (exists("snakemake")) {
  degs_txt <- snakemake@input[["degs"]]
  genes_csv <- snakemake@input[["genes"]]
  gsea_csv <- snakemake@input[["csv"]]
  csv_out <- snakemake@output[["csv"]]
  gene_sets <- unlist(snakemake@params[["gene_sets"]])
} else {
  degs_txt <- "data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt"
  genes_csv <- "results/RelA_KO/nfkb_candidates_ko_genes.csv"
  gsea_csv <- "results/RelA_KO/nfkb_candidates_ko.csv"
  csv_out <- "results/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.csv"
  gene_sets <- c("nfkb_all")
}

suppressPackageStartupMessages({
  library(data.table)
})

# Wald statistic, ranked high to low, as in nfkb_candidates_in_ko.py
ko <- fread(degs_txt)[!is.na(stat)]
ko <- ko[!duplicated(rowname)]
scores <- ko[order(-stat), .(gene = rowname, score = stat)]
n <- nrow(scores)

genes <- fread(genes_csv)[gene_set %in% gene_sets]
gsea <- fread(gsea_csv)[gene_set %in% gene_sets]

running_sum <- function(in_set) {
  w <- abs(scores$score)
  cumsum(ifelse(in_set, w / sum(w[in_set]), -1 / (n - sum(in_set))))
}

out <- rbindlist(lapply(gene_sets, function(s) {
  in_set <- scores$gene %in% genes[gene_set == s, gene]
  stat <- gsea[gene_set == s]
  data.table(gene_set = s, rank = seq_len(n), gene = scores$gene, wald_stat = scores$score, in_set = in_set,
             running_es = running_sum(in_set), n_tested_in_ko = stat$n_tested_in_ko, NES = stat$NES,
             gsea_p = stat$gsea_p, n_permutations = stat$n_permutations)
}))
readr::write_csv(out, csv_out)
