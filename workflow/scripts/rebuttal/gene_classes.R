# One class per gene with MCFA loadings: ribosomal protein (RPL, RPS, RPLP), antisense lncRNA (GENCODE
# lncRNA overlapping a gene on the opposite strand; host genes listed), GO nuclear speck, or
# other. Uses GENCODE v32 (the Cell Ranger 2020-A annotation); gene names absent from it are flagged.
suppressPackageStartupMessages({
  library(dplyr)
  library(GenomicRanges)
})

if (exists("snakemake")) {
  gtf_path <- snakemake@input[["gtf"]]
  loadings_path <- snakemake@input[["loadings"]]
  gene_set_path <- snakemake@input[["gene_set"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  gtf_path <- "results/reference/gencode.v32.primary_assembly.annotation.gtf.gz"
  loadings_path <- "results/MCFA/loadings~hvg~5.csv"
  gene_set_path <- "results/rebuttal/other_factors/go_nuclear_speck.csv"
  csv_path <- "results/rebuttal/other_factors/gene_classes.csv"
}

genes_gtf <- rtracklayer::import(gtf_path, feature.type = "gene")
genes_gtf <- genes_gtf[!duplicated(genes_gtf$gene_name)]

lnc <- genes_gtf[genes_gtf$gene_type == "lncRNA"]
opposite <- invertStrand(lnc)
hits <- findOverlaps(opposite, genes_gtf, ignore.strand = FALSE)
hits <- hits[genes_gtf$gene_name[subjectHits(hits)] != lnc$gene_name[queryHits(hits)]]
hosts <- data.frame(gene = lnc$gene_name[queryHits(hits)], host = genes_gtf$gene_name[subjectHits(hits)]) %>%
  group_by(gene) %>%
  summarise(antisense_host = paste(sort(unique(host)), collapse = ";"), .groups = "drop")

speck <- read.csv(gene_set_path)$gene
genes <- unique(sub("^[^:]+:", "", read.csv(loadings_path)$variable))

classes <- data.frame(gene = genes) %>%
  left_join(data.frame(gene = genes_gtf$gene_name, gene_type = genes_gtf$gene_type), by = "gene") %>%
  left_join(hosts, by = "gene") %>%
  mutate(in_gtf = !is.na(gene_type),
         class = case_when(grepl("^RP[LS]P?[0-9]", gene) ~ "Ribosomal protein",
                           !is.na(antisense_host) ~ "Antisense lncRNA",
                           gene %in% speck ~ "Nuclear speck (GO)",
                           TRUE ~ "Other"))

write.csv(classes, csv_path, row.names = FALSE)
