if (exists("snakemake")) {
  peak_types_csv <- snakemake@input[["peak_types"]]
  peak_gene_table_csv <- snakemake@input[["peak_gene_table"]]
  summary_out <- snakemake@output[["summary"]]
  linked_out <- snakemake@output[["linked"]]
} else {
  peak_types_csv <- "results/ATAC/PT_aPT_DA_nfkb_motif_peak_types.csv"
  peak_gene_table_csv <- "results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
  summary_out <- "results/ATAC/PT_aPT_DA_nfkb_motif_summary.csv"
  linked_out <- "results/ATAC/PT_aPT_DA_nfkb_linked_counts.csv"
}

# Summaries quoted in R1-07 / R3-09. (1) Per direction (aPT-open, PT-open, ns): tested peaks, peaks with an
# NF-kB family motif and their share, and, among motif and non-motif peaks, the share at promoters and in
# intronic or distal regions (from da_nfkb_motif_peak_types). (2) aPT-open peaks with an NF-kB family motif
# linked by ArchR promoter assignment to an aPT-up gene: distinct peaks and genes.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(data.table)
})

pt <- read_csv(peak_types_csv, show_col_types = FALSE)
summary <- pt %>%
  group_by(direction) %>%
  summarise(n_peaks = sum(N),
            n_nfkb = sum(N[nfkb_motif]),
            pct_nfkb = 100 * n_nfkb / n_peaks,
            pct_promoter_nfkb = 100 * sum(N[nfkb_motif & peakType == "Promoter"]) / n_nfkb,
            pct_intronic_distal_nfkb = 100 * sum(N[nfkb_motif & peakType %in% c("Intronic", "Distal")]) / n_nfkb,
            pct_promoter_no_nfkb = 100 * sum(N[!nfkb_motif & peakType == "Promoter"]) / sum(N[!nfkb_motif]),
            .groups = "drop")

tab <- fread(cmd = paste("zcat", shQuote(peak_gene_table_csv)))
hits <- tab[direction == "aPT-open" & gene_direction == "aPT-up" & !is.na(nfkb_motifs) & nzchar(nfkb_motifs)]
linked <- tibble(set = "aPT-open NF-kB-motif peaks linked to aPT-up genes",
                 n_peaks = uniqueN(hits$peak), n_genes = uniqueN(hits$gene))

write_csv(summary, summary_out)
write_csv(linked, linked_out)
print(summary)
print(linked)
