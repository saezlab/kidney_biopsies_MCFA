# Putative target genes of fine-mapped eGFR variants in tested PT/aPT peaks (aPT-open, PT-open, ns), from two
# independent sources: (1) the ArchR promoter link of the peak containing the variant (nearest gene of a peak of
# peak type "Promoter", as in da_de_peak_gene_table.R) and (2) GTEx kidney cis-eQTLs of the variant itself
# (joined on chromosome, position and alleles). One row per variant-gene pair, with the gene's pseudobulk aPT vs PT
# DE statistics and PT Factor 1 loading. eQTL direction is oriented to the eGFR-raising allele: the CARMA z-score
# is for effect_allele_hg38_oriented, and the GTEx slope is for ALT. eQTL pairs supported by a single sample
# carrying the minor allele (ma_samples < ma_samples_min) are dropped.
if (exists("snakemake")) {
  variants_csv <- snakemake@input[["variants"]]
  eqtl_tsv <- snakemake@input[["eqtl"]]
  de_csv <- snakemake@input[["de_csv"]]
  loadings_csv <- snakemake@input[["loadings"]]
  out_csv <- snakemake@output[["csv"]]
  summary_csv <- snakemake@output[["summary"]]
  pip_min <- as.numeric(snakemake@params[["pip_min"]])
  ma_samples_min <- as.integer(snakemake@params[["ma_samples_min"]])
} else {
  variants_csv <- "results/GWAS/egfr_variants_PT_aPT_DA.csv"
  eqtl_tsv <- "data/GWAS/gtex_kidney_eqtl_pairs_clean.tsv.gz"
  de_csv <- "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
  loadings_csv <- "results/MCFA/loadings~hvg~5.csv"
  out_csv <- "results/GWAS/egfr_variant_target_genes.csv"
  summary_csv <- "results/GWAS/egfr_variant_target_genes_summary.csv"
  pip_min <- 0.1
  ma_samples_min <- 2L
}

suppressPackageStartupMessages(library(data.table))

classes <- c("aPT-open", "PT-open", "ns")

variants <- fread(variants_csv)[class %in% classes]
eqtl <- fread(cmd = paste("zcat", shQuote(eqtl_tsv)))[ma_samples >= ma_samples_min]
de <- fread(cmd = paste("zcat", shQuote(de_csv)))[, .(gene, gene_direction = direction, gene_log2FC = logFC,
                                                     gene_t = t, gene_adjP = adj.P.Val)]
loadings <- fread(loadings_csv)[view == "PT" & Factor == "Factor1", .(gene = variable, pt_factor1_loading = Loading)]

# ArchR promoter links of variant peaks (link_type "promoter")
links <- unique(variants[peakType == "Promoter", .(archr_peak, gene = nearestGene)])
links <- links[!is.na(gene) & nzchar(gene)]
links[, link_type := "promoter"]
link_pairs <- merge(variants[, .(variant_id, archr_peak)], links, by = "archr_peak", allow.cartesian = TRUE)

# eQTL genes of the variants, oriented to the eGFR-raising allele
eqtl_pairs <- merge(variants[, .(variant_id, chr, pos_hg38, REF, ALT, gwas_z, effect_allele_is_ALT)],
                    eqtl[, .(chr, pos_hg38 = pos, REF = ref, ALT = alt, gene = gene_name, eqtl_slope = slope,
                             eqtl_p = pval_nominal, eqtl_ma_samples = ma_samples)],
                    by = c("chr", "pos_hg38", "REF", "ALT"))
eqtl_pairs[, egfr_up_allele_expression := fifelse(sign(gwas_z) * fifelse(effect_allele_is_ALT, 1, -1) *
                                                    eqtl_slope > 0, "up", "down")]
eqtl_pairs <- eqtl_pairs[, .(variant_id, gene, eqtl_slope, eqtl_p, eqtl_ma_samples, egfr_up_allele_expression)]

tab <- merge(link_pairs[, .(variant_id, gene, link_type)], eqtl_pairs, by = c("variant_id", "gene"), all = TRUE)
tab[, evidence := fifelse(!is.na(link_type) & !is.na(eqtl_slope), "link + eQTL",
                          fifelse(!is.na(link_type), "link", "eQTL"))]
tab <- merge(variants[, .(variant_id, rsid, chr, pos_hg38, REF, ALT, pip, gwas_z, locus, credible_set, archr_peak,
                          class, peak_log2FC = logFC, peak_adjP = adj.P.Val, peakType)],
             tab, by = "variant_id")
tab <- merge(tab, de, by = "gene", all.x = TRUE)
tab <- merge(tab, loadings, by = "gene", all.x = TRUE)
tab[, concordant := (class == "aPT-open" & gene_direction %in% "aPT-up") |
                    (class == "PT-open" & gene_direction %in% "PT-up")]
tab[, class := factor(class, classes)]
setcolorder(tab, c("variant_id", "rsid", "chr", "pos_hg38", "REF", "ALT", "pip", "gwas_z", "locus", "credible_set",
                   "archr_peak", "class", "peak_log2FC", "peak_adjP", "peakType", "gene", "evidence", "link_type",
                   "eqtl_slope", "eqtl_p", "eqtl_ma_samples", "egfr_up_allele_expression", "gene_direction",
                   "gene_log2FC", "gene_t", "gene_adjP", "pt_factor1_loading", "concordant"))
setorder(tab, class, -pip, evidence, gene)
fwrite(tab, out_csv)

summary <- rbindlist(lapply(c("all", paste0("PIP > ", pip_min)), function(subset) {
  rbindlist(lapply(classes, function(cl) {
    v <- variants[class == cl & (subset == "all" | pip > pip_min)]
    t <- tab[variant_id %in% v$variant_id]
    data.table(subset = subset, class = cl, n_variants = nrow(v),
               n_with_link = uniqueN(t[!is.na(link_type), variant_id]),
               n_with_eqtl = uniqueN(t[!is.na(eqtl_slope), variant_id]),
               n_with_link_and_eqtl_same_gene = uniqueN(t[evidence == "link + eQTL", variant_id]),
               n_genes = uniqueN(t$gene),
               n_genes_concordant_de = uniqueN(t[concordant == TRUE, gene]),
               genes_link_and_eqtl = paste(sort(unique(t[evidence == "link + eQTL", gene])), collapse = ";"),
               genes_concordant_de = paste(sort(unique(t[concordant == TRUE, gene])), collapse = ";"))
  }))
}))
fwrite(summary, summary_csv)
print(summary)
