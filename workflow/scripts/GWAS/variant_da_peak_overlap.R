# All CARMA fine-mapped eGFR variants (Sergio, 8,901 variants in 678 loci) classified by the PT/aPT pseudobulk
# DA call of the ArchR peak containing them: aPT-open / PT-open / ns (tested peaks), "ArchR peak, not tested" or
# "no ArchR peak". Overlap is by coordinate: the variant position (hg38, 1-based) inside the ArchR peak, both ends
# inclusive (ArchR peaks are 1-based closed, end - start = 500, 501 bp). The full fine-mapped set replaces the
# earlier input (variants preselected by Sergio's PT peaks), which under-sampled aPT-open chromatin.
# Summary per class: variants, variants with PIP > pip_min, summed and mean PIP, loci. Enrichment: per tested
# peak, whether it contains a fine-mapped variant (any PIP, or PIP > pip_min); aPT-open and PT-open peaks against
# ns peaks (Fisher's exact test), and a logistic model adjusted for promoter status and distance to the TSS, because
# the DA classes differ in promoter share. Peaks rather than variants are counted, because variants in LD cluster in
# the same peak. CARMA PIPs are per-variant over the whole locus, so they are summed, never normalised per credible set.
if (exists("snakemake")) {
  variants_tsv <- snakemake@input[["variants"]]
  da_csv <- snakemake@input[["csv"]]
  annotation_csv <- snakemake@input[["annotation"]]
  out_csv <- snakemake@output[["csv"]]
  summary_csv <- snakemake@output[["summary"]]
  enrichment_csv <- snakemake@output[["enrichment"]]
  adjusted_csv <- snakemake@output[["adjusted"]]
  pip_min <- as.numeric(snakemake@params[["pip_min"]])
} else {
  variants_tsv <- "data/GWAS/carma_variants_canonical_1bp_hg38.tsv"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  annotation_csv <- "results/ATAC/peak_annotation.csv.gz"
  out_csv <- "results/GWAS/egfr_variants_PT_aPT_DA.csv"
  summary_csv <- "results/GWAS/egfr_variants_PT_aPT_DA_summary.csv"
  enrichment_csv <- "results/GWAS/egfr_variants_PT_aPT_DA_enrichment.csv"
  adjusted_csv <- "results/GWAS/egfr_variants_PT_aPT_DA_enrichment_adjusted.csv"
  pip_min <- 0.1
}

suppressPackageStartupMessages(library(data.table))

classes <- c("aPT-open", "PT-open", "ns", "ArchR peak, not tested", "no ArchR peak")

variants <- fread(variants_tsv)
variants[, variant_id := paste(chr, pos_hg38, REF, ALT, sep = ":")]
da <- fread(cmd = paste("zcat", shQuote(da_csv)))
annotation <- fread(cmd = paste("zcat", shQuote(annotation_csv)), select = c("peak", "chrom", "start", "end"))

# Variant positions as zero-width intervals
pos <- variants[, .(variant_id, chrom = chr, start = pos_hg38, end = pos_hg38)]
setkey(da, chrom, start, end)
setkey(annotation, chrom, start, end)

in_any <- foverlaps(pos, annotation, by.x = c("chrom", "start", "end"), type = "within", nomatch = NULL)
in_da <- foverlaps(pos, da[, .(chrom, start, end, archr_peak = peak, direction, logFC, adj.P.Val,
                               peakType, nearestGene)],
                   by.x = c("chrom", "start", "end"), type = "within", nomatch = NULL)

out <- merge(variants, in_da[, .(variant_id, archr_peak, direction, logFC, adj.P.Val, peakType, nearestGene)],
             by = "variant_id", all.x = TRUE, sort = FALSE)
out <- merge(out, in_any[, .(variant_id, any_archr_peak = peak)], by = "variant_id", all.x = TRUE, sort = FALSE)
out[, class := fifelse(!is.na(direction), direction,
                       fifelse(!is.na(any_archr_peak), "ArchR peak, not tested", "no ArchR peak"))]
out[is.na(archr_peak), archr_peak := any_archr_peak]
out[, c("direction", "any_archr_peak") := NULL]
out[, class := factor(class, classes)]
setcolorder(out, c("variant_id", "rsid", "chr", "pos_hg38", "REF", "ALT", "pip", "locus", "credible_set",
                   "archr_peak", "class", "logFC", "adj.P.Val", "peakType", "nearestGene"))
setorder(out, class, -pip)
fwrite(out, out_csv)

summary <- out[, .(n_variants = .N, n_variants_pip = sum(pip > pip_min), sum_pip = sum(pip), mean_pip = mean(pip),
                   n_loci = uniqueN(locus), n_peaks = uniqueN(archr_peak, na.rm = TRUE)), keyby = class]
summary[, pip_min := pip_min]
tested <- c("aPT-open", "PT-open", "ns")
summary[, pct_variants_in_tested := fifelse(class %in% tested,
                                            100 * n_variants / sum(n_variants[class %in% tested]), NA_real_)]
peak_share <- da[, .(n_tested_peaks = .N), by = .(class = factor(direction, classes))]
summary <- merge(summary, peak_share, by = "class", all.x = TRUE)
summary[, pct_tested_peaks := 100 * n_tested_peaks / nrow(da)]
summary[, sum_pip_per_1000_peaks := 1000 * sum_pip / n_tested_peaks]
fwrite(summary, summary_csv)
print(summary)

# Peak-level enrichment against ns peaks
peak_variants <- out[class %in% tested, .(any = TRUE, high_pip = any(pip > pip_min)), by = archr_peak]
peaks <- merge(da[, .(archr_peak = peak, direction, peakType, distToTSS)], peak_variants, by = "archr_peak",
               all.x = TRUE)
peaks[is.na(any), `:=`(any = FALSE, high_pip = FALSE)]
enrichment <- rbindlist(lapply(c("aPT-open", "PT-open"), function(dir) {
  rbindlist(lapply(c("any", "high_pip"), function(col) {
    x <- peaks[direction %in% c(dir, "ns")]
    has <- x[[col]]
    is_dir <- x$direction == dir
    ft <- fisher.test(table(factor(is_dir, c(TRUE, FALSE)), factor(has, c(TRUE, FALSE))))
    data.table(direction = dir, variants = if (col == "any") "any PIP" else paste0("PIP > ", pip_min),
               n_peaks = sum(is_dir), n_peaks_with_variant = sum(is_dir & has), pct = 100 * mean(has[is_dir]),
               n_ns = sum(!is_dir), n_ns_with_variant = sum(!is_dir & has), pct_ns = 100 * mean(has[!is_dir]),
               odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value)
  }))
}))
fwrite(enrichment, enrichment_csv)
print(enrichment)

# Adjusted for promoter status and distance to the TSS (same bins as eqtl_da_peak_enrichment.R)
peaks[, promoter := peakType == "Promoter"]
peaks[, tss_distance := cut(abs(distToTSS), c(-1, 1e3, 5e3, 2e4, 1e5, Inf),
                            labels = c("<=1 kb", "1-5 kb", "5-20 kb", "20-100 kb", ">100 kb"))]
adjusted <- rbindlist(lapply(c("aPT-open", "PT-open"), function(dir) {
  rbindlist(lapply(c("any", "high_pip"), function(col) {
    x <- peaks[direction %in% c(dir, "ns")]
    x[, `:=`(is_dir = direction == dir, has = get(col))]
    fit <- glm(has ~ is_dir + promoter + tss_distance, data = x, family = binomial)
    co <- summary(fit)$coefficients["is_dirTRUE", ]
    data.table(direction = dir, variants = if (col == "any") "any PIP" else paste0("PIP > ", pip_min),
               covariates = "promoter + TSS distance (5 bins)", odds_ratio = exp(co[["Estimate"]]),
               ci_low = exp(co[["Estimate"]] - 1.96 * co[["Std. Error"]]),
               ci_high = exp(co[["Estimate"]] + 1.96 * co[["Std. Error"]]), p = co[["Pr(>|z|)"]])
  }))
}))
fwrite(adjusted, adjusted_csv)
print(adjusted)
