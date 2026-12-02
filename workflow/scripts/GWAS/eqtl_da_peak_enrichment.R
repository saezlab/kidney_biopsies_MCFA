# GTEx kidney cis-eQTL variants (Sergio; significant variant-gene pairs only) in PT/aPT pseudobulk DA peaks (R1-10).
# Per tested ArchR peak: whether it contains an eQTL variant (any significant variant, or a gene's lead variant),
# by coordinate (hg38, 1-based, both peak ends inclusive). aPT-open and PT-open peaks against ns peaks, so the
# reference is peaks and no background of non-significant variants is needed; peaks rather than variants are
# counted because significant eQTL variants include every variant in LD with the signal. Fisher's exact test overall
# and within promoter / non-promoter peaks, and a logistic model adjusted for promoter status and distance to the
# TSS, because eQTL detection is highest near TSSs and the DA classes differ in promoter share. Pairs supported by
# fewer than ma_samples_min samples carrying the minor allele are dropped.
if (exists("snakemake")) {
  eqtl_tsv <- snakemake@input[["eqtl"]]
  da_csv <- snakemake@input[["csv"]]
  enrichment_csv <- snakemake@output[["enrichment"]]
  adjusted_csv <- snakemake@output[["adjusted"]]
  ma_samples_min <- as.integer(snakemake@params[["ma_samples_min"]])
} else {
  eqtl_tsv <- "data/GWAS/gtex_kidney_eqtl_pairs_clean.tsv.gz"
  da_csv <- "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
  enrichment_csv <- "results/GWAS/eqtl_PT_aPT_DA_enrichment.csv"
  adjusted_csv <- "results/GWAS/eqtl_PT_aPT_DA_enrichment_adjusted.csv"
  ma_samples_min <- 2L
}

suppressPackageStartupMessages(library(data.table))

da <- fread(cmd = paste("zcat", shQuote(da_csv)), select = c("peak", "chrom", "start", "end", "peakType",
                                                             "distToTSS", "direction"))
eqtl <- fread(cmd = paste("zcat", shQuote(eqtl_tsv)),
              select = c("chr", "pos", "ma_samples", "is_lead_variant_for_gene"))[ma_samples >= ma_samples_min]

setkey(da, chrom, start, end)
peaks_hit <- function(v) {
  v <- unique(v[, .(chrom = chr, start = pos, end = pos)])
  unique(foverlaps(v, da, by.x = c("chrom", "start", "end"), type = "within", nomatch = NULL)$peak)
}
variant_sets <- c("any eQTL variant", "lead eQTL variant")
da[, (variant_sets[1]) := peak %in% peaks_hit(eqtl)]
da[, (variant_sets[2]) := peak %in% peaks_hit(eqtl[is_lead_variant_for_gene == TRUE])]
da[, promoter := peakType == "Promoter"]
da[, tss_distance := cut(abs(distToTSS), c(-1, 1e3, 5e3, 2e4, 1e5, Inf),
                         labels = c("<=1 kb", "1-5 kb", "5-20 kb", "20-100 kb", ">100 kb"))]

enrichment <- rbindlist(lapply(variant_sets, function(vs) {
  rbindlist(lapply(c("all", "promoter", "non-promoter"), function(stratum) {
    d <- switch(stratum, all = da, promoter = da[promoter == TRUE], "non-promoter" = da[promoter == FALSE])
    rbindlist(lapply(c("aPT-open", "PT-open"), function(dir) {
      x <- d[direction %in% c(dir, "ns")]
      is_dir <- x$direction == dir
      has <- x[[vs]]
      ft <- fisher.test(table(factor(is_dir, c(TRUE, FALSE)), factor(has, c(TRUE, FALSE))))
      data.table(variants = vs, peaks = stratum, direction = dir,
                 n_peaks = sum(is_dir), n_peaks_with_variant = sum(is_dir & has), pct = 100 * mean(has[is_dir]),
                 n_ns = sum(!is_dir), n_ns_with_variant = sum(!is_dir & has), pct_ns = 100 * mean(has[!is_dir]),
                 odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2],
                 p = ft$p.value)
    }))
  }))
}))
enrichment[, ma_samples_min := ma_samples_min]
fwrite(enrichment, enrichment_csv)
print(enrichment)

adjusted <- rbindlist(lapply(variant_sets, function(vs) {
  rbindlist(lapply(c("aPT-open", "PT-open"), function(dir) {
    x <- da[direction %in% c(dir, "ns")]
    x[, `:=`(is_dir = direction == dir, has = get(vs))]
    fit <- glm(has ~ is_dir + promoter + tss_distance, data = x, family = binomial)
    co <- summary(fit)$coefficients["is_dirTRUE", ]
    data.table(variants = vs, direction = dir, covariates = "promoter + TSS distance (5 bins)",
               odds_ratio = exp(co[["Estimate"]]),
               ci_low = exp(co[["Estimate"]] - 1.96 * co[["Std. Error"]]),
               ci_high = exp(co[["Estimate"]] + 1.96 * co[["Std. Error"]]),
               p = co[["Pr(>|z|)"]])
  }))
}))
adjusted[, ma_samples_min := ma_samples_min]
fwrite(adjusted, adjusted_csv)
print(adjusted)
cat("Promoter share by class:\n")
print(da[, .(n = .N, pct_promoter = 100 * mean(promoter)), keyby = direction])
