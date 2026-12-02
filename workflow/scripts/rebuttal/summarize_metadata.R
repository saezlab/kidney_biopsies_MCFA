if (exists("snakemake")) {
  metadata <- snakemake@input[["metadata"]]
  annotations <- snakemake@input[["annotations"]]
  metadata_final <- snakemake@input[["sample_metadata"]]
  soupx_rho <- snakemake@input[["soupx_rho"]]
  qc_out <- snakemake@output[["qc"]]
  samples_out <- snakemake@output[["samples"]]
  correlations_out <- snakemake@output[["correlations"]]
  summary_out <- snakemake@output[["summary"]]
  # "years": exact biopsy age (not published); "bin": 5-year bins, tested on the bin rank
  biopsy_age <- snakemake@params[["biopsy_age"]]
} else {
  metadata <- "results/seurat/subset_high_quality/metadata.csv"
  annotations <- "config/RNA_level1_annotations.csv"
  metadata_final <- "results/metadata/sample_metadata_exact_ages.csv"
  soupx_rho <- "results/rebuttal/soupx_rho_by_sample.csv"
  qc_out <- "results/rebuttal/qc.csv"
  samples_out <- "results/rebuttal/samples.csv"
  correlations_out <- "results/rebuttal/correlations.csv"
  summary_out <- "results/rebuttal/dpt_summary.csv"
  biopsy_age <- "years"
}
stopifnot("params biopsy_age must be 'years' or 'bin'" = biopsy_age %in% c("years", "bin"))
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr)})
md <- read_csv(metadata, show_col_types = FALSE)
a <- read.csv(annotations, check.names = FALSE)
p <- read_csv(metadata_final, show_col_types = FALSE)
if (biopsy_age == "bin") {
  # Bin rank 0, 1, 2, ... of the 5-year bins "0-5", "5-10", ... (0-4, 5-9, ... completed years)
  p$biopsy_age_bin_rank <- as.integer(sub("-.*", "", p$biopsy_age_bin)) / 5
  age_variable <- "biopsy_age_bin_rank"
  age_columns <- c("biopsy_age_bin", "biopsy_age_bin_rank")
} else {
  age_variable <- "biopsy_age_years"
  age_columns <- "biopsy_age_years"
}
# SoupX global contamination fraction per sample (rho.txt, via factor_soupx_rho)
r <- read_csv(soupx_rho, show_col_types = FALSE) %>% select(sample = Sample, global_rho = soupx_rho)
md$level2 <- a$level2[match(md$SCT_snn_res.0.6, a[["SCT_snn_res.0.6"]])]
metrics <- c("nCount_RNA", "nFeature_RNA", "pct_counts_mt", "scDblFinder.score")
qc <- md %>% filter(!is.na(level2), nzchar(level2)) %>% select(level2, all_of(metrics)) %>%
  pivot_longer(-level2, names_to = "metric", values_to = "value") %>%
  group_by(level2, metric) %>% group_modify(~ {
    v <- .x$value[is.finite(.x$value)]
    q <- quantile(v, c(.25, .5, .75), names = FALSE)
    lo <- q[1] - 1.5 * (q[3] - q[1]); hi <- q[3] + 1.5 * (q[3] - q[1])
    tibble(n = length(v), missing = nrow(.x) - length(v), mean = mean(v),
           q1 = q[1], median = q[2], q3 = q[3],
           lower = min(v[v >= lo]), upper = max(v[v <= hi]))
  }) %>% ungroup()
# dpt_pct: share of all nuclei; dpt_pct_pt: share of PT-lineage nuclei (PT, aPT, dPT). RebuttalPT d tests
# dpt_pct against biopsy age, SoupX and eGFR, and dpt_pct_pt against eGFR.
samples <- md %>% group_by(sample) %>% summarize(total_cells = n(),
  dpt_cells = sum(level2 == "dPT", na.rm = TRUE),
  pt_lineage_cells = sum(level2 %in% c("PT", "aPT", "dPT"), na.rm = TRUE), .groups = "drop") %>%
  mutate(dpt_pct = 100 * dpt_cells / total_cells, dpt_pct_pt = 100 * dpt_cells / pt_lineage_cells)
if (!setequal(samples$sample, r$sample)) {
  stop("SoupX rho and Seurat samples differ: ",
       paste(union(setdiff(samples$sample, r$sample), setdiff(r$sample, samples$sample)), collapse = ", "))
}
# Clinical covariates from the final sample metadata: biopsy age is the sequencing year (2021) minus the
# biopsy year, as in biopsy_age.smk; eGFR at biopsy is egfr_at_biopsy_final.
matched <- samples$sample %in% p$sample
message("Samples: ", nrow(samples), "; matched to final metadata: ", sum(matched), "; unmatched: ", sum(!matched))
samples <- samples %>%
  left_join(p %>% select(sample, ck_number_rna, disease, all_of(age_columns), egfr_at_biopsy_final), by = "sample")
samples <- samples %>% left_join(r, by = "sample")
controls <- c("control", "control_AKI")
tests <- list(list(variable = age_variable, subset = "all samples", measure = "dpt_pct"),
              list(variable = age_variable, subset = "disease samples", measure = "dpt_pct"),
              list(variable = "global_rho", subset = "all samples", measure = "dpt_pct"),
              list(variable = "egfr_at_biopsy_final", subset = "all samples", measure = "dpt_pct"),
              list(variable = "egfr_at_biopsy_final", subset = "all samples", measure = "dpt_pct_pt"))
correlations <- bind_rows(lapply(tests, function(x) {
  v <- x$variable
  y <- samples[[x$measure]]
  ok <- is.finite(samples[[v]]) & is.finite(y)
  if (x$subset == "all samples" && x$measure == "dpt_pct") {
    samples[[paste0(v, "_included")]] <<- ok
  } else if (x$subset == "disease samples") {
    ok <- ok & !samples$disease %in% controls
  }
  ct <- cor.test(samples[[v]][ok], y[ok], method = "spearman", exact = FALSE)
  tibble(variable = v, measure = x$measure, subset = x$subset, n = sum(ok), rho = unname(ct$estimate), p_value = ct$p.value,
         excluded_samples = paste(samples$sample[!ok], collapse = ";"))
}))
# Benjamini-Hochberg across the four all-sample tests shown in RebuttalPT d; the disease-only
# biopsy-age test is a sensitivity check outside that family and keeps only its nominal P.
family <- correlations$subset == "all samples"
correlations$p_adj <- NA_real_
correlations$p_adj[family] <- p.adjust(correlations$p_value[family], method = "BH")
correlations$method <- ifelse(family, "Spearman; two-sided; asymptotic p; BH across the 4 all-sample tests",
                              "Spearman; two-sided; asymptotic p; sensitivity test, not adjusted")
# Labelled nuclei (with a level-2 label) are the denominator of Figure 1f; the rest sit in an unannotated cluster
summary <- tibble(n_samples = nrow(samples), total_nuclei = sum(samples$total_cells),
                  labelled_nuclei = sum(!is.na(md$level2) & nzchar(md$level2)),
                  dpt_nuclei = sum(samples$dpt_cells), dpt_pct_of_labelled = 100 * dpt_nuclei / labelled_nuclei)
# Each rule declares the outputs it owns (the exact-age rule only samples and correlations)
if (!is.null(qc_out)) write_csv(qc, qc_out)
if (!is.null(samples_out)) write_csv(samples, samples_out)
if (!is.null(correlations_out)) write_csv(correlations, correlations_out)
if (!is.null(summary_out)) write_csv(summary, summary_out)
print(correlations)
print(summary)
