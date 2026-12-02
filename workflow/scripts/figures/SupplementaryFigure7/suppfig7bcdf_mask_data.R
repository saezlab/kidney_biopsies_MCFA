# Source data for Supplementary Fig 7b-d, f: strict ambient feature mask (expected ambient share of the pseudobulk
# counts >= 0.25, markers of the view's own cell type exempt) on SoupX-corrected counts (ambient.smk); Factor 1 of
# each model matched and sign-aligned to the paper model. One CSV per panel:
#   b: per view, genes (HVGs) kept and removed, with the removed genes of largest |Factor 1 loading|
#   c: per sample, Factor 1 score of the unmasked (SoupX) and masked (SoupX + mask) models, Pearson r
#   d: per sample, masked Factor 1 score and eGFR, Pearson r and P
#   f: per view and gene, Factor 1 loading in the unmasked and masked models (masked: NA if removed), with the
#      per-view loading r over the genes in both and the labelled removed genes
# Also writes the mask summary table.
if (exists("snakemake")) {
  mask_csv <- snakemake@input[["mask"]]
  checks <- unlist(snakemake@input[["checks"]])
  factors_obs <- unlist(snakemake@input[["factors_obs"]])
  loadings <- unlist(snakemake@input[["loadings"]])
  models <- unlist(snakemake@params[["models"]])
  views <- unlist(snakemake@params[["views"]])
  scatter_views <- unlist(snakemake@params[["scatter_views"]])
  n_label <- snakemake@params[["n_label"]]
  n_label_scatter <- snakemake@params[["n_label_scatter"]]
  out <- snakemake@output
} else {
  models <- c("soupx~unmasked", "soupx~masked")
  mask_csv <- "results/ambient/mask.csv"
  checks <- sprintf("results/ambient/compare/factor1_check~%s.csv", models)
  factors_obs <- sprintf("results/ambient/mcfa/factors_obs~%s.csv", models)
  loadings <- sprintf("results/ambient/mcfa/loadings~%s.csv", models)
  views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "IC", "Stromal", "EC", "Immune", "POD")
  scatter_views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
  n_label <- 3
  n_label_scatter <- 2
  d <- "results/figures/SupplementaryFigure7/"
  out <- list(b_csv = paste0(d, "SuppFig7b_mask_genes.csv"), c_csv = paste0(d, "SuppFig7c_masked_score.csv"),
              d_csv = paste0(d, "SuppFig7d_masked_egfr.csv"), f_csv = paste0(d, "SuppFig7f_masked_loadings.csv"),
              summary = "results/ambient/compare/mask_summary.csv")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

# Factor 1 of each model, matched and oriented to the paper model
check <- lapply(checks, read_csv, show_col_types = FALSE)
orientation <- vapply(check, function(ck) ifelse(ck$sign_flipped, -1, 1), numeric(1))
scores <- bind_rows(lapply(seq_along(models), function(i) {
  read_csv(factors_obs[i], show_col_types = FALSE) %>%
    transmute(Sample, model = models[i], score = .data[[check[[i]]$new_factor]] * orientation[i], egfr = egfr_at_biopsy_final)
}))
factor1 <- bind_rows(lapply(seq_along(models), function(i) {
  read_csv(loadings[i], show_col_types = FALSE) %>%
    filter(Factor == check[[i]]$new_factor, view %in% views) %>%
    transmute(model = models[i], view, gene = variable, loading = Loading * orientation[i])
}))
mask <- read_csv(mask_csv, show_col_types = FALSE) %>% filter(view %in% views) %>% select(view, gene, masked)

unmasked <- factor1 %>% filter(model == models[1]) %>% select(view, gene, unmasked = loading) %>%
  left_join(mask, by = c("view", "gene"))
masked <- factor1 %>% filter(model == models[2]) %>% select(view, gene, masked_loading = loading)

# b
removed_top <- unmasked %>% filter(masked) %>% group_by(view) %>%
  slice_max(abs(unmasked), n = n_label, with_ties = FALSE) %>%
  summarise(genes = paste(gene, collapse = ", "), .groups = "drop")
per_view <- unmasked %>% group_by(view) %>%
  summarise(n_genes = n(), n_kept = sum(!masked), n_removed = sum(masked), pct_removed = 100 * mean(masked),
            .groups = "drop") %>%
  left_join(removed_top %>% rename(top_removed_genes = genes), by = "view") %>%
  arrange(match(view, views))
write_csv(per_view, out$b_csv, na = "")

# c, d
score_wide <- scores %>% select(Sample, model, score, egfr) %>%
  pivot_wider(names_from = model, values_from = score) %>%
  rename(unmasked = all_of(models[1]), masked = all_of(models[2]))
ct_g <- cor.test(score_wide$unmasked, score_wide$masked)
write_csv(score_wide %>% transmute(Sample, score_soupx = unmasked, score_soupx_masked = masked,
                                   pearson_r = unname(ct_g$estimate)), out$c_csv)
egfr <- score_wide %>% filter(is.finite(egfr))
ct_h <- cor.test(egfr$masked, egfr$egfr)
n_egfr <- nrow(egfr)  # outside transmute(): egfr is also a column name
write_csv(egfr %>% transmute(Sample, score_soupx_masked = masked, egfr, n = n_egfr,
                             pearson_r = unname(ct_h$estimate), p_value = ct_h$p.value), out$d_csv)

# f
shared <- unmasked %>% inner_join(masked, by = c("view", "gene"))
loading_r <- shared %>% group_by(view) %>% summarise(r = cor(unmasked, masked_loading), n_shared = n(), .groups = "drop")
labelled <- unmasked %>% filter(masked, view %in% scatter_views) %>% group_by(view) %>%
  slice_max(abs(unmasked), n = n_label_scatter, with_ties = FALSE) %>% ungroup() %>% mutate(labelled = TRUE) %>%
  select(view, gene, labelled)
write_csv(unmasked %>% filter(view %in% scatter_views) %>%
            left_join(masked, by = c("view", "gene")) %>%
            left_join(labelled, by = c("view", "gene")) %>%
            left_join(loading_r, by = "view") %>%
            transmute(view, gene, removed = masked, loading_soupx = unmasked, loading_soupx_masked = masked_loading,
                      labelled = coalesce(labelled, FALSE), view_loading_r = r, view_n_shared = n_shared),
          out$f_csv)

summary <- unmasked %>% group_by(view) %>%
  summarise(n_genes = n(), n_removed = sum(masked), pct_removed = 100 * mean(masked), .groups = "drop") %>%
  left_join(loading_r, by = "view") %>%
  left_join(removed_top, by = "view") %>%
  bind_rows(tibble(view = c("score r vs SoupX", "eGFR r (masked)", "eGFR P (masked)"),
                   r = c(unname(ct_g$estimate), unname(ct_h$estimate), ct_h$p.value)))
write_csv(summary, out$summary)
