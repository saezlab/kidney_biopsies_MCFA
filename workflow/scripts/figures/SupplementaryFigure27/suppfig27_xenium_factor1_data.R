# Source data for Supplementary Fig 27a-c: Factor 1 projected on Xenium nuclear pseudobulks (TMA cores; no droplet
# ambient RNA; xenium.smk):
#   a: per sample, the overall Xenium Factor 1 score and the snRNA-seq Factor 1 score of the same biopsy (Spearman)
#   b: per core, the overall Xenium Factor 1 score and eGFR at biopsy, controls marked (Spearman)
#   c: Spearman r between the Factor 1 scores projected per cell type (own view's loadings) for the cell types of
#      Figure 3a (lower triangle as drawn), and the per-core scores they are computed from
if (exists("snakemake")) {
  xenium_scores_csv <- snakemake@input[["scores"]]
  snrna_factors_obs_csv <- snakemake@input[["factors_obs"]]
  heat_views <- unlist(snakemake@params[["heat_views"]])
  out <- snakemake@output
} else {
  xenium_scores_csv <- "results/xenium/factor1_scores_nuclear.csv"
  snrna_factors_obs_csv <- "results/MCFA/factors_obs~hvg~5.csv"
  heat_views <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
  d <- "results/figures/SupplementaryFigure27/"
  out <- list(a_csv = paste0(d, "SuppFig27a_xenium_snrna.csv"), b_csv = paste0(d, "SuppFig27b_xenium_egfr.csv"),
              c_csv = paste0(d, "SuppFig27c_xenium_view_r.csv"), c_scores_csv = paste0(d, "SuppFig27c_xenium_view_scores.csv"))
}
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
spearman <- function(x, y) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  c(n = sum(is.finite(x) & is.finite(y)), rho = unname(ct$estimate), p_value = ct$p.value)
}

xenium <- read_csv(xenium_scores_csv, show_col_types = FALSE)
snrna <- read_csv(snrna_factors_obs_csv, show_col_types = FALSE) %>% select(sample_id = Sample, snrna = Factor1)
g_df <- xenium %>% inner_join(snrna, by = "sample_id")
st <- spearman(g_df$snrna, g_df$overall)
write_csv(g_df %>% transmute(sample_id, snrna_factor1 = snrna, xenium_factor1 = overall,
                             n = st[["n"]], spearman_rho = st[["rho"]], p_value = st[["p_value"]]), out$a_csv)

h_df <- xenium %>% filter(is.finite(eGFR_at_biopsy)) %>% mutate(group = ifelse(condition == "CTRL", "Control", "Disease"))
st <- spearman(h_df$overall, h_df$eGFR_at_biopsy)
write_csv(h_df %>% transmute(sample_id, xenium_factor1 = overall, eGFR_at_biopsy, group,
                             n = st[["n"]], spearman_rho = st[["rho"]], p_value = st[["p_value"]]), out$b_csv)

x_r <- cor(as.matrix(xenium[, heat_views]), method = "spearman", use = "pairwise.complete.obs")
i_df <- as.data.frame(as.table(x_r)) %>% rename(a = Var1, b = Var2, r = Freq) %>%
  mutate(ia = match(a, heat_views), ib = match(b, heat_views)) %>% filter(ia > ib)
write_csv(i_df %>% transmute(view_row = as.character(a), view_column = as.character(b), spearman_r = r), out$c_csv)
write_csv(xenium %>% select(sample_id, all_of(heat_views)), out$c_scores_csv)
