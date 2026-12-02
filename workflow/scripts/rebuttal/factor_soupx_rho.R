# Spearman correlation between MCFA factor scores and the SoupX ambient RNA
# contamination fraction (rho) estimated for each sample before correction.
# Its soupx_rho_by_sample.csv output feeds RebuttalAmbient, Supplementary Fig 7a and the QC associations.
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  rho_paths <- unlist(snakemake@input[["rho"]])
  csv_path <- snakemake@output[["csv"]]
  samples_path <- snakemake@output[["samples"]]
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  rho_paths <- Sys.glob("data/RNA/SoupX/K*/rho.txt")
  csv_path <- "results/rebuttal/factor_soupx_rho.csv"
  samples_path <- "results/rebuttal/soupx_rho_by_sample.csv"
}

rho <- data.frame(
  Sample = basename(dirname(rho_paths)),
  rho = vapply(rho_paths, function(p) as.numeric(readLines(p, n = 1)), numeric(1))
)

df <- read.csv(factors_obs_path) %>%
  dplyr::select(Sample, dplyr::matches("^Factor[0-9]+$")) %>%
  dplyr::inner_join(rho, by = "Sample") %>%
  tidyr::pivot_longer(dplyr::starts_with("Factor"), names_to = "Factor", values_to = "score")

stats <- df %>%
  dplyr::group_by(Factor) %>%
  dplyr::summarise(
    n = dplyr::n(),
    spearman_rho = suppressWarnings(cor.test(score, rho, method = "spearman")$estimate),
    p_value = suppressWarnings(cor.test(score, rho, method = "spearman")$p.value),
    .groups = "drop"
  ) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
                rho_median = median(rho$rho[rho$Sample %in% df$Sample]),
                rho_min = min(rho$rho[rho$Sample %in% df$Sample]),
                rho_max = max(rho$rho[rho$Sample %in% df$Sample]))
write.csv(stats, csv_path, row.names = FALSE)

write.csv(dplyr::filter(rho, Sample %in% df$Sample) %>% dplyr::rename(soupx_rho = rho),
          samples_path, row.names = FALSE)
