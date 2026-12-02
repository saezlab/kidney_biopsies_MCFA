# Mean SoupX soup profile over the MCFA samples. Each per-sample profile gives the estimated fraction of
# ambient counts from each gene ("est").
library(magrittr)

if (exists("snakemake")) {
  factors_obs_path <- snakemake@input[["csv"]]
  soup_profile_dir <- snakemake@input[["soup_profile_dir"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  factors_obs_path <- "results/MCFA/factors_obs~hvg~5.csv"
  soup_profile_dir <- "data/RNA/soupProfile"
  csv_path <- "results/rebuttal/other_factors/soup_profile.csv"
}

samples <- read.csv(factors_obs_path) %>% dplyr::select(Sample)

profiles <- lapply(seq_len(nrow(samples)), function(i) {
  read.delim(file.path(soup_profile_dir, paste0(samples$Sample[i], ".tsv")), row.names = 1) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::transmute(Sample = samples$Sample[i], gene, est)
}) %>% dplyr::bind_rows()

profiles %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(soup_mean = mean(est), soup_median = median(est), n_samples_detected = sum(est > 0),
                   .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(soup_mean)) %>%
  write.csv(csv_path, row.names = FALSE)
