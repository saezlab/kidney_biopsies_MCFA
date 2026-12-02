# Source data for Extended Data Fig 1a: number of samples per combination of modalities (snRNA-seq,
# snATAC-seq, Xenium), ordered by size.
library(dplyr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/ExtendedDataFigure1/EDFig1a_modalities_upset.csv"
}

df <- read.csv(metadata_path)
blank <- df$sample[is.na(df$rna) | is.na(df$atac) | is.na(df$xenium)]
if (length(blank) > 0) {
  message("Blank modality flag treated as FALSE: ", paste(blank, collapse = ", "))
}
df <- df %>%
  dplyr::mutate(across(c(rna, atac, xenium), ~ dplyr::coalesce(.x, FALSE))) %>%
  dplyr::filter(rna | atac | xenium)

# Number of samples per combination of modalities (columns), ordered by size
membership <- cbind(RNA = df$rna, ATAC = df$atac, Xenium = df$xenium)
combos <- as.data.frame(membership) %>%
  dplyr::count(RNA, ATAC, Xenium) %>%
  dplyr::arrange(dplyr::desc(n)) %>%
  dplyr::mutate(combo = dplyr::row_number())
message("Samples: ", sum(combos$n))
print(combos)
readr::write_csv(dplyr::select(combos, combo, RNA, ATAC, Xenium, n_samples = n), csv_path)
