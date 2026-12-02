# Source data for Fig 1d: number of patients per disease (and all diseases) that reached
# (yes), did not reach (no) or could not be evaluated for (NA) each endpoint.
library(dplyr)
library(tidyr)

if (exists("snakemake")) {
  metadata_path <- snakemake@input[["metadata"]]
  csv_path <- snakemake@output[["csv"]]
} else {
  metadata_path <- "results/metadata/sample_metadata_public.csv"
  csv_path <- "results/figures/Figure1/Fig1d_endpoints.csv"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")
endpoints <- c(endpoint_krt = "Dialysis/\ntransplant",
               endpoint_crea_doubling = "Creatinine\ndoubling",
               endpoint_egfr40_decline = "eGFR\n40% drop",
               proteinuria_increase = "Proteinuria\nincrease",
               endpoint_composite = "Any\nendpoint")

# All kidney-disease patients with RNA, ATAC and/or Xenium data, as in Fig 1b (Utrecht K cohort
# and Leiden). Every column of a row has the same denominator (the patients of that disease);
# patients for whom an endpoint is blank or "not evaluable" are counted as NA.
df <- read.csv(metadata_path) %>%
  dplyr::filter(coalesce(rna, FALSE) | coalesce(atac, FALSE) | coalesce(xenium, FALSE),
                disease %in% disease_levels) %>%
  dplyr::mutate(proteinuria_increase = ifelse(is.na(proteinuria_over_time_clinical), NA,
                                              ifelse(proteinuria_over_time_clinical == "increased", "yes", "no"))) %>%
  dplyr::select(sample, disease, all_of(names(endpoints))) %>%
  tidyr::pivot_longer(-c(sample, disease), names_to = "endpoint", values_to = "reached") %>%
  dplyr::mutate(status = factor(ifelse(reached %in% c("yes", "no"), reached, "NA"),
                                levels = c("yes", "no", "NA")))

count_cells <- function(x) {
  x %>%
    dplyr::count(disease, endpoint, status, .drop = FALSE) %>%
    tidyr::complete(disease, endpoint, status, fill = list(n = 0))
}
cells <- dplyr::bind_rows(count_cells(df), count_cells(dplyr::mutate(df, disease = "All"))) %>%
  dplyr::mutate(n = as.integer(n))
patients <- df %>% dplyr::filter(endpoint == "endpoint_krt") %>% dplyr::count(disease) %>%
  dplyr::bind_rows(tibble::tibble(disease = "All", n = dplyr::n_distinct(df$sample)))
print(tidyr::pivot_wider(cells, names_from = status, values_from = n) %>%
        dplyr::arrange(endpoint, disease), n = Inf)

endpoint_labels <- gsub("\n", " ", endpoints)
out <- cells %>%
  dplyr::left_join(dplyr::rename(patients, n_patients = n), by = "disease") %>%
  dplyr::mutate(endpoint_label = unname(endpoint_labels[endpoint]),
                disease = factor(disease, levels = c(disease_levels, "All")),
                endpoint = factor(endpoint, levels = names(endpoints))) %>%
  dplyr::arrange(disease, endpoint, status) %>%
  dplyr::select(disease, n_patients, endpoint, endpoint_label, status, n)
readr::write_csv(out, csv_path, na = "")
