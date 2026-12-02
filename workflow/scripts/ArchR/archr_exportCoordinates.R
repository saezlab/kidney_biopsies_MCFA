library(ArchR)
library(magrittr)

if (exists("snakemake")) {
  project_path <- snakemake@input$project_path
  coordinates_csv <- snakemake@output$csv
  snakemake@source("load_project.R")
} else {
  project_path <- "data/ATAC/proj_peaks2_clean"
  coordinates_csv <- "results/ATAC/archr/coordinates.csv"
  source("workflow/scripts/ArchR/load_project.R")
}

addArchRGenome("hg38")
proj <- load_project(project_path)

# Write embedding coordinates to csv
getCoordinates <- function(embedding) {
  embedding$df %>% setNames(c("X", "Y")) %>% tibble::rownames_to_column("cell")
}

coordinates <- lapply(proj@embeddings, getCoordinates) %>%
  setNames(names(proj@embeddings)) %>%
  dplyr::bind_rows(.id = "embedding")

write.csv(coordinates, coordinates_csv)
