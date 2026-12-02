# Leiden must work through the same path ArchR uses: Seurat::FindClusters(algorithm = 4) -> leiden -> reticulate.
suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
  library(Matrix)
})
cat("Python:", reticulate::py_config()$python, "\n")
stopifnot(reticulate::py_module_available("leidenalg"), reticulate::py_module_available("igraph"))

set.seed(1)
# Two blocks of 100 points in 10 dimensions, far apart: Leiden must find at least two clusters
x <- rbind(matrix(rnorm(1000), 100), matrix(rnorm(1000, mean = 10), 100))
rownames(x) <- paste0("cell", seq_len(nrow(x)))
graphs <- FindNeighbors(x, k.param = 10, verbose = FALSE)
cl <- FindClusters(graphs$snn, algorithm = 4, resolution = 0.5, verbose = FALSE)
tab <- table(cl[[1]])
print(tab)
stopifnot(length(tab) >= 2)
cat("Leiden OK\n")
