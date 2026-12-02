config <- yaml::read_yaml("config.yaml")
for (pkg in config$test_imports_r) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop(paste("Failed to load package:", pkg))
    }
}
cat("Loaded", length(config$test_imports_r), "packages\n")
