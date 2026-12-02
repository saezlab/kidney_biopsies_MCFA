# rplot container

Small R plotting image for figure rules that do not need Seurat or ArchR
(`config["containers"]["rplot"]`). Packages are listed in `conda_dependencies.yaml`;
packages that `tests/test_r_imports.R` must load are listed in `config.yaml`.

```bash
make build   # docker build -t charlotteboys/rplot:<tag> .
make test    # load every package in config.yaml
make push    # test, then push to Docker Hub (requires docker login)
```

Snakemake pulls `docker://charlotteboys/rplot:<tag>` through Apptainer, so the
image must be pushed before the workflow is run on another machine.
