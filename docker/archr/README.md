# archr container

`charlotteboys/archr_1.0.3-base-r4.1:0.0.3` is the 0.0.1 ArchR image (`config["containers"]["archr"]`) plus a
Python 3.10 conda env with `leidenalg`, set as `RETICULATE_PYTHON`. ArchR clusters through
`Seurat::FindClusters`, and `algorithm = 4` (Leiden) needs `leidenalg` through reticulate. In 0.0.1 it fails:
its Python 3.12 has no `leidenalg`, and reticulate 1.22 cannot configure Python 3.12.

```bash
make build   # docker build -t charlotteboys/archr_1.0.3-base-r4.1:<tag> .
make test    # Leiden through Seurat::FindClusters(algorithm = 4)
make push    # test, then push to Docker Hub (requires docker login)
```

Snakemake pulls `docker://charlotteboys/archr_1.0.3-base-r4.1:<tag>` through Apptainer, so the image must be
pushed before the workflow uses it.

The tag `0.0.2` on Docker Hub is an older, unrelated image; this build was first tagged 0.0.2 locally and is
published as 0.0.3 to leave that image untouched.
