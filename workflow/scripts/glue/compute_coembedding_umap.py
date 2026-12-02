if "snakemake" in locals():
    coembedding_path = snakemake.input["csv"]
    coords_path = snakemake.output["coords"]
else:
    coembedding_path = "results/glue/no_control_AKI_no_pt_C5/coembedding.csv"
    coords_path = "results/glue/no_control_AKI_no_pt_C5/coembedding_umap.csv"

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def parse_modality(index):
    modalities = []
    cell_ids = []
    for value in index.astype(str):
        if value.startswith("rna_"):
            modalities.append("RNA")
            cell_ids.append(value.removeprefix("rna_"))
        elif value.startswith("atac_"):
            modalities.append("ATAC")
            cell_ids.append(value.removeprefix("atac_"))
        else:
            raise ValueError(
                "Coembedding row names must start with 'rna_' or 'atac_', "
                f"but found: {value}"
            )
    return modalities, cell_ids


def main():
    coembedding = pd.read_csv(coembedding_path, index_col=0)
    if coembedding.empty:
        raise ValueError("Coembedding table is empty.")
    if coembedding.index.has_duplicates:
        raise ValueError("Coembedding table contains duplicated row names.")

    modalities, cell_ids = parse_modality(coembedding.index)
    adata = ad.AnnData(
        X=coembedding.to_numpy(dtype=np.float32),
        obs=pd.DataFrame(
            {"modality": modalities, "cellid": cell_ids},
            index=coembedding.index,
        ),
    )

    sc.pp.neighbors(adata, n_neighbors=15, use_rep="X", random_state=0)
    sc.tl.umap(adata, min_dist=0.5, random_state=0)

    coords = pd.DataFrame(
        {
            "cellid": adata.obs["cellid"].to_numpy(),
            "modality": adata.obs["modality"].to_numpy(),
            "UMAP1": adata.obsm["X_umap"][:, 0],
            "UMAP2": adata.obsm["X_umap"][:, 1],
        },
        index=adata.obs_names,
    )

    if "snakemake" not in locals():
        Path(coords_path).parent.mkdir(parents=True, exist_ok=True)
    coords.to_csv(coords_path, index_label="coembedding_id")
    print(f"Wrote v2 GLUE UMAP coordinates to {coords_path}")


if __name__ == "__main__":
    main()
