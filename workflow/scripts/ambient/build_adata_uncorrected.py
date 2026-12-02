# 26.10.2026 Charlotte Boys

# %% Import libraries
import os
import numpy as np
import anndata as ad
import scanpy as sc
import scipy.sparse as sp


# %% Parse snakemake object
if "snakemake" in locals():
    h5ad_input = snakemake.input["h5ad"]
    matrices = list(snakemake.input["matrices"])
    h5ad_output = snakemake.output["h5ad"]
    sample_key = snakemake.params["sample_key"]
else:
    h5ad_input = "results/MCFA/adata.h5ad"
    matrices = [f"data/RNA/CellRanger/{s}/matrix.mtx.gz" for s in ["K1", "K40"]]
    h5ad_output = "results/ambient/adata_uncorrected.h5ad"
    sample_key = "sample"


def make_unique_r(names):
    # R's make.unique (GENE, GENE.1, ...), as used for the gene names of the SoupX-corrected objects
    seen = {}
    unique = []
    for name in names:
        if name in seen:
            seen[name] += 1
            unique.append(f"{name}.{seen[name]}")
        else:
            seen[name] = 0
            unique.append(name)
    return unique


# The uncorrected counterpart of the object that create_mdata.py pseudobulks: same nuclei (obs,
# with labels and metadata) and genes (var), with X holding the Cell Ranger counts before SoupX
# %% Read the SoupX object's nuclei and genes
reference = ad.read_h5ad(h5ad_input, backed="r")
obs = reference.obs.copy()
var = reference.var.copy()

# %% Collect uncorrected counts per sample, in the reference's nucleus and gene order
blocks = []
order = []
for matrix in matrices:
    sample = os.path.basename(os.path.dirname(matrix))
    nuclei = obs.index[obs[sample_key].astype(str) == sample]
    adata = sc.read_10x_mtx(os.path.dirname(matrix), var_names="gene_symbols", make_unique=False)
    adata.var_names = make_unique_r(adata.var_names)
    adata.obs_names = sample + "_" + adata.obs_names
    missing_nuclei = nuclei.difference(adata.obs_names)
    missing_genes = var.index.difference(adata.var_names)
    if len(missing_nuclei) > 0 or len(missing_genes) > 0:
        raise ValueError(f"{sample}: {len(missing_nuclei)} nuclei and {len(missing_genes)} genes not in its Cell Ranger matrix")
    blocks.append(sp.csr_matrix(adata[nuclei, var.index].X))
    order.append(nuclei)
    print(f"INFO: {sample}: {len(nuclei)} nuclei")

# %% Assemble in the reference's nucleus order
order = np.concatenate([np.asarray(o) for o in order])
if len(order) != len(obs) or set(order) != set(obs.index):
    raise ValueError("Uncorrected nuclei do not match the reference nuclei")
x = sp.vstack(blocks, format="csr")
position = {name: i for i, name in enumerate(order)}
x = x[[position[name] for name in obs.index]]

uncorrected = ad.AnnData(X=x.astype(np.float32), obs=obs, var=var)
uncorrected.write(h5ad_output)
