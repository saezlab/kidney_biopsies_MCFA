# 26.10.2026 Charlotte Boys

# %% Import libraries
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp


# %% Parse snakemake object
if "snakemake" in locals():
    h5ad_input = snakemake.input["h5ad"]
    counts_output = snakemake.output["counts"]
    umis_output = snakemake.output["umis"]
    groupby = snakemake.params["groupby"]
    sample_key = snakemake.params["sample_key"]
else:
    h5ad_input = "results/ambient/adata_uncorrected.h5ad"
    counts_output = "results/ambient/pseudobulk_uncorrected.csv.gz"
    umis_output = "results/ambient/pseudobulk_uncorrected_umis.csv"
    groupby = "level1"
    sample_key = "sample"

# Uncorrected counts summed per sample and cell type (all nuclei of the uncorrected object, i.e.
# the nuclei that create_mdata.py pseudobulks), reading X in row chunks
CHUNK = 20000

# %% Sum counts per sample and cell type
adata = ad.read_h5ad(h5ad_input, backed="r")
obs = adata.obs[[sample_key, groupby]].astype(str)
groups = obs.drop_duplicates().sort_values([sample_key, groupby]).reset_index(drop=True)
index = (obs[sample_key] + "|" + obs[groupby]).map(
    {f"{s}|{c}": i for i, (s, c) in enumerate(zip(groups[sample_key], groups[groupby]))}).to_numpy()
sums = np.zeros((len(groups), adata.n_vars))
for start in range(0, adata.n_obs, CHUNK):
    x = sp.csr_matrix(adata.X[start:start + CHUNK])
    rows = index[start:start + CHUNK]
    indicator = sp.csr_matrix((np.ones(len(rows)), (rows, np.arange(len(rows)))), shape=(len(groups), len(rows)))
    sums += np.asarray((indicator @ x).todense())

# %% Long table of nonzero sums, and total UMIs per group
genes = np.asarray(adata.var_names)
counts = []
for i, (sample, cell_type) in enumerate(zip(groups[sample_key], groups[groupby])):
    nonzero = np.flatnonzero(sums[i])
    counts.append(pd.DataFrame({"sample": sample, "cell_type": cell_type, "gene": genes[nonzero],
                                "counts": sums[i, nonzero]}))
umis = pd.DataFrame({"sample": groups[sample_key], "cell_type": groups[groupby],
                     "n_nuclei": obs.groupby([sample_key, groupby]).size().reindex(
                         pd.MultiIndex.from_frame(groups)).to_numpy(),
                     "umis": sums.sum(axis=1)})

pd.concat(counts).to_csv(counts_output, index=False)
umis.to_csv(umis_output, index=False)
