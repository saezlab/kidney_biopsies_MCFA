# 26.10.2026 Charlotte Boys

# %% Import libraries
import numpy as np
import pandas as pd
import anndata as ad
import muon as mu
import scanpy as sc
import scipy.sparse as sp


# %% Parse snakemake object
if "snakemake" in locals():
    uncorrected_input = snakemake.input["h5ad"]
    soupx_input = snakemake.input["soupx_h5ad"]
    h5mu_input = snakemake.input["h5mu"]
    h5mu_output = snakemake.output["h5mu"]
    csv_output = snakemake.output["csv"]
    sample_key = snakemake.params["sample_key"]
    groupby = snakemake.params["groupby"]
else:
    uncorrected_input = "results/ambient/adata_uncorrected.h5ad"
    soupx_input = "results/MCFA/adata.h5ad"
    h5mu_input = "results/MCFA/adata.h5mu"
    h5mu_output = "results/ambient/adata_uncorrected.h5mu"
    csv_output = "results/ambient/adata_uncorrected_kept_counts.csv"
    sample_key = "sample"
    groupby = "level1"

# MCFA views built from the uncorrected counts with the structure of the reference (SoupX) MuData:
# per view, the same samples and the same genes kept by filter_by_expr, then normalize_total(1e4)
# and log1p as in preprocess_data() (helper_functions.py), and the reference's highly_variable
# flags (not reselected). Applying the same steps to the SoupX counts must reproduce the reference.
TARGET_SUM = 10000
CHUNK = 20000


def group_sums(path):
    # Summed counts per (cell type, sample) over all nuclei, reading X in row chunks
    adata = ad.read_h5ad(path, backed="r")
    labels = adata.obs[groupby].astype(str) + "|" + adata.obs[sample_key].astype(str)
    groups = sorted(labels.unique())
    index = labels.map({g: i for i, g in enumerate(groups)}).to_numpy()
    sums = np.zeros((len(groups), adata.n_vars))
    for start in range(0, adata.n_obs, CHUNK):
        x = sp.csr_matrix(adata.X[start:start + CHUNK])
        rows = index[start:start + CHUNK]
        indicator = sp.csr_matrix((np.ones(len(rows)), (rows, np.arange(len(rows)))), shape=(len(groups), len(rows)))
        sums += np.asarray((indicator @ x).todense())
    return pd.DataFrame(sums, index=groups, columns=adata.var_names)


def view_profiles(sums, view, reference_view):
    # Pseudobulk of one view: reference samples and genes, then normalize_total and log1p
    genes = reference_view.var_names.str.replace(f"^{view}:", "", regex=True)
    counts = sums.loc[[f"{view}|{s}" for s in reference_view.obs_names], genes].to_numpy()
    adata = ad.AnnData(X=counts.astype(np.float32), obs=reference_view.obs.copy(), var=reference_view.var.copy())
    kept_share = counts.sum(axis=1) / sums.loc[[f"{view}|{s}" for s in reference_view.obs_names]].to_numpy().sum(axis=1)
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)
    return adata, kept_share


# %% Reference views
mdata = mu.read_h5mu(h5mu_input)

# %% Pseudobulk sums per cell type and sample
soupx_sums = group_sums(soupx_input)
uncorrected_sums = group_sums(uncorrected_input)

# %% Rebuild every view; check the SoupX rebuild against the reference
shares = []
for view in list(mdata.mod.keys()):
    reference_view = mdata.mod[view]
    rebuilt, soupx_share = view_profiles(soupx_sums, view, reference_view)
    if not np.allclose(rebuilt.X, reference_view.X, atol=1e-4):
        raise ValueError(f"SoupX rebuild of view {view} does not match the reference MuData")
    uncorrected, uncorrected_share = view_profiles(uncorrected_sums, view, reference_view)
    mdata.mod[view] = uncorrected
    shares.append(pd.DataFrame({"view": view, "sample": reference_view.obs_names,
                                "kept_share_soupx": soupx_share, "kept_share_uncorrected": uncorrected_share}))
    print(f"INFO: {view}: SoupX rebuild matches; median kept-gene count share "
          f"SoupX {np.median(soupx_share):.3f}, uncorrected {np.median(uncorrected_share):.3f}")

# The pseudobulk statistics belong to the SoupX counts
mdata.uns.pop("psbulk_stats", None)
mdata.update()
mdata.write(h5mu_output)
pd.concat(shares).to_csv(csv_output, index=False)
