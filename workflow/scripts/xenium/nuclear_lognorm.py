# 27.10.2026 Charlotte Boys

# %% Import libraries
import numpy as np
import pandas as pd
import anndata as ad


# %% Parse snakemake object
if "snakemake" in locals():
    h5ad_input = snakemake.input["h5ad"]
    obs_input = snakemake.input["obs"]
    lognorm_output = snakemake.output["lognorm"]
else:
    h5ad_input = "data/xenium/pseudobulk_nuclear_mcfa_view_unfiltered.h5ad"
    obs_input = "results/xenium/pseudobulk_obs.csv"
    lognorm_output = "results/xenium/pseudobulk_nuclear_lognorm.csv"

# Xenium MCFA-view pseudobulks from nuclear transcripts only (overlaps_nucleus == 1; same cells as the
# whole-cell pseudobulks): the pseudobulks that pass the whole-cell QC, normalised to log1p(counts per
# 10,000 nuclear panel transcripts)

# %% Same pseudobulks as the whole-cell QC
adata = ad.read_h5ad(h5ad_input)
kept = pd.read_csv(obs_input)["pseudobulk"]
adata = adata[kept.to_numpy()]
counts = pd.DataFrame(np.asarray(adata.X), index=adata.obs_names, columns=adata.var_names)

# %% log1p(CP10k)
lognorm = np.log1p(counts.div(counts.sum(axis=1), axis=0) * 10000)
lognorm.rename_axis("pseudobulk").reset_index().to_csv(lognorm_output, index=False)
print(f"INFO: {lognorm.shape[0]} pseudobulks x {lognorm.shape[1]} genes")
