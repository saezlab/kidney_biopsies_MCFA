# Copy of the MCFA single-cell input without the nuclei of the given level-2 states (sensitivity analyses,
# e.g. dropping aPT2, label dPT, from the PT view). Fails if a label is not present.
import scanpy as sc

if "snakemake" in locals():
    h5ad_in = snakemake.input["h5ad"]
    h5ad_out = snakemake.output["h5ad"]
    drop_level2 = snakemake.params["drop_level2"]
else:
    h5ad_in = "results/seurat/subset_high_quality/adata_20260717.h5ad"
    h5ad_out = "results/MCFA/input~noaPT2.h5ad"
    drop_level2 = ["dPT"]

adata = sc.read_h5ad(h5ad_in)
level2 = adata.obs["level2"].astype(str)
missing = set(drop_level2) - set(level2)
if missing:
    raise ValueError(f"Labels not in obs['level2']: {sorted(missing)}")
drop = level2.isin(drop_level2).to_numpy()
print(f"Dropping {int(drop.sum())} of {adata.n_obs} nuclei with level2 in {drop_level2}; per level1:",
      adata.obs.loc[drop, "level1"].astype(str).value_counts().to_dict())
adata[~drop].copy().write_h5ad(h5ad_out)
