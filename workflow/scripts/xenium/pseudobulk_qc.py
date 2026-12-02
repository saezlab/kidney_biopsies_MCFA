# 26.10.2026 Charlotte Boys

# %% Import libraries
import numpy as np
import pandas as pd
import anndata as ad


# %% Parse snakemake object
if "snakemake" in locals():
    h5ad_input = snakemake.input["h5ad"]
    summary_output = snakemake.output["summary"]
    detection_output = snakemake.output["detection"]
    lognorm_output = snakemake.output["lognorm"]
    obs_output = snakemake.output["obs"]
    min_cells = int(snakemake.params["min_cells"])
    min_counts = int(snakemake.params["min_counts"])
    min_cores = int(snakemake.params["min_cores"])
else:
    h5ad_input = "data/xenium/pseudobulk_mcfa_view_unfiltered.h5ad"
    summary_output = "results/xenium/qc_summary.csv"
    detection_output = "results/xenium/gene_detection.csv"
    lognorm_output = "results/xenium/pseudobulk_lognorm.csv"
    obs_output = "results/xenium/pseudobulk_obs.csv"
    min_cells = 10
    min_counts = 1000
    min_cores = 20

# Xenium MCFA-view pseudobulks (raw summed transcripts per cell type and TMA core): keep
# pseudobulks with enough cells and transcripts, keep views with enough cores, and normalise to
# log1p(counts per 10,000 panel transcripts)

# %% Filter pseudobulks and views
adata = ad.read_h5ad(h5ad_input)
obs = adata.obs.copy()
obs["kept"] = (obs["psbulk_cells"] >= min_cells) & (obs["psbulk_counts"] >= min_counts)
cores_kept = obs[obs["kept"]].groupby("cell_type", observed=True).size()
views = cores_kept[cores_kept >= min_cores].index
obs["kept"] &= obs["cell_type"].isin(views)

summary = obs.groupby("cell_type", observed=True).agg(
    n_cores=("sample_id", "size"),
    n_kept=("kept", "sum"),
    median_cells=("psbulk_cells", "median"),
    median_counts=("psbulk_counts", "median"),
)
summary["median_counts_kept"] = obs[obs["kept"]].groupby("cell_type", observed=True)["psbulk_counts"].median()
summary["view_kept"] = summary.index.isin(views)
summary.rename_axis("view").reset_index().to_csv(summary_output, index=False)
print(summary)

# %% Detection rate per view and gene (share of kept cores with >= 1 transcript)
kept = adata[obs["kept"].to_numpy()]
counts = pd.DataFrame(np.asarray(kept.X), index=kept.obs_names, columns=kept.var_names)
detection = (counts > 0).groupby(kept.obs["cell_type"].astype(str).to_numpy()).mean()
detection.rename_axis("view").reset_index().melt(id_vars="view", var_name="gene", value_name="detection") \
    .to_csv(detection_output, index=False)

# %% log1p(CP10k)
lognorm = np.log1p(counts.div(counts.sum(axis=1), axis=0) * 10000)
lognorm.rename_axis("pseudobulk").reset_index().to_csv(lognorm_output, index=False)
kept.obs.rename_axis("pseudobulk").reset_index().to_csv(obs_output, index=False)
