# Donor x state pseudobulks of PT and aPT snRNA-seq counts (level2 annotation).
# Counts are the SoupX-corrected values in X and are not integers, so sums are kept as floats.
# Donors are kept if they have at least min_cells nuclei in both states; gene filtering is left to edgeR.
# Samples of the excluded diseases are dropped first.
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sps

if "snakemake" in locals():
    h5ad_path = snakemake.input["h5ad"]
    metadata_path = snakemake.input["metadata"]
    counts_path = snakemake.output["counts"]
    samples_path = snakemake.output["samples"]
    states = dict(snakemake.params["states"])
    min_cells = int(snakemake.params["min_cells"])
    exclude_diseases = list(snakemake.params["exclude_diseases"])
else:
    h5ad_path = "results/seurat/subset_high_quality/adata_20260717.h5ad"
    metadata_path = "results/metadata/sample_metadata_public.csv"
    counts_path = "results/seurat/subset_high_quality/PT_aPT_pseudobulk/counts.csv.gz"
    samples_path = "results/seurat/subset_high_quality/PT_aPT_pseudobulk/samples.csv"
    states = {"PT": "PT", "aPT": "aPT"}
    min_cells = 20
    exclude_diseases = ["control_AKI"]

adata = ad.read_h5ad(h5ad_path, backed="r")
obs = adata.obs.copy()
for col in ["level2", "sample"]:
    obs[col] = obs[col].astype(str)
var_names = adata.var_names.to_numpy()

# Disease per sample; every sample must have one
disease = pd.read_csv(metadata_path, usecols=["sample", "disease"]).dropna().set_index("sample")["disease"]
assert disease.index.is_unique, "duplicated samples in the metadata"
missing = sorted(set(obs["sample"]) - set(disease.index))
assert not missing, f"samples without a disease in {metadata_path}: {missing}"
excluded = obs["sample"].map(disease).isin(exclude_diseases).to_numpy()
print(f"Excluding {excluded.sum()} nuclei of {sorted(obs.loc[excluded, 'sample'].unique())} ({exclude_diseases})")

# PT and aPT nuclei only, without the excluded samples
rows = np.flatnonzero(obs["level2"].isin(list(states)).to_numpy() & ~excluded)
counts = sps.csr_matrix(adata.X[rows])
obs = obs.iloc[rows].copy()
obs["state"] = obs["level2"].map(states)
print(obs.groupby("state").size())

# Donors with enough nuclei in both states
n_tab = obs.groupby(["sample", "state"]).size().unstack(fill_value=0)
donors = sorted(n_tab.index[(n_tab[list(states.values())] >= min_cells).all(axis=1)], key=lambda s: int(s.lstrip("K")))
print(f"{len(donors)} donors with >= {min_cells} nuclei in both states")
cells = obs.loc[obs["sample"].isin(donors)].copy()
cells["pseudobulk"] = cells["sample"] + "|" + cells["state"]

# Sum counts per pseudobulk
levels = sorted(cells["pseudobulk"].unique())
codes = pd.Categorical(obs["sample"] + "|" + obs["state"], categories=levels).codes
in_pb = codes >= 0
indicator = sps.csr_matrix(
    (np.ones(in_pb.sum()), (codes[in_pb], np.flatnonzero(in_pb))), shape=(len(levels), obs.shape[0])
)
mat = pd.DataFrame(np.asarray((indicator @ counts).todense()).T.round(3), index=var_names, columns=levels)
mat.index.name = "gene"
mat.to_csv(counts_path)

# Per-pseudobulk nuclei counts and mean QC
samples = cells.groupby("pseudobulk").agg(
    n_cells=("pseudobulk", "size"),
    mean_nCount_RNA=("nCount_RNA", "mean"),
    mean_nFeature_RNA=("nFeature_RNA", "mean"),
    mean_pct_counts_mt=("pct_counts_mt", "mean"),
    mean_scDblFinder_score=("scDblFinder.score", "mean"),
).reindex(levels)
samples["donor"] = [s.split("|")[0] for s in samples.index]
samples["state"] = [s.split("|")[1] for s in samples.index]
assert samples.shape[0] == 2 * len(donors)
samples.to_csv(samples_path)
print(samples.groupby("state")["n_cells"].sum())
