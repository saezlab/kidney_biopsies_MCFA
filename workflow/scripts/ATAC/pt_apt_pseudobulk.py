# Donor x state pseudobulks of PT (pt_C3) and aPT (pt_C6) snATAC-seq peak counts.
# A peak is tested if it is detected in at least min_detection of all PT and aPT nuclei;
# donors are kept if they have at least min_cells nuclei in both states. Samples of the excluded diseases are
# dropped first, so they count neither for peak detection nor as donors.
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sps

if "snakemake" in locals():
    h5ad_path = snakemake.input["h5ad"]
    metadata_path = snakemake.input["metadata"]
    counts_path = snakemake.output["counts"]
    samples_path = snakemake.output["samples"]
    detection_path = snakemake.output["detection"]
    states = dict(snakemake.params["states"])
    min_cells = int(snakemake.params["min_cells"])
    min_detection = float(snakemake.params["min_detection"])
    exclude_diseases = list(snakemake.params["exclude_diseases"])
else:
    h5ad_path = "data/ATAC/peak_mat2.h5ad"
    metadata_path = "results/metadata/sample_metadata_public.csv"
    counts_path = "results/ATAC/PT_aPT_pseudobulk/counts.csv.gz"
    samples_path = "results/ATAC/PT_aPT_pseudobulk/samples.csv"
    detection_path = "results/ATAC/PT_aPT_pseudobulk/peak_detection.csv.gz"
    states = {"pt_C3": "PT", "pt_C6": "aPT"}
    min_cells = 20
    min_detection = 0.01
    exclude_diseases = ["control_AKI"]

obs = ad.read_h5ad(h5ad_path, backed="r").obs.copy()
for col in ["cluster", "sample"]:
    obs[col] = obs[col].astype(str)

with h5py.File(h5ad_path, "r") as f:
    grp = f["layers/counts"]
    assert grp.attrs["encoding-type"] == "csr_matrix"
    counts = sps.csr_matrix((grp["data"][:], grp["indices"][:], grp["indptr"][:]), shape=tuple(grp.attrs["shape"]))
    var_names = f["var"][f["var"].attrs["_index"]][:].astype(str)
assert counts.shape == (obs.shape[0], var_names.size)

# Disease per sample; every sample must have one
disease = pd.read_csv(metadata_path, usecols=["sample", "disease"]).dropna().set_index("sample")["disease"]
assert disease.index.is_unique, "duplicated samples in the metadata"
missing = sorted(set(obs["sample"]) - set(disease.index))
assert not missing, f"samples without a disease in {metadata_path}: {missing}"
excluded = obs["sample"].map(disease).isin(exclude_diseases).to_numpy()
print(f"Excluding {excluded.sum()} nuclei of {sorted(obs.loc[excluded, 'sample'].unique())} ({exclude_diseases})")

# PT and aPT nuclei only, without the excluded samples
pt = obs["cluster"].isin(list(states)).to_numpy() & ~excluded
obs = obs.loc[pt].copy()
obs["state"] = obs["cluster"].map(states)
counts = counts[pt].tocsr()
counts.data = counts.data.astype(np.float64)
detected = counts.copy()
detected.data = np.ones_like(detected.data)
print(obs.groupby("state").size())

# Per-peak detection in each state and overall
detection = pd.DataFrame({"peak": var_names})
for state in states.values():
    in_state = (obs["state"] == state).to_numpy()
    detection[f"det_{state}"] = np.asarray(detected[in_state].sum(axis=0)).ravel() / in_state.sum()
detection["det_all"] = np.asarray(detected.sum(axis=0)).ravel() / obs.shape[0]
detection["tested"] = detection["det_all"] >= min_detection
detection.to_csv(detection_path, index=False)
tested = detection["tested"].to_numpy()
print(f"{tested.sum()} of {tested.size} peaks detected in >= {min_detection:.0%} of PT/aPT nuclei")

# Donors with enough nuclei in both states
n_tab = obs.groupby(["sample", "state"]).size().unstack(fill_value=0)
donors = sorted(n_tab.index[(n_tab[list(states.values())] >= min_cells).all(axis=1)], key=lambda s: int(s.lstrip("K")))
print(f"{len(donors)} donors with >= {min_cells} nuclei in both states")
cells = obs.loc[obs["sample"].isin(donors)].copy()
cells["pseudobulk"] = cells["sample"] + "|" + cells["state"]

# Sum counts per pseudobulk over the tested peaks
levels = sorted(cells["pseudobulk"].unique())
codes = pd.Categorical(obs["sample"] + "|" + obs["state"], categories=levels).codes
keep = codes >= 0
indicator = sps.csr_matrix(
    (np.ones(keep.sum()), (codes[keep], np.flatnonzero(keep))), shape=(len(levels), obs.shape[0])
)
mat = pd.DataFrame(
    np.asarray((indicator @ counts[:, tested]).todense()).T.astype(np.int64),
    index=var_names[tested],
    columns=levels,
)
mat.index.name = "peak"
mat.to_csv(counts_path)

# Per-pseudobulk nuclei counts and mean QC
cells["log10_nFrags"] = np.log10(cells["nFrags"])
samples = cells.groupby("pseudobulk").agg(
    n_cells=("pseudobulk", "size"),
    mean_log10_nFrags=("log10_nFrags", "mean"),
    median_log10_nFrags=("log10_nFrags", "median"),
    mean_TSSEnrichment=("TSSEnrichment", "mean"),
    mean_DoubletScore=("DoubletScore", "mean"),
    mean_FRIP=("FRIP", "mean"),
    mean_NucleosomeRatio=("NucleosomeRatio", "mean"),
).reindex(levels)
samples["donor"] = [s.split("|")[0] for s in samples.index]
samples["state"] = [s.split("|")[1] for s in samples.index]
assert samples.shape[0] == 2 * len(donors)
samples.to_csv(samples_path)
print(samples.groupby("state")["n_cells"].sum())
