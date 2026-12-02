# ULM scores of RNA marker signatures (FindAllMarkers, adjusted P < 0.05, weight = avg_log2FC) on the
# per-nucleus ATAC gene scores; signatures need at least 5 genes in the gene score matrix.
if "snakemake" in locals():
    h5ad_path = snakemake.input["h5ad"]
    markers_csv = snakemake.input["markers_csv"]
    scores_csv = snakemake.output["scores"]
    pvals_csv = snakemake.output["pvals"]
else:
    h5ad_path = "data/ATAC/gene_score_matrix.h5ad"
    markers_csv = "results/seurat/subset_high_quality/markers/findallmarkers_level1.csv"
    scores_csv = "results/ATAC/level1_marker_ulm_scores.csv"
    pvals_csv = "results/ATAC/level1_marker_ulm_pvals.csv"

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd

MARKER_P_ADJ_CUTOFF = 0.05
MIN_TARGETS_PER_SOURCE = 5


def build_marker_network(markers, genes):
    marker_net = markers.loc[
        markers["p_val_adj"] < MARKER_P_ADJ_CUTOFF,
        ["cluster", "gene", "avg_log2FC"],
    ].copy()
    marker_net = marker_net.rename(
        columns={"cluster": "source", "gene": "target", "avg_log2FC": "weight"}
    )
    marker_net["source"] = marker_net["source"].astype(str).str.strip()
    marker_net["target"] = marker_net["target"].astype(str).str.strip()
    marker_net["weight"] = pd.to_numeric(marker_net["weight"], errors="coerce")
    marker_net = marker_net.replace({"": np.nan})
    marker_net = marker_net.replace([np.inf, -np.inf], np.nan)
    marker_net = marker_net.dropna(subset=["source", "target", "weight"])
    marker_net = (
        marker_net.groupby(["source", "target"], as_index=False)["weight"]
        .mean()
        .sort_values(["source", "target"])
    )
    return marker_net.loc[marker_net["target"].isin(genes)].copy()


adata = ad.read_h5ad(h5ad_path)
markers = pd.read_csv(markers_csv)
net = build_marker_network(markers, set(adata.var_names))

# decoupler writes the results to adata.obsm
dc.run_ulm(
    mat=adata,
    net=net,
    source="source",
    target="target",
    weight="weight",
    min_n=MIN_TARGETS_PER_SOURCE,
    use_raw=False,
)
scores = adata.obsm["ulm_estimate"].rename_axis("cell").reset_index()
pvals = adata.obsm["ulm_pvals"].rename_axis("cell").reset_index()

scores.to_csv(scores_csv, index=False)
pvals.to_csv(pvals_csv, index=False)
