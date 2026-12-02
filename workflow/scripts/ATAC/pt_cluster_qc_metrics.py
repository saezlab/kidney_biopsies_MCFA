# Per-nucleus ArchR QC metrics of the snATAC-seq PT clusters (pt_C1-pt_C6), read from the /obs group of the
# gene score h5ad (the score matrix itself is not loaded) and joined to the cluster labels by barcode.
# Source data for Supplementary Fig 25c (formerly exploratory plot_pt_cluster_qc_report.py; selection unchanged).
if "snakemake" in locals():
    h5ad_path = snakemake.input["h5ad"]
    annotations_csv = snakemake.input["annotations"]
    cell_metrics_csv = snakemake.output["csv"]
else:
    h5ad_path = "data/ATAC/gene_score_matrix.h5ad"
    annotations_csv = "data/ATAC/cell_clusters.csv"
    cell_metrics_csv = "results/ATAC/pt_cluster_qc_cell_metrics.csv"

import h5py
import numpy as np
import pandas as pd


PT_CLUSTERS = [f"pt_C{i}" for i in range(1, 7)]
QC_METRICS = [
    "nFrags",
    "TSSEnrichment",
    "NucleosomeRatio",
    "BlacklistRatio",
    "PromoterRatio",
    "DoubletScore",
    "DoubletEnrichment",
    "ReadsInTSS",
    "ReadsInPromoter",
    "ReadsInBlacklist",
    "PassQC",
]


def decode_array(values):
    values = values[()]
    if values.dtype.kind in {"S", "O"}:
        return np.array(
            [value.decode("utf-8") if isinstance(value, bytes) else value for value in values]
        )
    return values


def read_h5ad_obs(path, metrics):
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        missing = sorted(metric for metric in metrics if metric not in obs)
        if missing:
            raise ValueError(f"h5ad /obs is missing required metric(s): {', '.join(missing)}.")

        data = {"barcode": decode_array(obs["_index"])}
        for metric in metrics:
            data[metric] = decode_array(obs[metric])

    return pd.DataFrame(data)


def read_annotations(path):
    annotations = pd.read_csv(path, index_col=0)
    if "cluster" not in annotations.columns:
        raise ValueError("ATAC annotations must contain a 'cluster' column.")

    annotations = annotations.reset_index(names="barcode")
    annotations["cluster"] = annotations["cluster"].astype(str)
    return annotations[["barcode", "cluster"]].copy()


obs_metrics = read_h5ad_obs(h5ad_path, QC_METRICS)
annotations = read_annotations(annotations_csv)
for name, table in [("h5ad obs", obs_metrics), ("annotations", annotations)]:
    duplicated = table["barcode"].duplicated()
    if duplicated.any():
        raise ValueError(f"{name}: {int(duplicated.sum())} duplicated barcodes, e.g. {table['barcode'][duplicated].iloc[0]}.")

pt_annotations = annotations.loc[annotations["cluster"].isin(PT_CLUSTERS)].copy()
pt_annotations["sample_ID"] = pt_annotations["barcode"].str.extract(r"^([^#]+)", expand=False)

cell_metrics = pt_annotations.merge(obs_metrics, on="barcode", how="inner")
cell_metrics["cluster"] = pd.Categorical(cell_metrics["cluster"], categories=PT_CLUSTERS, ordered=True)
cell_metrics = cell_metrics.sort_values(["cluster", "sample_ID", "barcode"])

unmatched_pt_annotations = pt_annotations.loc[~pt_annotations["barcode"].isin(obs_metrics["barcode"])]
unannotated_h5ad_cells = obs_metrics.loc[~obs_metrics["barcode"].isin(annotations["barcode"])]

if cell_metrics.empty:
    raise ValueError("No pt_C1-pt_C6 annotated cells matched h5ad obs barcodes.")

cell_metrics.to_csv(cell_metrics_csv, index=False)

print(f"h5ad obs cells: {len(obs_metrics)}")
print(f"annotation rows: {len(annotations)}")
print(f"pt_C1-pt_C6 annotation rows: {len(pt_annotations)}")
print(f"matched pt_C1-pt_C6 cells: {len(cell_metrics)}")
print(f"pt_C1-pt_C6 annotations absent from h5ad obs: {len(unmatched_pt_annotations)}")
print(f"h5ad obs cells absent from annotation table: {len(unannotated_h5ad_cells)}")
