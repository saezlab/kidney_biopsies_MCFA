if "snakemake" in locals():
    coembedding_csv = snakemake.input["coembedding"]
    annotations_csv = snakemake.input["annotations"]
    composition_csv = snakemake.output["composition"]
else:
    coembedding_csv = "results/glue/all/coembedding.csv"
    annotations_csv = "results/glue/all/coembedding_annotations.csv"
    composition_csv = "results/glue/all/rna_level2_atac_cluster_knn_composition.csv"

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


# Composition of the k nearest snATAC-seq neighbours of each snRNA-seq level-2 label in the GLUE space. For RNA
# label r and ATAC cluster c:
#   neighbor_fraction(r, c) = neighbor_count(r, c) / (k * n_rna_cells(r))
#   enrichment(r, c) = neighbor_fraction(r, c) / (n_atac_cells(c) / total named ATAC nuclei)
K_VALUES = [25, 50, 100, 200]
QUERY_CHUNK_SIZE = 5000
UNKNOWN_LABEL = "Unannotated"
RNA_LEVEL2_ORDER = [
    "PT",
    "aPT",
    "dPT",
    "TAL",
    "DCT",
    "CNT",
    "PC",
    "IC-A",
    "IC-B",
    "FIB",
    "VSM-P",
    "MES",
    "EC",
    "Immune",
    "POD",
    "PEC",
]


def clean_label(value):
    if pd.isna(value):
        return UNKNOWN_LABEL
    value = str(value).strip()
    if value == "" or value == "NA" or value.lower() == "nan":
        return UNKNOWN_LABEL
    return value


embedding = pd.read_csv(coembedding_csv, index_col=0)
embedding.index = embedding.index.astype(str)
if embedding.index.has_duplicates:
    raise ValueError("Coembedding table contains duplicated row names.")
embedding = embedding.apply(pd.to_numeric, errors="raise")

annotations = pd.read_csv(annotations_csv, low_memory=False)
missing = {"coembedding_id", "modality", "rna_annotation", "atac_cluster"}.difference(annotations.columns)
if missing:
    raise ValueError(f"Annotation table is missing required columns: {', '.join(sorted(missing))}.")
if annotations["coembedding_id"].duplicated().any():
    raise ValueError("Annotation table contains duplicated coembedding_id values.")
annotations = annotations.set_index("coembedding_id")
annotations.index = annotations.index.astype(str)
unmatched = embedding.index.difference(annotations.index)
if len(unmatched):
    raise ValueError(f"{len(unmatched):,} coembedded nuclei have no annotation.")
annotations = annotations.loc[embedding.index]

is_rna = (annotations["modality"] == "RNA").to_numpy()
is_atac = (annotations["modality"] == "ATAC").to_numpy()
rna_labels = annotations.loc[is_rna, "rna_annotation"].map(clean_label).to_numpy(dtype=str)
atac_clusters = annotations.loc[is_atac, "atac_cluster"].map(clean_label).to_numpy(dtype=str)

unknown = sorted(set(rna_labels).difference(RNA_LEVEL2_ORDER))
if unknown:
    raise ValueError(f"RNA labels outside the level-2 list: {', '.join(unknown)}.")

named = atac_clusters != UNKNOWN_LABEL
print(f"RNA query nuclei: {is_rna.sum():,}")
print(f"Named ATAC reference nuclei: {named.sum():,}; excluded Unannotated: {(~named).sum():,}")
print(f"Embedding dimensions: {embedding.shape[1]}")

rna_matrix = embedding.loc[is_rna].to_numpy(dtype=np.float32)
atac_matrix = embedding.loc[is_atac].to_numpy(dtype=np.float32)[named]
atac_clusters = atac_clusters[named]

cluster_levels = sorted(set(atac_clusters))
cluster_codes = pd.Categorical(atac_clusters, categories=cluster_levels).codes
rna_levels = [label for label in RNA_LEVEL2_ORDER if label in set(rna_labels)]
rna_codes = pd.Categorical(rna_labels, categories=rna_levels).codes
n_rna_cells = np.bincount(rna_codes, minlength=len(rna_levels))
n_atac_cells = np.bincount(cluster_codes, minlength=len(cluster_levels))

model = NearestNeighbors(n_neighbors=max(K_VALUES), algorithm="ball_tree", metric="euclidean", n_jobs=-1)
model.fit(atac_matrix)

counts = {k: np.zeros((len(rna_levels), len(cluster_levels)), dtype=np.int64) for k in K_VALUES}
for start in range(0, rna_matrix.shape[0], QUERY_CHUNK_SIZE):
    stop = min(start + QUERY_CHUNK_SIZE, rna_matrix.shape[0])
    neighbors = cluster_codes[model.kneighbors(rna_matrix[start:stop], return_distance=False)]
    chunk_rna = rna_codes[start:stop]
    for rna_position in np.unique(chunk_rna):
        label_neighbors = neighbors[chunk_rna == rna_position]
        for k in K_VALUES:
            counts[k][rna_position] += np.bincount(
                label_neighbors[:, :k].reshape(-1),
                minlength=len(cluster_levels),
            )
    print(f"Processed RNA query nuclei {stop:,}/{rna_matrix.shape[0]:,}", flush=True)

background_fraction = n_atac_cells / n_atac_cells.sum()
rows = []
for k in K_VALUES:
    for rna_position, label in enumerate(rna_levels):
        fractions = counts[k][rna_position] / (k * n_rna_cells[rna_position])
        if abs(fractions.sum() - 1) > 1e-9:
            raise ValueError(f"Neighbour fractions of {label} do not sum to 1 at k = {k}.")
        for cluster_position, cluster in enumerate(cluster_levels):
            rows.append(
                {
                    "k": k,
                    "rna_level2": label,
                    "n_rna_cells": int(n_rna_cells[rna_position]),
                    "atac_cluster": cluster,
                    "n_atac_cells": int(n_atac_cells[cluster_position]),
                    "neighbor_count": int(counts[k][rna_position, cluster_position]),
                    "neighbor_fraction": fractions[cluster_position],
                    "atac_background_fraction": background_fraction[cluster_position],
                    "enrichment": fractions[cluster_position] / background_fraction[cluster_position],
                }
            )

pd.DataFrame(rows).to_csv(composition_csv, index=False)
print(f"RNA labels: {len(rna_levels)}; ATAC clusters: {len(cluster_levels)}")
print(f"Saved composition table to: {composition_csv}")
