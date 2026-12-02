if "snakemake" in locals():
    coembedding_csv = snakemake.input["coembedding"]
    rna_annotations_csv = snakemake.input["rna_annotations"]
    atac_annotations_csv = snakemake.input["atac_annotations"]
    atac_level1_annotations_csv = snakemake.input["atac_level1_annotations"]
    composition_csv = snakemake.output["composition"]
    summary_csv = snakemake.output["summary"]
else:
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--coembedding", default="results/glue/no_control_AKI_no_pt_C5/coembedding.csv")
    parser.add_argument(
        "--rna-annotations",
        default="results/seurat/subset_high_quality/metadata_annotations.csv",
    )
    parser.add_argument(
        "--atac-annotations",
        default="data/ATAC/cell_clusters.csv",
    )
    parser.add_argument(
        "--atac-level1-annotations",
        default="config/ATAC_level1_annotations.csv",
    )
    parser.add_argument(
        "--composition",
        default="results/glue/no_control_AKI_no_pt_C5/dpt_rna_atac_knn_composition.csv",
    )
    parser.add_argument(
        "--summary",
        default="results/glue/no_control_AKI_no_pt_C5/dpt_rna_atac_knn_summary.csv",
    )
    args = parser.parse_args()

    coembedding_csv = args.coembedding
    rna_annotations_csv = args.rna_annotations
    atac_annotations_csv = args.atac_annotations
    atac_level1_annotations_csv = args.atac_level1_annotations
    composition_csv = args.composition
    summary_csv = args.summary

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


K_VALUES = [25, 50, 100, 200]
QUERY_LABEL = "dPT"
QUERY_CHUNK_SIZE = 5000
UNKNOWN_LABEL = "Unannotated"
ATAC_CLUSTER_ORDER = [
    "atlas_C1",
    "atlas_C12",
    "atlas_C14",
    "atlas_C3",
    "atlas_C4",
    "pc_cnt_dct_C1",
    "pc_cnt_dct_C2",
    "pt_C1",
    "pt_C2",
    "pt_C3",
    "pt_C4",
    "pt_C5",
    "pt_C6",
    "pt_C8",
    "vsm_p_fib_C1",
    "vsm_p_fib_C2",
    "vsm_p_fib_C4",
    "vsm_p_fib_C5",
]
ATAC_LEVEL1_ORDER = [
    "PT",
    "TAL",
    "DCT",
    "CNT_PC",
    "IC",
    "EC",
    "Immune",
    "Stromal",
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


def require_columns(data, columns, label):
    missing = set(columns).difference(data.columns)
    if missing:
        raise ValueError(
            f"{label} is missing required columns: {', '.join(sorted(missing))}."
        )


def ordered_observed(values, preferred_order):
    observed = pd.Index(pd.Series(values).dropna().astype(str).unique())
    ordered = [value for value in preferred_order if value in set(observed)]
    ordered.extend(sorted(set(observed).difference(ordered)))
    return ordered


def parse_coembedding(embedding):
    modalities = []
    cell_ids = []
    for value in embedding.index.astype(str):
        if value.startswith("rna_"):
            modalities.append("RNA")
            cell_ids.append(value.removeprefix("rna_"))
        elif value.startswith("atac_"):
            modalities.append("ATAC")
            cell_ids.append(value.removeprefix("atac_"))
        else:
            raise ValueError(
                "Coembedding row names must start with 'rna_' or 'atac_', "
                f"but found: {value}"
            )
    return pd.DataFrame(
        {"modality": modalities, "cellid": cell_ids},
        index=embedding.index,
    )


def read_coembedding():
    embedding = pd.read_csv(coembedding_csv, index_col=0)
    if embedding.empty:
        raise ValueError("Coembedding table is empty.")
    if embedding.index.has_duplicates:
        raise ValueError("Coembedding table contains duplicated row names.")
    embedding.index = embedding.index.astype(str)
    embedding.index.name = "coembedding_id"
    embedding = embedding.apply(pd.to_numeric, errors="raise")
    metadata = parse_coembedding(embedding)
    return embedding, metadata


def read_rna_level2():
    annotations = pd.read_csv(rna_annotations_csv, low_memory=False)
    require_columns(annotations, {"cellid", "level2"}, "RNA annotation table")
    if annotations["cellid"].duplicated().any():
        raise ValueError("RNA annotation table contains duplicated cell IDs.")
    return annotations.set_index("cellid")["level2"].map(clean_label)


def read_atac_annotations():
    annotations = pd.read_csv(atac_annotations_csv, index_col=0)
    require_columns(annotations, {"cluster"}, "ATAC annotation table")
    if annotations.index.has_duplicates:
        raise ValueError("ATAC annotation table contains duplicated cell IDs.")
    annotations["atac_cluster"] = annotations["cluster"].astype(str).map(clean_label)

    level1_annotations = pd.read_csv(atac_level1_annotations_csv)
    require_columns(
        level1_annotations,
        {"cluster", "level1"},
        "ATAC level1 annotation table",
    )
    if level1_annotations["cluster"].duplicated().any():
        raise ValueError("ATAC level1 annotation table contains duplicated clusters.")
    level1_map = dict(
        zip(
            level1_annotations["cluster"].astype(str),
            level1_annotations["level1"].map(clean_label),
        )
    )

    missing_clusters = sorted(
        set(annotations["atac_cluster"]).difference(level1_map).difference({UNKNOWN_LABEL})
    )
    if missing_clusters:
        raise ValueError(
            "ATAC level1 annotations are missing cluster(s): "
            f"{', '.join(missing_clusters)}."
        )
    annotations["atac_level1"] = (
        annotations["atac_cluster"].map(level1_map).fillna(UNKNOWN_LABEL)
    )
    return annotations[["atac_cluster", "atac_level1"]]


def prepare_inputs():
    embedding, metadata = read_coembedding()
    rna_level2 = read_rna_level2()
    atac_annotations = read_atac_annotations()

    rna_mask = metadata["modality"] == "RNA"
    atac_mask = metadata["modality"] == "ATAC"
    metadata.loc[rna_mask, "rna_level2"] = (
        metadata.loc[rna_mask, "cellid"].map(rna_level2).fillna(UNKNOWN_LABEL)
    )
    metadata.loc[atac_mask, "atac_cluster"] = (
        metadata.loc[atac_mask, "cellid"]
        .map(atac_annotations["atac_cluster"])
        .fillna(UNKNOWN_LABEL)
    )
    metadata.loc[atac_mask, "atac_level1"] = (
        metadata.loc[atac_mask, "cellid"]
        .map(atac_annotations["atac_level1"])
        .fillna(UNKNOWN_LABEL)
    )

    query_index = metadata.index[
        rna_mask & (metadata["rna_level2"].astype(str) == QUERY_LABEL)
    ]
    reference_index = metadata.index[atac_mask]
    if len(query_index) == 0:
        raise ValueError(f"No RNA cells with level2 == '{QUERY_LABEL}' were found.")
    if len(reference_index) == 0:
        raise ValueError("No ATAC cells were found in the coembedding.")

    query_matrix = embedding.loc[query_index].to_numpy(dtype=np.float32)
    reference_matrix = embedding.loc[reference_index].to_numpy(dtype=np.float32)
    reference_annotations = metadata.loc[
        reference_index, ["atac_cluster", "atac_level1"]
    ].copy()
    return query_matrix, reference_matrix, reference_annotations


def build_neighbor_table(query_matrix, reference_matrix, reference_annotations):
    max_k = max(K_VALUES)
    if reference_matrix.shape[0] < max_k:
        raise ValueError(
            f"Need at least {max_k} ATAC reference cells, but found "
            f"{reference_matrix.shape[0]}."
        )

    model = NearestNeighbors(
        n_neighbors=max_k,
        algorithm="ball_tree",
        metric="euclidean",
        n_jobs=-1,
    )
    model.fit(reference_matrix)

    neighbor_blocks = []
    for start in range(0, query_matrix.shape[0], QUERY_CHUNK_SIZE):
        stop = min(start + QUERY_CHUNK_SIZE, query_matrix.shape[0])
        neighbor_blocks.append(
            model.kneighbors(query_matrix[start:stop], return_distance=False)
        )
        print(f"Processed dPT RNA query cells {stop:,}/{query_matrix.shape[0]:,}")
    neighbor_indices = np.vstack(neighbor_blocks)
    return neighbor_indices, reference_annotations.reset_index(drop=True)


def composition_for_group(labels, k, label_column, preferred_order, n_query_cells):
    values = labels[:, :k].reshape(-1)
    counts = pd.Series(values).value_counts()
    levels = ordered_observed(values, [*preferred_order, UNKNOWN_LABEL])
    total_neighbors = int(n_query_cells * k)
    rows = []
    for label in levels:
        count = int(counts.get(label, 0))
        rows.append(
            {
                "k": k,
                "annotation_type": label_column,
                "annotation": label,
                "n_dpt_rna_cells": int(n_query_cells),
                "neighbor_count": count,
                "neighbor_fraction": count / total_neighbors,
                "total_neighbor_observations": total_neighbors,
            }
        )
    return rows


def make_outputs(neighbor_indices, reference_annotations, n_query_cells):
    neighbor_annotations = reference_annotations.iloc[
        neighbor_indices.reshape(-1)
    ].reset_index(drop=True)
    neighbor_clusters = neighbor_annotations["atac_cluster"].to_numpy().reshape(
        neighbor_indices.shape
    )
    neighbor_level1 = neighbor_annotations["atac_level1"].to_numpy().reshape(
        neighbor_indices.shape
    )

    composition_rows = []
    summary_rows = []
    for k in K_VALUES:
        composition_rows.extend(
            composition_for_group(
                neighbor_clusters,
                k,
                "atac_cluster",
                ATAC_CLUSTER_ORDER,
                n_query_cells,
            )
        )
        composition_rows.extend(
            composition_for_group(
                neighbor_level1,
                k,
                "atac_level1",
                ATAC_LEVEL1_ORDER,
                n_query_cells,
            )
        )

        cluster_counts = pd.Series(neighbor_clusters[:, :k].reshape(-1)).value_counts()
        level1_counts = pd.Series(neighbor_level1[:, :k].reshape(-1)).value_counts()
        total_neighbors = int(n_query_cells * k)
        top_cluster = str(cluster_counts.index[0])
        top_level1 = str(level1_counts.index[0])
        summary_rows.append(
            {
                "k": k,
                "n_dpt_rna_cells": int(n_query_cells),
                "total_neighbor_observations": total_neighbors,
                "top_atac_cluster": top_cluster,
                "top_atac_cluster_count": int(cluster_counts.iloc[0]),
                "top_atac_cluster_fraction": int(cluster_counts.iloc[0]) / total_neighbors,
                "top_atac_level1": top_level1,
                "top_atac_level1_count": int(level1_counts.iloc[0]),
                "top_atac_level1_fraction": int(level1_counts.iloc[0]) / total_neighbors,
            }
        )

    return pd.DataFrame(composition_rows), pd.DataFrame(summary_rows)


def main():
    query_matrix, reference_matrix, reference_annotations = prepare_inputs()
    print(f"dPT RNA query cells: {query_matrix.shape[0]:,}")
    print(f"ATAC reference cells: {reference_matrix.shape[0]:,}")
    print(f"Embedding dimensions: {query_matrix.shape[1]}")
    neighbor_indices, reference_annotations = build_neighbor_table(
        query_matrix,
        reference_matrix,
        reference_annotations,
    )
    composition, summary = make_outputs(
        neighbor_indices,
        reference_annotations,
        query_matrix.shape[0],
    )

    if "snakemake" not in locals():
        for path in [composition_csv, summary_csv]:
            Path(path).parent.mkdir(parents=True, exist_ok=True)
    composition.to_csv(composition_csv, index=False)
    summary.to_csv(summary_csv, index=False)
    print(f"Saved composition table to: {composition_csv}")
    print(f"Saved summary table to: {summary_csv}")


if __name__ == "__main__":
    main()
