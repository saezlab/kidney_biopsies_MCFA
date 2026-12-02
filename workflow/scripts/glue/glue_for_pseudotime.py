"""Export annotated PT cells while preserving the original GLUE coordinates."""

if "snakemake" in locals():
    embedding_csv = snakemake.input["csv"]
    rna_annotations_csv = snakemake.input["rna_annotations"]
    atac_annotations_csv = snakemake.input["atac_annotations"]
    rna_level1_csv = snakemake.input["rna_level1_annotations"]
    atac_level1_csv = snakemake.input["atac_level1_annotations"]
    output_csv = snakemake.output["csv"]
else:
    embedding_csv = "results/glue/no_control_AKI_no_pt_C5/coembedding.csv"
    rna_annotations_csv = "results/seurat/subset_high_quality/metadata_annotations.csv"
    atac_annotations_csv = "data/ATAC/cell_clusters.csv"
    rna_level1_csv = "config/RNA_level1_annotations.csv"
    atac_level1_csv = "config/ATAC_level1_annotations.csv"
    output_csv = "results/glue/no_control_AKI_no_pt_C5/glue_for_pseudotime.csv"

import pandas as pd


RNA_CLUSTER = "SCT_snn_res.0.6"


def read_table(path, key, index_col=None):
    table = pd.read_csv(path, dtype=str, keep_default_na=False, index_col=index_col)
    if index_col is not None:
        table.index.name = key
        table = table.reset_index()
    return table.set_index(key)


def annotate(metadata, modality, annotations, cluster_column, mapping):
    mask = metadata["modality"].eq(modality)
    ids = metadata.loc[mask, "cellid"]
    if modality == "ATAC":
        missing = pd.Index(ids).difference(annotations.index)
        print(f"Dropped ATAC cells missing annotations: {len(missing):,}")
        # Unmatched cells retain blank level1 and are excluded by the PT filter.
        mask = mask & metadata["cellid"].isin(annotations.index)
        ids = metadata.loc[mask, "cellid"]
    cells = annotations.loc[ids].copy()
    clusters = cells[cluster_column]
    metadata.loc[mask, "level1"] = clusters.map(mapping["level1"]).to_numpy()
    label_column = "level2" if modality == "RNA" else "cluster"
    metadata.loc[mask, label_column] = cells[label_column].to_numpy()


def main():
    # Read coordinates as strings so their exported decimal representation is unchanged.
    embedding = pd.read_csv(embedding_csv, index_col=0, dtype=str, keep_default_na=False)
    metadata = pd.DataFrame(index=embedding.index)
    metadata.index.name = "coembedding_id"
    ids = embedding.index.to_series()
    metadata["cellid"] = ids.str.replace(r"^(rna_|atac_)", "", regex=True)
    metadata["modality"] = ids.str.startswith("rna_").map({True: "RNA", False: "ATAC"})
    for column in ["level1", "level2", "cluster"]:
        metadata[column] = ""

    rna = read_table(rna_annotations_csv, "cellid")
    atac = read_table(atac_annotations_csv, "cellid", index_col=0)
    rna_mapping = read_table(rna_level1_csv, RNA_CLUSTER)
    atac_mapping = read_table(atac_level1_csv, "cluster")
    annotate(metadata, "RNA", rna, RNA_CLUSTER, rna_mapping)
    annotate(metadata, "ATAC", atac, "cluster", atac_mapping)
    keep = metadata["level1"].eq("PT")
    result = pd.concat([metadata.loc[keep], embedding.loc[keep]], axis=1)
    result.to_csv(output_csv, index_label="coembedding_id")
    for modality in ["RNA", "ATAC"]:
        print(f"Retained {modality} PT cells: {result['modality'].eq(modality).sum():,}")
    print(f"Saved {len(result):,} cells with {embedding.shape[1]} dimensions to {output_csv}")


if __name__ == "__main__":
    main()
