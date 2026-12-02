if "snakemake" in locals():
    coords_path = snakemake.input["coords"]
    rna_annotations_path = snakemake.input["rna_annotations"]
    atac_annotations_path = snakemake.input["atac_annotations"]
    out_path = snakemake.output["csv"]
else:
    coords_path = "results/glue/no_control_AKI_no_pt_C5/coembedding_umap.csv"
    rna_annotations_path = "results/seurat/subset_high_quality/metadata_annotations.csv"
    atac_annotations_path = "data/ATAC/cell_clusters.csv"
    out_path = "results/glue/no_control_AKI_no_pt_C5/coembedding_annotations.csv"

# Per co-embedded cell: modality, RNA level2 label (RNA cells) and ATAC cluster (ATAC cells),
# in the columns read by compute_atac_cluster_rna_knn_composition.py.
import pandas as pd

coords = pd.read_csv(coords_path, usecols=["coembedding_id", "cellid", "modality"])
rna = pd.read_csv(rna_annotations_path, usecols=["cellid", "level2"], low_memory=False).set_index("cellid")["level2"]
atac = pd.read_csv(atac_annotations_path, index_col=0)["cluster"].astype(str)

is_rna = coords["modality"].eq("RNA")
coords["rna_annotation"] = coords["cellid"].where(is_rna).map(rna)
coords["atac_cluster"] = coords["cellid"].where(~is_rna).map(atac)
print(coords.groupby("modality")[["rna_annotation", "atac_cluster"]].count())
coords.to_csv(out_path, index=False)
