# 26.10.2026 Charlotte Boys

# %% Import libraries
import pandas as pd


# %% Parse snakemake object
if "snakemake" in locals():
    loadings_input = snakemake.input["loadings"]
    markers_input = snakemake.input["markers"]
    ambient_share_input = snakemake.input["ambient_share"]
    csv_output = snakemake.output["csv"]
    min_log2fc = float(snakemake.params["min_log2fc"])
    max_ambient_share = float(snakemake.params["max_ambient_share"])
else:
    loadings_input = "results/MCFA/loadings~hvg~5.csv"
    markers_input = "results/seurat/subset_high_quality/markers/findallmarkers_level1.csv"
    ambient_share_input = "results/ambient/ambient_share.csv"
    csv_output = "results/ambient/mask.csv"
    min_log2fc = 1
    max_ambient_share = 0.25

# For the genes of each MCFA view (its HVGs), mask those with ambient share >= max_ambient_share,
# except level-1 markers of the view's own cell type (adjusted P < 0.05, log2FC > min_log2fc).
# other_marker_of lists the other cell types a gene marks, so kept other-type markers can be reported.

# %% Genes per view, with full-model Factor 1 loadings
loadings = pd.read_csv(loadings_input)
genes = loadings[loadings["Factor"] == "Factor1"].assign(
    view=lambda d: d["view"].astype(str),
    gene=lambda d: d["variable"].str.replace(r"^[^:]+:", "", regex=True),
)[["view", "variable", "gene", "Loading"]].rename(columns={"Loading": "factor1_loading"})

# %% Markers
markers = pd.read_csv(markers_input)
markers = markers[(markers["p_val_adj"] < 0.05) & (markers["avg_log2FC"] > min_log2fc)]
own = set(zip(markers["cluster"], markers["gene"]))
other = (genes[["view", "gene"]].merge(markers[["cluster", "gene", "avg_log2FC"]], on="gene")
         .query("cluster != view")
         .sort_values("avg_log2FC", ascending=False)
         .groupby(["view", "gene"])["cluster"].agg(";".join).rename("other_marker_of").reset_index())

# %% Mask
share = pd.read_csv(ambient_share_input).rename(columns={"cell_type": "view"})
mask = (genes.merge(share[["view", "gene", "expected", "observed", "ambient_share"]], on=["view", "gene"], how="left")
        .merge(other, on=["view", "gene"], how="left"))
if mask["ambient_share"].isna().any():
    raise ValueError(f"{mask['ambient_share'].isna().sum()} view genes have no ambient share")
mask["own_marker"] = [(v, g) in own for v, g in zip(mask["view"], mask["gene"])]
mask["masked"] = (mask["ambient_share"] >= max_ambient_share) & ~mask["own_marker"]
mask = (mask.assign(abs_loading=mask["factor1_loading"].abs())
        .sort_values(["view", "masked", "abs_loading"], ascending=[True, True, False])
        .drop(columns="abs_loading"))
mask.to_csv(csv_output, index=False)

summary = mask.assign(
    own_marker_exempt=mask["own_marker"] & (mask["ambient_share"] >= max_ambient_share),
    other_marker_kept=mask["other_marker_of"].notna() & ~mask["masked"],
).groupby("view")[["masked", "own_marker_exempt", "other_marker_kept"]].sum()
summary["n_genes"] = mask.groupby("view").size()
print(summary)
