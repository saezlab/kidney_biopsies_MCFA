# 26.10.2026 Charlotte Boys

# %% Import libraries
import os
import pandas as pd


# %% Parse snakemake object
if "snakemake" in locals():
    counts_input = snakemake.input["counts"]
    umis_input = snakemake.input["umis"]
    soup_inputs = list(snakemake.input["soup"])
    rho_inputs = list(snakemake.input["rho"])
    csv_output = snakemake.output["csv"]
else:
    counts_input = "results/ambient/pseudobulk_uncorrected.csv.gz"
    umis_input = "results/ambient/pseudobulk_uncorrected_umis.csv"
    soup_inputs = [f"data/RNA/soupProfile/{s}.tsv" for s in ["K1", "K40"]]
    rho_inputs = [f"data/RNA/SoupX/{s}/rho.txt" for s in ["K1", "K40"]]
    csv_output = "results/ambient/ambient_share.csv"

# SoupX models the counts of a cell-type pseudobulk as endogenous counts plus rho * soup * UMIs,
# with rho the sample's contamination fraction and soup the gene's fraction of the sample's soup
# (estimated from empty droplets). For each cell type and gene, the ambient share is the expected
# ambient counts summed over samples divided by the observed (uncorrected) counts summed over
# samples, so samples are weighted by their counts.

# %% Read SoupX estimates per sample
rho = pd.Series({os.path.basename(os.path.dirname(path)): float(open(path).read().strip()) for path in rho_inputs},
                name="rho")
soup = pd.concat([
    pd.read_csv(path, sep="\t", index_col=0)["est"].rename("soup").rename_axis("gene").reset_index()
    .assign(sample=os.path.basename(path).removesuffix(".tsv"))
    for path in soup_inputs
])

# %% Expected ambient and observed counts per sample, cell type and gene
counts = pd.read_csv(counts_input)
umis = pd.read_csv(umis_input)
if not set(counts["gene"]).issubset(set(soup["gene"])):
    raise ValueError("Pseudobulk genes missing from the soup profiles")
expected = (umis[["sample", "cell_type", "umis"]]
            .merge(rho.rename_axis("sample").reset_index(), on="sample")
            .merge(soup, on="sample"))
expected["expected"] = expected["rho"] * expected["soup"] * expected["umis"]
merged = expected[["sample", "cell_type", "gene", "expected"]].merge(
    counts, on=["sample", "cell_type", "gene"], how="left").fillna({"counts": 0})

# %% Ambient share per cell type and gene (genes observed in that cell type)
share = (merged.groupby(["cell_type", "gene"])
         .agg(expected=("expected", "sum"), observed=("counts", "sum"), n_samples=("sample", "nunique"))
         .reset_index())
share = share[share["observed"] > 0]
share["ambient_share"] = share["expected"] / share["observed"]
share.to_csv(csv_output, index=False)
print(share.groupby("cell_type")["ambient_share"].describe())
