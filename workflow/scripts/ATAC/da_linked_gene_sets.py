# Genes linked to aPT-open / PT-open pseudobulk DA peaks by ArchR promoter assignment: the nearest gene of DA
# peaks of peak type "Promoter" (definition "promoter"). Genes linked to both directions are kept and flagged.
import numpy as np
import pandas as pd

if "snakemake" in locals():
    da_csv = snakemake.input["csv"]
    gene_sets_csv = snakemake.output["gene_sets"]
else:
    da_csv = "results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    gene_sets_csv = "results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv"

DIRECTIONS = ["aPT-open", "PT-open"]
DEFINITION = "promoter"

tested = pd.read_csv(da_csv, usecols=["peak", "peakType", "nearestGene", "direction"])
da = tested.loc[tested["direction"].isin(DIRECTIONS) & (tested["peakType"] == "Promoter")]
links = da[["nearestGene", "direction"]].rename(columns={"nearestGene": "gene"}).dropna().drop_duplicates()
print(da["direction"].value_counts())

both = set(links.loc[links["direction"] == "aPT-open", "gene"]) & set(links.loc[links["direction"] == "PT-open", "gene"])
sets = []
for direction in DIRECTIONS:
    genes = links.loc[links["direction"] == direction, "gene"].unique()
    sets.append(pd.DataFrame({
        "definition": DEFINITION,
        "direction": direction,
        "gene": genes,
        "linked_to_both": np.isin(genes, list(both)),
    }))
sets = pd.concat(sets, ignore_index=True)
sets.to_csv(gene_sets_csv, index=False)
print(sets.groupby(["definition", "direction"]).size())
