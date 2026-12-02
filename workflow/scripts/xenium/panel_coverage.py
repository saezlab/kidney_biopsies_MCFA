# 26.10.2026 Charlotte Boys

# %% Import libraries
import pandas as pd


# %% Parse snakemake object
if "snakemake" in locals():
    loadings_input = snakemake.input["loadings"]
    panel_input = snakemake.input["panel"]
    mask_input = snakemake.input["mask"]
    coverage_output = snakemake.output["coverage"]
    test_genes_output = snakemake.output["test_genes"]
    top_n = int(snakemake.params["top_n"])
else:
    loadings_input = "results/MCFA/loadings~hvg~5.csv"
    panel_input = "data/xenium/xenium_panel_genes.csv"
    mask_input = "results/ambient/mask.csv"
    coverage_output = "results/xenium/panel_coverage.csv"
    test_genes_output = "results/xenium/test_genes.csv"
    top_n = 50

# Coverage of the paper model's Factor 1 by the Xenium panel per view, and the test genes: panel
# genes that are among a view's top_n Factor 1 genes and masked (ambient share >= 0.25) in at least
# one view. Every view where a test gene is a top_n gene is listed, masked or not.

# %% Paper-model Factor 1 loadings with ranks
panel = set(pd.read_csv(panel_input)["gene"])
loadings = pd.read_csv(loadings_input)
loadings = loadings[loadings["Factor"] == "Factor1"].assign(
    view=lambda d: d["view"].astype(str),
    gene=lambda d: d["variable"].str.replace(r"^[^:]+:", "", regex=True),
)[["view", "gene", "Loading"]].rename(columns={"Loading": "loading"})
loadings["rank"] = loadings.groupby("view")["loading"].transform(lambda x: x.abs().rank(ascending=False, method="first"))
loadings["on_panel"] = loadings["gene"].isin(panel)
loadings["ss"] = loadings["loading"] ** 2

# %% Coverage per view
on_panel = loadings[loadings["on_panel"]]
coverage = pd.DataFrame({
    "n_genes": loadings.groupby("view").size(),
    "n_on_panel": on_panel.groupby("view").size(),
    f"top{top_n}_on_panel": on_panel[on_panel["rank"] <= top_n].groupby("view").size(),
    "top200_on_panel": on_panel[on_panel["rank"] <= 200].groupby("view").size(),
    "ss_share_on_panel": on_panel.groupby("view")["ss"].sum() / loadings.groupby("view")["ss"].sum(),
    "n_positive_on_panel": on_panel[on_panel["loading"] > 0].groupby("view").size(),
    "n_negative_on_panel": on_panel[on_panel["loading"] < 0].groupby("view").size(),
}).fillna(0)
coverage.rename_axis("view").reset_index().to_csv(coverage_output, index=False)
print(coverage)

# %% Test genes
mask = pd.read_csv(mask_input)[["view", "gene", "masked", "ambient_share"]]
top = on_panel[on_panel["rank"] <= top_n].merge(mask, on=["view", "gene"], how="left")
masked_genes = set(top.loc[top["masked"], "gene"])
tests = top[top["gene"].isin(masked_genes)].sort_values(["gene", "rank"])
tests[["gene", "view", "loading", "rank", "masked", "ambient_share"]].to_csv(test_genes_output, index=False)
print(f"{len(masked_genes)} test genes in {len(tests)} gene-view pairs")
