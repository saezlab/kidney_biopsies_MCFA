# Preranked Hallmark GSEA on the loadings of one factor, run separately for each view.
# Ranking: all genes with a loading in the view (the view's HVGs), ordered by loading.
# There is no top-N cut-off, and the background is the view's genes by construction.
# Null: decoupler gene-label permutations (TIMES permutations, fixed SEED); BH-adjusted p-values.
import decoupler as dc
import pandas as pd

if "snakemake" in locals():
    loadings = snakemake.input["loadings"]
    prior = snakemake.input["prior"]
    csv = snakemake.output["csv"]
    factor_name = snakemake.params["factor"]
else:
    loadings = "results/MCFA/loadings~hvg~5.csv"
    prior = "results/prior_knowledge/hallmark.csv"
    csv = "results/MCFA/hallmark_gsea_Factor1.csv"
    factor_name = "Factor1"

TIMES = 10000
SEED = 42
TMIN = 5

hallmark = pd.read_csv(prior)
hallmark = hallmark[~hallmark.duplicated(["source", "target"])]

loadings_all = pd.read_csv(loadings, index_col=0)
factor_loadings = loadings_all[loadings_all["Factor"] == factor_name]

res = []
for view, df in factor_loadings.groupby("view"):
    mat = df.set_index("variable")[["Loading"]].T.rename(index={"Loading": view})
    nes, padj = dc.mt.gsea(data=mat, net=hallmark, tmin=TMIN, times=TIMES, seed=SEED)
    set_sizes = hallmark[hallmark["target"].isin(mat.columns)].groupby("source").size()
    out = pd.concat(
        [nes.T.rename(columns={view: "NES"}), padj.T.rename(columns={view: "FDR p-value"})], axis=1
    ).rename_axis("Term").reset_index()
    out["set_size_in_view"] = out["Term"].map(set_sizes)
    out = out.assign(view=view, Factor=factor_name, n_genes_in_view=mat.shape[1], permutations=TIMES)
    res.append(out)
    n_sig = int((out["FDR p-value"] < 0.05).sum())
    n_pos = int(((out["FDR p-value"] < 0.05) & (out["NES"] > 0)).sum())
    print(
        f"{view}: {mat.shape[1]} genes ranked, {len(out)} sets tested (tmin={TMIN}), "
        f"FDR<0.05: {n_sig} ({n_pos} NES>0, {n_sig - n_pos} NES<0)"
    )

pd.concat(res).sort_values(["view", "FDR p-value"]).to_csv(csv, index=False)
