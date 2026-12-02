# 26.10.2026 Charlotte Boys

# %% Import libraries
import numpy as np
import pandas as pd
import decoupler as dc
from scipy import stats


# %% Parse snakemake object
if "snakemake" in locals():
    lognorm_input = snakemake.input["lognorm"]
    obs_input = snakemake.input["obs"]
    loadings_input = snakemake.input["loadings"]
    test_genes_input = snakemake.input["test_genes"]
    snrna_input = snakemake.input["snrna_factors_obs"]
    metadata_input = snakemake.input["metadata"]
    scores_output = snakemake.output["scores"]
    validation_output = snakemake.output["validation"]
    tmin = int(snakemake.params["tmin"])
else:
    lognorm_input = "results/xenium/pseudobulk_lognorm.csv"
    obs_input = "results/xenium/pseudobulk_obs.csv"
    loadings_input = "results/MCFA/loadings~hvg~5.csv"
    test_genes_input = "results/xenium/test_genes.csv"
    snrna_input = "results/MCFA/factors_obs~hvg~5.csv"
    metadata_input = "results/metadata/sample_metadata_public.csv"
    scores_output = "results/xenium/factor1_scores.csv"
    validation_output = "results/xenium/factor1_validation.csv"
    tmin = 5

# Factor 1 score per Xenium TMA core, as for the RelA KO data (factor1_enrichment.py): log-normalised
# pseudobulks centred per gene across cores (as MOFA centres its input), then a univariate linear
# model (dc.mt.ulm) with the paper model's Factor 1 loadings on the panel genes as weights.
# Per view: the view's genes and loadings. Overall: all views' centred view:gene features together,
# with views missing in a core set to 0 (the centred mean). Leave-gene-out overall scores drop a test
# gene from every view, for testing that gene against a score it does not contribute to.

# %% Centred log-normalised features per view, wide over cores
lognorm = pd.read_csv(lognorm_input, index_col=0)
obs = pd.read_csv(obs_input, index_col=0)
views = sorted(obs["cell_type"].unique())
centred = {}
for view in views:
    rows = obs.index[obs["cell_type"] == view]
    x = lognorm.loc[rows].set_axis(obs.loc[rows, "sample_id"].to_numpy())
    centred[view] = x - x.mean(axis=0)

loadings = pd.read_csv(loadings_input)
loadings = loadings[loadings["Factor"] == "Factor1"].assign(
    view=lambda d: d["view"].astype(str),
    gene=lambda d: d["variable"].str.replace(r"^[^:]+:", "", regex=True),
)
loadings = loadings[loadings["gene"].isin(lognorm.columns)]

# %% Per-view scores
scores = []
for view in views:
    view_loadings = loadings[loadings["view"] == view]
    net = pd.DataFrame({"source": "Factor1", "target": view_loadings["gene"], "weight": view_loadings["Loading"]})
    es, _ = dc.mt.ulm(data=centred[view], net=net, tmin=tmin)
    scores.append(es["Factor1"].rename(view))
    print(f"INFO: {view}: {len(net)} panel genes")

# %% Overall and leave-gene-out scores on all views together
wide = pd.concat({view: centred[view] for view in views}, axis=1)
wide.columns = [f"{view}:{gene}" for view, gene in wide.columns]
wide = wide.fillna(0)
features = loadings.assign(target=lambda d: d["view"] + ":" + d["gene"])
features = features[features["target"].isin(wide.columns)]
def make_net(source, rows):
    return pd.DataFrame({"source": source, "target": rows["target"], "weight": rows["Loading"]})


nets = [make_net("overall", features)]
for gene in sorted(set(pd.read_csv(test_genes_input)["gene"])):
    nets.append(make_net(f"overall_without_{gene}", features[features["gene"] != gene]))
es, _ = dc.mt.ulm(data=wide, net=pd.concat(nets), tmin=tmin)
scores = pd.concat(scores + [es], axis=1)
# Disease and eGFR at biopsy of each core from the public sample metadata (sample_id = public sample ID);
# controls are coded CTRL
meta = obs.drop_duplicates("sample_id").set_index("sample_id")[["xenium_run"]]
public = pd.read_csv(metadata_input).set_index("sample")
missing = sorted(set(meta.index) - set(public.index))
if missing:
    raise ValueError(f"Xenium samples not in {metadata_input}: {missing}")
disease = public["disease"].reindex(meta.index).astype(str)
meta["condition"] = disease.where(~disease.str.startswith("control"), "CTRL")
meta["eGFR_at_biopsy"] = public["egfr_at_biopsy_final"].reindex(meta.index)
meta = meta[["condition", "xenium_run", "eGFR_at_biopsy"]]
print(f"INFO: {len(meta)} cores; condition {meta['condition'].value_counts().to_dict()}; "
      f"eGFR missing for {meta['eGFR_at_biopsy'].isna().sum()}")
scores = meta.join(scores, how="right").rename_axis("sample_id")
scores.reset_index().to_csv(scores_output, index=False)

# %% Validation: eGFR, controls vs disease, Xenium run, and snRNA-seq Factor 1 of the same biopsies
rows = []
for column in views + ["overall"]:
    d = scores[[column, "eGFR_at_biopsy"]].dropna()
    rows.append({"score": column, "test": "eGFR", "n": len(d), "estimate": stats.spearmanr(d[column], d["eGFR_at_biopsy"])[0],
                 "p_value": stats.spearmanr(d[column], d["eGFR_at_biopsy"])[1],
                 "pearson_r": stats.pearsonr(d[column], d["eGFR_at_biopsy"])[0]})
    d = scores[[column, "condition"]].dropna()
    control, disease = d.loc[d["condition"] == "CTRL", column], d.loc[d["condition"] != "CTRL", column]
    rows.append({"score": column, "test": "disease - control (median)", "n": len(d), "estimate": disease.median() - control.median(),
                 "p_value": stats.mannwhitneyu(disease, control)[1]})
    d = scores[[column, "xenium_run"]].dropna()
    rows.append({"score": column, "test": "Xenium run (Kruskal-Wallis H)", "n": len(d),
                 "estimate": stats.kruskal(*[g[column] for _, g in d.groupby("xenium_run")])[0],
                 "p_value": stats.kruskal(*[g[column] for _, g in d.groupby("xenium_run")])[1]})
snrna = pd.read_csv(snrna_input).set_index("Sample")["Factor1"]
matched = scores.join(snrna.rename("snrna_factor1"), how="inner")
for column in views + ["overall"]:
    d = matched[[column, "snrna_factor1"]].dropna()
    rows.append({"score": column, "test": "snRNA-seq Factor 1 (same biopsy)", "n": len(d),
                 "estimate": stats.spearmanr(d[column], d["snrna_factor1"])[0], "p_value": stats.spearmanr(d[column], d["snrna_factor1"])[1],
                 "pearson_r": stats.pearsonr(d[column], d["snrna_factor1"])[0]})
validation = pd.DataFrame(rows)
validation.to_csv(validation_output, index=False)
print(validation.round(3).to_string(index=False))
