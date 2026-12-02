# 26.10.2026 Charlotte Boys

# %% Import libraries
import pandas as pd
import liana as li
import muon as mu


# %% Parse snakemake object
if "snakemake" in locals():
    h5mu_input = snakemake.input["h5mu"]
    mask_csv = snakemake.input["mask"]
    model_output = snakemake.output["model_output"]
    scores_output = snakemake.output["scores_output"]
    scores_wide_output = snakemake.output["scores_wide_output"]
    loadings_output = snakemake.output["loadings_output"]
    nfactors = int(snakemake.params["nfactors"])
    apply_mask = bool(snakemake.params["apply_mask"])
else:
    h5mu_input = "results/ambient/adata_uncorrected.h5mu"
    mask_csv = "results/ambient/mask.csv"
    model_output = "results/ambient/mcfa/model~uncorrected~masked.h5ad"
    scores_output = "results/ambient/mcfa/scores~uncorrected~masked.csv"
    scores_wide_output = "results/ambient/mcfa/widescores~uncorrected~masked.csv"
    loadings_output = "results/ambient/mcfa/loadings~uncorrected~masked.csv"
    nfactors = 5
    apply_mask = True

# MCFA on the stored HVGs of each view (run_mofa.py, hvg), optionally minus the genes masked per
# view in mask_csv (ambient_mask.py), with the MOFA settings of the paper model

# %% Read mdata and mask
print("INFO: Loading assay")
mdata = mu.read_h5mu(h5mu_input)
mask = pd.read_csv(mask_csv)
mask = mask[mask["masked"]] if apply_mask else mask.iloc[0:0]

# %% Keep HVGs that are not masked in each view
for view in list(mdata.mod.keys()):
    adata = mdata.mod[view]
    if "highly_variable" not in adata.var:
        raise ValueError(f"Missing highly_variable column for view {view}")
    genes = adata.var_names.str.replace(f"^{view}:", "", regex=True)
    masked_genes = set(mask.loc[mask["view"] == view, "gene"])
    hvg_mask = adata.var["highly_variable"].astype(bool).to_numpy()
    missing = masked_genes - set(genes[hvg_mask])
    if missing:
        raise ValueError(f"{len(missing)} masked genes are not HVGs of view {view}: {sorted(missing)[:5]}")
    keep = hvg_mask & ~genes.isin(masked_genes)
    print(f"INFO: {view} keeping {keep.sum()}/{hvg_mask.sum()} HVGs after masking {len(masked_genes)}")
    mdata.mod[view] = adata[:, keep].copy()
mdata.update()

# %% Run mofa
print("INFO: Running MOFA")
mu.tl.mofa(
    mdata,
    groups_label=None,
    use_obs="union",
    convergence_mode="slow",
    n_factors=nfactors,
    seed=1337,
    outfile=model_output,
    use_var=None,
)

# %% Extract factor scores and loadings
print("INFO: Extracting MOFA factor scores and loadings")
factor_scores_obs = li.utils.get_factor_scores(mdata, obsm_key="X_mofa")
factor_scores_wide = factor_scores_obs.set_index("index").filter(like="Factor", axis=1)
factor_scores_long = (
    factor_scores_wide.rename_axis("Sample")
    .reset_index()
    .melt(id_vars=["Sample"], var_name="Factor", value_name="Score")
)

variable_loadings = li.utils.get_variable_loadings(mdata, varm_key="LFs", view_sep=":")
variable_loadings_long = pd.melt(
    variable_loadings,
    id_vars=["view", "variable"],
    var_name="Factor",
    value_name="Loading",
)

# %% Save factor scores and loadings
print("INFO: Saving MOFA factor scores and loadings")
factor_scores_long.to_csv(scores_output)
factor_scores_wide.to_csv(scores_wide_output)
variable_loadings_long.to_csv(loadings_output)
