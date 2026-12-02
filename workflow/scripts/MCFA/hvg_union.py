# Union of the HVGs selected on several sample sets, per view (R2-09). For each sample set
# (all samples, and each per-disease refit = one disease plus the controls), HVGs are selected
# with scanpy defaults on the log-normalised pseudobulk of that set, as in
# run_mofa_sensitivity.py (hvgsub). The union per view is the feature set of the all-sample model
# fit with hvg = "union", the full model of RebuttalDiseaseRefits; each disease refit keeps its
# own HVGs (hvgsub), which are all part of the union.

import pandas as pd
import scanpy as sc
import muon as mu

if "snakemake" in locals():
    h5mu_input = snakemake.input["h5mu"]
    out_csv = snakemake.output["csv"]
    exclusions = dict(snakemake.params["exclusions"])
else:
    import yaml
    h5mu_input = "results/MCFA/adata.h5mu"
    out_csv = "results/MCFA/hvg_union.csv"
    with open("config/config.yaml") as fh:
        all_exclusions = yaml.safe_load(fh)["mofa_sensitivity_exclusions"]
    exclusions = {k: all_exclusions[k] for k in
                  ["none", "MN_control", "IgAN_control", "FSGS_control", "DN_control", "TIN_control"]}

mdata = mu.read_h5mu(h5mu_input)
views = list(mdata.mod.keys())


def gene_names(adata, view):
    names = pd.Index(adata.var_names.astype(str))
    prefix = f"{view}:"
    if names.str.startswith(prefix).all():
        names = names.str.slice(len(prefix))
    if names.duplicated().any():
        raise ValueError(f"{view}: duplicated gene names")
    return names


# Recalculating on all samples must reproduce the stored HVGs of the full model
for view in views:
    adata = mdata.mod[view].copy()
    sc.pp.highly_variable_genes(adata)
    n_diff = (adata.var["highly_variable"] != mdata.mod[view].var["highly_variable"]).sum()
    if n_diff > 0:
        raise ValueError(f"HVG reselection on all samples differs from stored HVGs in {view} ({n_diff} genes)")
print("INFO: HVG reselection on all samples reproduces the stored HVGs")

tables = []
for set_name, excluded in exclusions.items():
    excluded = set(map(str, excluded))
    for view in views:
        adata = mdata.mod[view]
        keep = ~adata.obs_names.astype(str).isin(excluded)
        sub = adata[keep, :].copy()
        if sub.n_obs < 2:
            raise ValueError(f"{set_name} {view}: fewer than 2 samples, HVGs cannot be selected")
        sc.pp.highly_variable_genes(sub)
        hvg = sub.var["highly_variable"].astype(bool).to_numpy()
        if hvg.sum() == 0:
            raise ValueError(f"{set_name} {view}: no HVGs selected")
        print(f"INFO: {set_name} {view}: {sub.n_obs} samples, {hvg.sum()}/{sub.n_vars} HVGs")
        tables.append(pd.DataFrame({"set": set_name, "view": view,
                                    "variable": gene_names(sub, view)[hvg]}))

long = pd.concat(tables, ignore_index=True)
if long.duplicated(["set", "view", "variable"]).any():
    raise ValueError("Duplicated set/view/variable rows")
wide = (long.assign(selected=True)
        .pivot_table(index=["view", "variable"], columns="set", values="selected",
                     aggfunc="any", fill_value=False)
        .reindex(columns=list(exclusions.keys()))
        .reset_index())
wide.columns.name = None
wide.to_csv(out_csv, index=False)

summary = long.groupby(["view", "set"]).size().unstack()[list(exclusions.keys())]
summary["union"] = wide.groupby("view").size()
print("INFO: HVGs per view and sample set, and their union")
print(summary.to_string())
