# R2-09: name the factors of the all-sample union-HVG model ("full model" of the union refits)
# after the original full model (hvg~5). Each union factor is matched to the original factor
# with the highest |similarity| (score r x pooled loading r, refit_factor_similarity); the match
# must be one-to-one and mutual. The union factor is then renamed to its original factor and
# sign-aligned so that its score r with that factor is positive. Renamed copies of the union
# model's scores, loadings, R² and factors_obs are written for use as the base of the refits.

import numpy as np
import pandas as pd

if "snakemake" in locals():
    similarity_csv = snakemake.input["similarity"]
    scores_csv = snakemake.input["scores"]
    loadings_csv = snakemake.input["loadings"]
    r2_csv = snakemake.input["r2"]
    factors_obs_csv = snakemake.input["factors_obs"]
    mapping_out = snakemake.output["mapping"]
    scores_out = snakemake.output["scores"]
    loadings_out = snakemake.output["loadings"]
    r2_out = snakemake.output["r2"]
    factors_obs_out = snakemake.output["factors_obs"]
else:
    similarity_csv = "results/rebuttal/disease_refits_union/full_factor_similarity.csv"
    scores_csv = "results/MCFA/scores~union~5~exclude-none.csv"
    loadings_csv = "results/MCFA/loadings~union~5~exclude-none.csv"
    r2_csv = "results/MCFA/r2_total~union~5~exclude-none.csv"
    factors_obs_csv = "results/MCFA/factors_obs~union~5~exclude-none.csv"
    out_dir = "results/rebuttal/disease_refits_union/full_model"
    mapping_out = f"{out_dir}/factor_mapping.csv"
    scores_out = f"{out_dir}/scores.csv"
    loadings_out = f"{out_dir}/loadings.csv"
    r2_out = f"{out_dir}/r2_total.csv"
    factors_obs_out = f"{out_dir}/factors_obs.csv"

sim = pd.read_csv(similarity_csv)
mat = sim.pivot(index="base_factor", columns="refit_factor", values="similarity")

abs_mat = mat.abs()
best_base = abs_mat.idxmax(axis=0)   # for each union factor, its best original factor

rows = []
for union_factor, base_factor in best_base.items():
    pair = sim[(sim.base_factor == base_factor) & (sim.refit_factor == union_factor)].iloc[0]
    off = abs_mat.loc[base_factor].drop(union_factor).max()
    rows.append({"union_factor": union_factor, "factor": base_factor, "sign": int(np.sign(pair.score_r)),
                 "similarity": pair.similarity, "score_r": pair.score_r, "loading_r": pair.loading_r,
                 "max_abs_other_similarity": off})
mapping = pd.DataFrame(rows).sort_values("factor")
mapping.to_csv(mapping_out, index=False)
print("INFO: union factor -> original factor")
print(mapping.to_string(index=False))
rename = dict(zip(mapping.union_factor, mapping.factor))
sign = dict(zip(mapping.union_factor, mapping.sign))


def relabel_long(df, value_col):
    out = df.copy()
    if value_col is not None:
        out[value_col] = out[value_col] * out.Factor.map(lambda f: sign.get(f, 1))
    out["Factor"] = out.Factor.map(lambda f: rename.get(f, f))
    return out


scores = pd.read_csv(scores_csv, index_col=0)
relabel_long(scores, "Score").to_csv(scores_out)
loadings = pd.read_csv(loadings_csv, index_col=0)
relabel_long(loadings, "Loading").to_csv(loadings_out)
r2 = pd.read_csv(r2_csv)
# "All" is the total R² over all factors and keeps its name
relabel_long(r2, None).to_csv(r2_out, index=False)

obs = pd.read_csv(factors_obs_csv)
for union_factor in rename:
    obs[union_factor] = obs[union_factor] * sign[union_factor]
obs = obs.rename(columns=rename)
obs.to_csv(factors_obs_out, index=False)
print(f"INFO: wrote renamed scores ({len(scores)}), loadings ({len(loadings)}), R² ({len(r2)}), "
      f"factors_obs ({len(obs)}) rows")
