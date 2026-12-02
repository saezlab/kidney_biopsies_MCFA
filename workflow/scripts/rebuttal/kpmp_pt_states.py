if "snakemake" in locals():
    h5ad = snakemake.input["h5ad"]
    qc_csv = snakemake.output["qc"]
    donors_csv = snakemake.output["donors"]
    states_csv = snakemake.output["egfr_states"]
else:
    h5ad = "data/external/KPMP/snRNA.h5ad"
    qc_csv = "results/rebuttal/kpmp_v2/qc.csv"
    donors_csv = "results/rebuttal/kpmp_v2/donors.csv"
    states_csv = "results/rebuttal/kpmp_v2/egfr_states.csv"

# RebuttalPTKPMP a-c and e-g: tables for the KPMP snRNA-seq atlas v2 (data/external/KPMP/snRNA.h5ad). Groups are
# KPMP SubclassLevel1, with the PT lineage split by SubclassLevel2 into PT (PT-S1, PT-S2, PT-S3), aPT, dPT, frPT
# and cycPT.
# - qc: box statistics of nCount_RNA, nFeature_RNA and percent.mt per group (quantile type 7, whiskers to the most
#   extreme value within 1.5 x IQR), as summarize_metadata.R.
# - donors: per donor, eGFR bin, nucleus counts and the aPT, frPT and dPT share of PT-lineage nuclei; donors with
#   an unknown or open eGFR bin (">60") or fewer than MIN_PT PT-lineage nuclei are excluded (reason listed).
# - egfr_states: two-sided Spearman between the eGFR bin and each state's share of PT-lineage nuclei, with all
#   bins from EGFR_TOP upwards grouped (KDIGO G1; rank value EGFR_TOP + 5) and the other bins at their midpoint;
#   BH across the three states.
import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

L1_COL, L2_COL = "SubclassLevel1", "SubclassLevel2"
EGFR_COL = "Baseline eGFR (ml/min/1.73m2) (Binned)"
CONDITION_COL = "ConditionCategory"
NOT_AVAILABLE = "Not available"
PT_GROUPS = {"PT-S1": "PT", "PT-S2": "PT", "PT-S3": "PT", "aPT": "aPT", "dPT": "dPT", "frPT": "frPT",
             "cycPT": "cycPT"}
ORDER = ["PT", "aPT", "dPT", "frPT", "cycPT", "DTL", "ATL", "TAL", "DCT", "CNT", "PC", "IC", "PapE", "POD",
         "PEC", "EC", "VSM/P", "FIB", "Lymphoid", "Myeloid", "Ad", "NEU"]
STATES = ["aPT", "frPT", "dPT"]
MIN_PT = 100
EGFR_TOP = 90
QC_METRICS = ["nCount_RNA", "nFeature_RNA", "percent.mt"]

adata = ad.read_h5ad(h5ad, backed="r")
obs = adata.obs.copy()
adata.file.close()

# Groups
l1 = obs[L1_COL].astype(str).to_numpy()
l2 = obs[L2_COL].astype(str).to_numpy()
pt = l1 == "PT"
group = np.where(pt, pd.Series(l2).map(PT_GROUPS).to_numpy(), l1)
codes = pd.Categorical(group, categories=ORDER).codes
print("Nuclei per group:", dict(zip(ORDER, np.bincount(codes, minlength=len(ORDER)).tolist())))

# QC box statistics
rows = []
for metric in QC_METRICS:
    values = obs[metric].to_numpy(dtype=float)
    for i, g in enumerate(ORDER):
        v = values[codes == i]
        v = v[np.isfinite(v)]
        q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
        lo, hi = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
        rows.append({"group": g, "metric": metric, "n": len(v), "missing": int((codes == i).sum()) - len(v),
                     "mean": v.mean(), "q1": q1, "median": med, "q3": q3,
                     "lower": v[v >= lo].min(), "upper": v[v <= hi].max()})
pd.DataFrame(rows).to_csv(qc_csv, index=False)

# Donor table
egfr = obs[EGFR_COL].astype(str).str.replace(" ml/min/1.73m2", "", regex=False).replace(NOT_AVAILABLE, "unknown")
o = pd.DataFrame({"donor_id": obs["donor_id"].astype(str).to_numpy(), "egfr_bin": egfr.to_numpy(), "pt": pt,
                  "disease_category": obs[CONDITION_COL].astype(str).to_numpy()})
for s in STATES:
    o[s] = l2 == s
donors = o.groupby("donor_id").agg(
    egfr_bin=("egfr_bin", "first"), disease_category=("disease_category", "first"), n_nuclei=("pt", "size"),
    n_pt=("pt", "sum"), **{f"n_{s.lower()}": (s, "sum") for s in STATES}).reset_index()
closed = donors.egfr_bin.str.fullmatch(r"\d+-\d+")
for s in STATES:
    donors[f"{s.lower()}_pct_of_pt"] = 100 * donors[f"n_{s.lower()}"] / donors.n_pt.where(donors.n_pt > 0)
low = donors.egfr_bin.where(closed).str.split("-").str[0].astype(float)
high = donors.egfr_bin.where(closed).str.split("-").str[1].astype(float)
top = low >= EGFR_TOP
donors["egfr_bin_grouped"] = np.where(top, f">={EGFR_TOP}", donors.egfr_bin)
donors["egfr_mid_grouped"] = np.where(top, EGFR_TOP + 5, (low + high + 1) / 2)
donors["exclusion"] = np.select([~closed, donors.n_pt < MIN_PT],
                                ["eGFR unknown or open bin", f"fewer than {MIN_PT} PT-lineage nuclei"], "")
donors["included"] = donors.exclusion == ""
print(f"{donors.included.sum()} of {len(donors)} donors included;",
      donors.loc[~donors.included, "exclusion"].value_counts().to_dict())
donors.to_csv(donors_csv, index=False)

# eGFR tests
d = donors[donors.included]
print("Grouped eGFR bins:", d.egfr_bin_grouped.value_counts().to_dict())
st = []
for s in STATES:
    col = f"{s.lower()}_pct_of_pt"
    rho, p = stats.spearmanr(d.egfr_mid_grouped, d[col])
    st.append({"state": s, "column": col, "n_donors": len(d), "n_bins": d.egfr_bin_grouped.nunique(), "rho": rho,
               "p_value": p})
st = pd.DataFrame(st)
pv = st.p_value.to_numpy()
order = np.argsort(pv)
adj = np.minimum.accumulate((pv[order] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
st.loc[st.index[order], "p_adj"] = np.minimum(adj, 1)
st["method"] = (f"Spearman between eGFR bin midpoint (bins >= {EGFR_TOP} grouped) and the state's share of PT-lineage "
                f"nuclei; two-sided; BH across the {len(STATES)} states; donors with a known closed eGFR bin and "
                f">= {MIN_PT} PT-lineage nuclei")
st.to_csv(states_csv, index=False)
print(st.drop(columns="method").to_string())
