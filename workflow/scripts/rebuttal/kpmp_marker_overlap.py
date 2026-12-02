if "snakemake" in locals():
    ours_csv = snakemake.input["ours_markers"]
    kpmp_csv = snakemake.input["kpmp_markers"]
    features_tsv = snakemake.input["features_tsv"]
    h5ad = snakemake.input["h5ad"]
    overlap_csv = snakemake.output["csv"]
else:
    ours_csv = "results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
    kpmp_csv = "data/external/KPMP_snRNA_celltype_2_markers.csv"
    features_tsv = "data/RNA/features.tsv.gz"
    h5ad = "data/external/KPMP/snRNA.h5ad"
    overlap_csv = "results/rebuttal/kpmp_v2/marker_overlap.csv"

# RebuttalPTKPMP d: overlap of the marker genes of our PT states (FindAllMarkers, level 2, each type against all
# other nuclei) with those of the KPMP v2 PT states (data/external/KPMP_snRNA_celltype_2_markers.csv, scanpy, each
# state against all other nuclei), both filtered to adjusted P < 0.05 and log2 fold change >= 0.5 (the KPMP table
# is pre-filtered at 0.5). Genes are matched by Ensembl ID (symbol -> ID from our Cell Ranger reference, unique
# symbols only); universe = IDs in both our reference and the KPMP v2 object; unmatched symbols are counted and
# dropped. One-sided Fisher exact test per pair, BH across all pairs.
import h5py
import numpy as np
import pandas as pd
from scipy import stats

OURS = {"PT": "PT", "aPT": "aPT", "dPT": "aPT2"}  # cluster label -> display label (dPT renamed aPT2)
KPMP = ["PT-S1", "PT-S2", "PT-S3", "aPT", "frPT", "dPT", "cycPT"]
MIN_LFC, MAX_PADJ = 0.5, 0.05

feat = pd.read_csv(features_tsv, sep="\t", header=None, usecols=[0, 1], names=["id", "symbol"])
unique_symbols = feat.symbol[~feat.symbol.duplicated(keep=False)]
sym_to_id = feat[feat.symbol.isin(unique_symbols)].set_index("symbol")["id"]
with h5py.File(h5ad, "r") as f:
    v2_ids = {x.decode() for x in f["var"]["_index"][:]}
universe = set(feat.id) & v2_ids
print(f"Universe: {len(universe)} Ensembl IDs (ours {feat.id.nunique()}, KPMP v2 {len(v2_ids)})")

ours = pd.read_csv(ours_csv)
kpmp = pd.read_csv(kpmp_csv)
ours = ours[ours.cluster.isin(OURS) & (ours.p_val_adj < MAX_PADJ) & (ours.avg_log2FC >= MIN_LFC)]
kpmp = kpmp[kpmp.source.isin(KPMP) & (kpmp.pvals_adj < MAX_PADJ) & (kpmp.logfoldchanges >= MIN_LFC)]


def id_set(symbols):
    ids = symbols.map(sym_to_id)
    kept = set(ids.dropna()) & universe
    return kept, int(ids.isna().sum()), int(ids.notna().sum()) - len(kept)


sets, rows_sets = {}, []
for c, label in OURS.items():
    s, unm, out = id_set(ours.loc[ours.cluster == c, "gene"])
    sets[("ours", label)] = s
    rows_sets.append(("ours", label, int((ours.cluster == c).sum()), unm, out, len(s)))
for st in KPMP:
    s, unm, out = id_set(kpmp.loc[kpmp.source == st, "target"])
    sets[("kpmp", st)] = s
    rows_sets.append(("kpmp", st, int((kpmp.source == st).sum()), unm, out, len(s)))
print(pd.DataFrame(rows_sets, columns=["dataset", "set", "markers", "symbol_unmatched", "outside_universe",
                                       "tested"]).to_string())

N = len(universe)
rows = []
for label in OURS.values():
    a_set = sets[("ours", label)]
    for st in KPMP:
        b_set = sets[("kpmp", st)]
        k = len(a_set & b_set)
        table = [[k, len(a_set) - k], [len(b_set) - k, N - len(a_set) - len(b_set) + k]]
        odds, p = stats.fisher_exact(table, alternative="greater")
        rows.append({"ours": label, "kpmp": st, "n_ours": len(a_set), "n_kpmp": len(b_set), "n_shared": k,
                     "universe": N, "jaccard": k / len(a_set | b_set), "odds_ratio": odds, "p_value": p})
ov = pd.DataFrame(rows)
p = ov.p_value.to_numpy()
order = np.argsort(p)
adj = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
ov.loc[ov.index[order], "p_adj"] = np.minimum(adj, 1)
ov["method"] = "one-sided Fisher exact test; Ensembl-ID universe shared by both datasets; BH across all pairs"
ov.to_csv(overlap_csv, index=False)
print(ov.drop(columns="method").round(4).to_string())
