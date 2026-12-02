# Preranked GSEA of the genes linked to aPT-open / PT-open DA peaks (da_linked_gene_sets.py) along a gene
# ranking: the PT Factor 1 loadings ("factor1") or the aPT vs PT pseudobulk DE t-statistic ("de").
# Each set is tested against all other ranked genes; genes linked to both directions are kept.
import decoupler as dc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

if "snakemake" in locals():
    gene_sets_csv = snakemake.input["gene_sets"]
    scores_csv = snakemake.input["scores"]
    out_csv = snakemake.output["csv"]
    plots = list(snakemake.output["plots"])
    ranking = snakemake.wildcards["ranking"]
    n_perm = int(snakemake.params["n_perm"])
    seed = int(snakemake.params["seed"])
else:
    ranking = "factor1"
    gene_sets_csv = "results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv"
    scores_csv = {"factor1": "results/MCFA/loadings~hvg~5.csv",
                  "de": "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"}[ranking]
    out_csv = f"results/ATAC/PT_aPT_DA_linked_genes/gsea_{ranking}.csv"
    plots = [f"plots/ATAC/PT_aPT_DA_linked_genes/gsea_{ranking}_promoter.pdf"]
    n_perm = 100_000
    seed = 42

DIRECTIONS = ["aPT-open", "PT-open"]
COLOURS = {"aPT-open": "#D55E00", "PT-open": "#0072B2"}
DEFINITIONS = {"promoter": "ArchR promoter peaks"}
RANKINGS = {
    "factor1": ("Loading", "Gene rank (PT Factor 1 loading)"),
    "de": ("t", "Gene rank (DE t, aPT vs PT)"),
}
score_label, rank_label = RANKINGS[ranking]
CM = 1 / 2.54
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 8, "pdf.fonttype": 42})

# Gene scores, ranked high to low
if ranking == "factor1":
    scores = pd.read_csv(scores_csv)
    scores = scores.loc[(scores["view"] == "PT") & (scores["Factor"] == "Factor1")].set_index("variable")["Loading"]
else:
    scores = pd.read_csv(scores_csv).set_index("gene")["t"]
scores = scores.sort_values(ascending=False, kind="stable")

sets = pd.read_csv(gene_sets_csv)
sets["ranked"] = sets["gene"].isin(scores.index)
sets_ranked = sets.loc[sets["ranked"]].copy()
sets_ranked["source"] = sets_ranked["definition"] + "|" + sets_ranked["direction"]

def running_sum(in_set):
    """Weighted (p = 1) GSEA running sum along the ranked scores, as in decoupler."""
    weights = np.abs(scores.to_numpy())
    hit = np.where(in_set, weights / weights[in_set].sum(), 0.0)
    miss = np.where(in_set, 0.0, 1.0 / (in_set.size - in_set.sum()))
    return np.cumsum(hit - miss)


# decoupler GSEA: one "sample" (the ranking) x genes
mat = pd.DataFrame([scores.to_numpy()], index=[ranking], columns=scores.index)
nes, pvals = dc.mt.gsea(
    mat, sets_ranked[["source", "gene"]].rename(columns={"gene": "target"}), times=n_perm, seed=seed
)

rows = []
curves = {}
for source, grp in sets_ranked.groupby("source", sort=False):
    definition, direction = source.split("|")
    in_set = scores.index.isin(grp["gene"])
    rs = running_sum(in_set)
    peak = int(np.argmax(np.abs(rs)))
    es = rs[peak]
    # Leading edge: set members before the peak (ES > 0) or after it (ES < 0)
    le_mask = in_set & ((np.arange(in_set.size) <= peak) if es > 0 else (np.arange(in_set.size) >= peak))
    curves[source] = (rs, in_set)
    rows.append({
        "definition": definition,
        "direction": direction,
        "n_genes": int((sets["definition"].eq(definition) & sets["direction"].eq(direction)).sum()),
        "n_ranked": int(in_set.sum()),
        "n_linked_to_both": int(grp["linked_to_both"].sum()),
        "median_score": float(scores[in_set].median()),
        "ES": es,
        # decoupler skips sets with fewer than 5 ranked genes
        "NES": float(nes.loc[ranking, source]) if source in nes.columns else np.nan,
        "gsea_p": float(pvals.loc[ranking, source]) if source in pvals.columns else np.nan,
        "n_permutations": n_perm,
        "leading_edge_n": int(le_mask.sum()),
        "leading_edge_genes": ";".join(scores.index[le_mask]),
        "set_vs_rest_mannwhitney_p": mannwhitneyu(scores[in_set], scores[~in_set]).pvalue,
    })
results = pd.DataFrame(rows)
results.insert(0, "ranking", ranking)
results.to_csv(out_csv, index=False)
print(results.drop(columns="leading_edge_genes").to_string())


def fmt_p(p):
    return f"P < {1 / n_perm:.0e}" if p == 0 else f"P = {p:.2g}"


def despine(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


# GSEA enrichment plot per definition, both directions overlaid (half page width)
x = np.arange(1, scores.size + 1)
for (definition, title), path in zip(DEFINITIONS.items(), plots):
    fig, axes = plt.subplots(
        4, 1, figsize=(8.3 * CM, 8.5 * CM), sharex=True, layout="constrained",
        gridspec_kw={"height_ratios": [3, 0.35, 0.35, 1.2]},
    )
    for i, direction in enumerate(DIRECTIONS):
        if f"{definition}|{direction}" not in curves:  # no linked gene in the ranking
            axes[1 + i].set_yticks([])
            axes[1 + i].set_ylabel(direction, rotation=0, ha="right", va="center")
            continue
        rs, in_set = curves[f"{definition}|{direction}"]
        r = results.loc[(results["definition"] == definition) & (results["direction"] == direction)].iloc[0]
        if np.isnan(r.NES):
            label = f"{direction} (n = {r.n_ranked}): too few genes to test"
        else:
            label = f"{direction} (n = {r.n_ranked}): NES {r.NES:.2f}, {fmt_p(r.gsea_p)}"
        axes[0].plot(x, rs, color=COLOURS[direction], lw=1, label=label)
        axes[1 + i].vlines(x[in_set], 0, 1, color=COLOURS[direction], lw=0.3)
        axes[1 + i].set_yticks([])
        axes[1 + i].set_ylabel(direction, rotation=0, ha="right", va="center")
    axes[0].axhline(0, color="grey", lw=0.5)
    axes[0].set_ylabel("Running ES")
    axes[0].set_title(title)
    axes[3].fill_between(x, scores.to_numpy(), color="grey", lw=0)
    axes[3].axhline(0, color="black", lw=0.5)
    axes[3].set_ylabel(score_label)
    axes[3].set_xlabel(rank_label)
    axes[3].set_xlim(1, scores.size)
    for ax in axes:
        despine(ax)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=1, frameon=False,
               handlelength=1)
    fig.savefig(path)
    plt.close(fig)
