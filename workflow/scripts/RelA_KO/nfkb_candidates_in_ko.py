import decoupler as dc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

if "snakemake" in locals():
    degs_txt = snakemake.input["degs"]
    peak_gene_csv = snakemake.input["peak_gene_table"]
    de_csv = snakemake.input["de_csv"]
    out_csv = snakemake.output["csv"]
    genes_csv = snakemake.output["genes"]
    plot_pdf = snakemake.output["plot"]
    link_types = list(snakemake.params["link_types"])
    n_perm = int(snakemake.params["n_perm"])
    seed = int(snakemake.params["seed"])
else:
    degs_txt = "data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt"
    peak_gene_csv = "results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
    de_csv = "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
    out_csv = "results/RelA_KO/nfkb_candidates_ko.csv"
    genes_csv = "results/RelA_KO/nfkb_candidates_ko_genes.csv"
    plot_pdf = "plots/RelA_KO/nfkb_candidates_ko.pdf"
    link_types = ["promoter"]
    n_perm = 100_000
    seed = 42

# Are candidate NF-kB-regulated aPT genes lower in RelA knockout (EC_AB) than in
# non-targeting control cells (EC_AA)? Gene sets from the PT/aPT peak-gene table
# (links of aPT-open peaks to aPT-up genes, restricted to the link types in link_types):
#   nfkb_strict: NF-kB-motif peak, peak and gene log2FC >= 1 (the cutoffs of nfkb_candidates.csv,
#                which lists only the top 25 pairs)
#   nfkb_all:    NF-kB-motif peak, any significant peak and gene change
#   no_nfkb:     linked aPT-open peaks of aPT-up genes, none with an NF-kB motif
#   apt_up:      all aPT-up genes (snRNA-seq pseudobulk DE), for reference
# Each set is compared with all other genes tested in the KO (Mann-Whitney on the
# DESeq2 Wald statistic) and by preranked GSEA on the same statistic.
ko = pd.read_csv(degs_txt, sep="\t").dropna(subset=["stat"])
ko = ko.drop_duplicates("rowname").set_index("rowname")
stat = ko["stat"].sort_values(ascending=False, kind="stable")

table = pd.read_csv(peak_gene_csv)
# A link can carry several types ("promoter;tss"); keep it if any of them is requested
keep_type = table["link_type"].str.split(";").apply(lambda types: bool(set(types) & set(link_types)))
print(f"INFO: {keep_type.sum()} of {len(table)} peak-gene links have link type in {link_types}")
table = table.loc[keep_type]
linked = table.loc[table["direction"].eq("aPT-open") & table["gene_direction"].eq("aPT-up")]
has_nfkb = linked["nfkb_motifs"].fillna("").ne("")
nfkb_all = set(linked.loc[has_nfkb, "gene"])
strong = linked["peak_log2FC"].ge(1) & linked["gene_log2FC"].ge(1)
de = pd.read_csv(de_csv)
sets = {
    "nfkb_strict": set(linked.loc[has_nfkb & strong, "gene"]),
    "nfkb_all": nfkb_all,
    "no_nfkb": set(linked["gene"]) - nfkb_all,
    "apt_up": set(de.loc[de["direction"].eq("aPT-up"), "gene"]),
}

net = pd.concat([pd.DataFrame({"source": name, "target": sorted(genes & set(stat.index))})
                 for name, genes in sets.items()])
mat = pd.DataFrame([stat.to_numpy()], index=["RelA_KO"], columns=stat.index)
nes, pvals = dc.mt.gsea(mat, net, times=n_perm, seed=seed, tmin=5)

rows, genes_out = [], []
for name, genes in sets.items():
    in_set = stat.index.isin(list(genes))
    sub = ko.loc[stat.index[in_set]]
    rows.append({
        "gene_set": name,
        "n_genes": len(genes),
        "n_tested_in_ko": int(in_set.sum()),
        "median_stat": float(stat[in_set].median()),
        "median_stat_other": float(stat[~in_set].median()),
        "median_log2FC": float(sub["log2FoldChange"].median()),
        "frac_down": float((sub["log2FoldChange"] < 0).mean()),
        "n_down_padj05": int(((sub["log2FoldChange"] < 0) & (sub["padj"] < 0.05)).sum()),
        "n_up_padj05": int(((sub["log2FoldChange"] > 0) & (sub["padj"] < 0.05)).sum()),
        "mannwhitney_p": mannwhitneyu(stat[in_set], stat[~in_set]).pvalue,
        # NF-kB sets against linked aPT-up genes without an NF-kB motif (same programme, no motif)
        "mannwhitney_vs_no_nfkb_p": (mannwhitneyu(stat[in_set], stat[stat.index.isin(list(sets["no_nfkb"]))]).pvalue
                                     if name.startswith("nfkb") else np.nan),
        "NES": float(nes.loc["RelA_KO", name]),
        "gsea_p": float(pvals.loc["RelA_KO", name]),
        "n_permutations": n_perm,
    })
    genes_out.append(sub.reset_index().assign(gene_set=name)[
        ["gene_set", "rowname", "baseMean", "log2FoldChange", "stat", "padj"]].rename(columns={"rowname": "gene"}))
results = pd.DataFrame(rows)
results.to_csv(out_csv, index=False)
pd.concat(genes_out).to_csv(genes_csv, index=False)
print(results.to_string())

# Distribution of the KO Wald statistic per gene set against all other genes
CM = 1 / 2.54
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 8, "pdf.fonttype": 42})
labels = {"nfkb_strict": "NF-kB motif,\nlog2FC ≥ 1", "nfkb_all": "NF-kB motif,\nall", "no_nfkb": "No NF-kB\nmotif",
          "apt_up": "All aPT-up\ngenes", "other": "Other genes"}
data = [stat[stat.index.isin(list(sets[name]))].to_numpy() for name in sets] + [
    stat[~stat.index.isin(list(set().union(*sets.values())))].to_numpy()]
fig, ax = plt.subplots(figsize=(8.3 * CM, 6 * CM))
ax.boxplot(data, showfliers=False, widths=0.6, medianprops={"color": "black"})
ax.axhline(0, color="grey", lw=0.5, ls="--")
ax.set_xticks(range(1, len(data) + 1), [labels[k] for k in [*sets, "other"]])
ax.set_ylabel("RelA KO vs control (Wald statistic)")
for i, row in results.iterrows():
    p = "P < 1e-5" if row["gsea_p"] == 0 else f"P = {row['gsea_p']:.2g}"
    ax.text(i + 1, ax.get_ylim()[1], f"NES {row['NES']:.2f}\n{p}", ha="center", va="top", fontsize=8)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
fig.savefig(plot_pdf)
