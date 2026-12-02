# Genes of one MSigDB gene set (human), fetched through decoupler/OmniPath.
import decoupler as dc

if "snakemake" in locals():
    geneset = snakemake.params["geneset"]
    out_path = snakemake.output["csv"]
else:
    geneset = "GOCC_NUCLEAR_SPECK"
    out_path = "results/rebuttal/other_factors/go_nuclear_speck.csv"

msigdb = dc.op.resource("MSigDB", organism="human")
genes = msigdb.loc[msigdb["geneset"] == geneset, ["geneset", "genesymbol"]].drop_duplicates()
genes.rename(columns={"genesymbol": "gene"}).sort_values("gene").to_csv(out_path, index=False)
