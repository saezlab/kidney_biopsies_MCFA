rule tf_pathway_enrichment:
    """Run PROGENy and Collectri TF enrichment from DESeq2 results."""
    input:
        degs="data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt",
        progeny_prior=ancient("results/prior_knowledge/progeny.csv"),
        collectri_prior=ancient("results/prior_knowledge/collectri.csv")
    output:
        progeny="results/RelA_KO/progeny_pathways.csv",
        collectri="results/RelA_KO/collectri_TFs.csv"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/RelA_KO/tf_pathway_enrichment.py"


rule factor1_enrichment:
    """Run Factor1 TF enrichment and write CSV."""
    input:
        tmm="data/RelA_KO/post_TMM.txt",
        loadings="results/MCFA/loadings~hvg~5.csv"
    output:
        factor1_enrichment = "results/RelA_KO/factor1_enrichment.csv"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/RelA_KO/factor1_enrichment.py"


rule nfkb_candidates_in_ko:
    """Are candidate NF-kB-regulated aPT genes (PT/aPT peak-gene links) down in RelA KO?"""
    input:
        degs="data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt",
        peak_gene_table="results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz",
        de_csv="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
    output:
        csv="results/RelA_KO/nfkb_candidates_ko.csv",
        genes="results/RelA_KO/nfkb_candidates_ko_genes.csv",
        plot="plots/RelA_KO/nfkb_candidates_ko.pdf"
    params:
        # peak-gene link types to keep (link_type column of the peak-gene table): ArchR promoter only,
        # as in the R1-07 text
        link_types=["promoter"],
        n_perm=100000,
        seed=42
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/RelA_KO/nfkb_candidates_in_ko.py"
