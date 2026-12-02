# Figure 5: pathways and TFs of Factor 1, and the RelA knockout.
# Each panel has a *_data rule that writes source data to results/figures/Figure5/ and a plot rule
# that draws the panel from that CSV only.


# Fig 5a-c: Factor 1 enrichments per view: Hallmark gene sets (preranked GSEA, NES), PROGENy pathways
# and CollecTRI TFs (ULM activities); * = adjusted P < 0.05, grey = not tested. One PDF and one
# source file for the three heatmaps
rule Fig5abc_enrichments_data:
    input:
        collectri="results/MCFA/acts_collectri.csv",
        progeny="results/MCFA/acts_progeny.csv",
        hallmark="results/MCFA/hallmark_gsea_Factor1.csv",
        loadings="results/MCFA/loadings~hvg~5.csv",
        collectri_net=ancient("results/prior_knowledge/collectri.csv")
    output:
        csv="results/figures/Figure5/Fig5abc_enrichments.csv"
    params:
        factor="Factor1",
        views=["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5abc_enrichments_data.R"


rule Fig5abc_enrichments:
    input:
        csv=rules.Fig5abc_enrichments_data.output.csv
    output:
        pdf="plots/figures/Figure5/Fig5abc_enrichments.pdf",
        png="plots/figures/Figure5/Fig5abc_enrichments.png"
    params:
        views=["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5abc_enrichments.R"


# Fig 5g: Factor 1 PT enrichment score in RelA KO vs non-targeting control bulk RNA-seq after injury
# (boxplot with replicates, two-sided Welch t-test)
rule Fig5g_rela_factor1_score_data:
    input:
        enrichment="results/RelA_KO/factor1_enrichment.csv"
    output:
        csv="results/figures/Figure5/Fig5g_rela_factor1_score.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5g_rela_factor1_score_data.R"


rule Fig5g_rela_factor1_score:
    input:
        csv=rules.Fig5g_rela_factor1_score_data.output.csv
    output:
        pdf="plots/figures/Figure5/Fig5g_rela_factor1_score.pdf",
        png="plots/figures/Figure5/Fig5g_rela_factor1_score.png"
    params:
        y_label="Factor 1 PT Enrichment Score"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5g_rela_factor1_score.R"


# Fig 5i: PROGENy pathway activities, RelA KO vs control after injury (bulk RNA-seq); * = adjusted P < 0.05
rule Fig5i_rela_progeny_data:
    input:
        pathways="results/RelA_KO/progeny_pathways.csv"
    output:
        csv="results/figures/Figure5/Fig5i_rela_progeny.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5i_rela_progeny_data.R"


rule Fig5i_rela_progeny:
    input:
        csv=rules.Fig5i_rela_progeny_data.output.csv
    output:
        pdf="plots/figures/Figure5/Fig5i_rela_progeny.pdf",
        png="plots/figures/Figure5/Fig5i_rela_progeny.png"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5i_rela_progeny.R"


# Fig 5j: CollecTRI TF activities in PT, Factor 1 (MCFA) vs RelA KO (bulk RNA-seq), coloured by which
# comparison has adjusted P < 0.05
rule Fig5j_rela_tfs_data:
    input:
        rela_tfs="results/RelA_KO/collectri_TFs.csv",
        factor_tfs="results/MCFA/acts_collectri.csv"
    output:
        csv="results/figures/Figure5/Fig5j_rela_tfs.csv"
    params:
        view="PT",
        factor_label="Factor 1"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5j_rela_tfs_data.R"


rule Fig5j_rela_tfs:
    input:
        csv=rules.Fig5j_rela_tfs_data.output.csv
    output:
        pdf="plots/figures/Figure5/Fig5j_rela_tfs.pdf",
        png="plots/figures/Figure5/Fig5j_rela_tfs.png"
    params:
        view="PT",
        factor_label="Factor 1"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure5/fig5j_rela_tfs.R"


rule all:
    input:
        rules.Fig5abc_enrichments.output.pdf,
        rules.Fig5g_rela_factor1_score.output.pdf,
        rules.Fig5i_rela_progeny.output.pdf,
        rules.Fig5j_rela_tfs.output.pdf
