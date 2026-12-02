# Extended Data Figure 6 (panels built in this repository): the RelA knockout response.
# Each panel has a *_data rule that writes source data to results/figures/ExtendedDataFigure6/ and a plot rule
# that draws the panel from that CSV only.


# ED Fig 6f: RelA KO vs non-targeting control bulk RNA-seq (DESeq2) volcano; up / down at adjusted P < 0.05 and
# |log2FC| > 0.5; RHEX, VCAM1 and RELA labelled (formerly RebuttalNFkB c)
rule EDFig6f_rela_ko_volcano_data:
    input:
        degs="data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt"
    output:
        csv="results/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure6/edfig6f_rela_ko_volcano_data.R"


rule EDFig6f_rela_ko_volcano:
    input:
        csv=rules.EDFig6f_rela_ko_volcano_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.pdf"
    params:
        label_genes=["RHEX", "VCAM1", "RELA"],
        fdr_max=0.05,
        log2fc_min=0.5,
        width=8.3,
        height=5.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure6/edfig6f_rela_ko_volcano.R"


# ED Fig 6g: GSEA running enrichment score of aPT-up genes linked to an aPT-open peak with an NF-kB family motif
# (RelA_KO.smk nfkb_candidates_in_ko, set nfkb_all) along the RelA KO vs control Wald statistic
# (formerly RebuttalNFkB d)
rule EDFig6g_rela_ko_gsea_data:
    input:
        degs="data/RelA_KO/DESEQ2.EC_AB.versus.EC_AA.txt",
        genes="results/RelA_KO/nfkb_candidates_ko_genes.csv",
        csv="results/RelA_KO/nfkb_candidates_ko.csv"
    output:
        csv="results/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.csv"
    params:
        gene_sets=["nfkb_all"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure6/edfig6g_rela_ko_gsea_data.R"


rule EDFig6g_rela_ko_gsea:
    input:
        csv=rules.EDFig6g_rela_ko_gsea_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.pdf"
    params:
        gene_sets=["nfkb_all"],
        gene_set_labels=["NF-kB motif"],
        width=8.3,
        height=5.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure6/edfig6g_rela_ko_gsea.R"


rule all:
    input:
        rules.EDFig6f_rela_ko_volcano.output.plot,
        rules.EDFig6g_rela_ko_gsea.output.plot
