# Figure 2: multicellular factors, their clinical associations, and the PT/aPT axis.
# Each panel has a *_data rule that writes source data to results/figures/Figure2/ and a plot rule
# that draws the panel from that CSV only.


# Fig 2b,c: MDS of samples on their MCFA factor scores (5-factor hvg model without Factor2),
# coloured by condition (b) and by baseline eGFR (c); one PDF and one source file for both
rule Fig2bc_mds_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv"
    output:
        csv="results/figures/Figure2/Fig2bc_mds.csv"
    params:
        exclude_factors=["Factor2"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2bc_mds_data.R"


rule Fig2bc_mds:
    input:
        csv=rules.Fig2bc_mds_data.output.csv
    output:
        plot="plots/figures/Figure2/Fig2bc_mds.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2bc_mds.R"


# Fig 2d: factor associations with continuous metadata (Pearson), categorical metadata (ANOVA F)
# and level2 CLR composition (Pearson); stars mark adjusted P < 0.05
rule Fig2d_associations_data:
    input:
        pearson="results/MCFA/metadata_pearson_correlations.csv",
        anova="results/MCFA/metadata_anova.csv",
        clr="results/MCFA/clr_pearson_correlations.csv"
    output:
        csv="results/figures/Figure2/Fig2d_associations.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2d_associations_data.R"


rule Fig2d_associations:
    input:
        csv=rules.Fig2d_associations_data.output.csv
    output:
        plot="plots/figures/Figure2/Fig2d_associations.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2d_associations.R"



# Binned alternative of Fig 2d, from published data only: age as the rank of the Supplementary Data 1 age group instead
# of the exact age (MCFA.smk metadata_associations_binned). Rebuilt by from_published in place of Fig 2d.
use rule Fig2d_associations_data as Fig2d_associations_binned_data with:
    input:
        pearson="results/MCFA/metadata_pearson_correlations_binned.csv",
        anova="results/MCFA/metadata_anova_binned.csv",
        clr="results/MCFA/clr_pearson_correlations_binned.csv"
    output:
        csv="results/figures/Figure2/Fig2d_associations_binned.csv"


use rule Fig2d_associations as Fig2d_associations_binned with:
    input:
        csv=rules.Fig2d_associations_binned_data.output.csv
    output:
        plot="plots/figures/Figure2/Fig2d_associations_binned.pdf"

# Fig 2e: pairwise scatter plots of baseline eGFR, Factor 1 score and log(aPT / PT) proportion
# with Pearson correlations
rule Fig2e_egfr_factor1_apt_pt_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        prop="results/composition/prop~level2~atlas.csv"
    output:
        csv="results/figures/Figure2/Fig2e_egfr_factor1_apt_pt.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2e_egfr_factor1_apt_pt_data.R"


rule Fig2e_egfr_factor1_apt_pt:
    input:
        csv=rules.Fig2e_egfr_factor1_apt_pt_data.output.csv
    output:
        plot="plots/figures/Figure2/Fig2e_egfr_factor1_apt_pt.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure2/fig2e_egfr_factor1_apt_pt.R"


# Fig 2f: motif enrichment in PT-open and aPT-open pseudobulk DA peaks against all tested peaks
# (ATAC.smk pt_apt_da_motif_enrichment); top 15 motifs per direction, legend as a separate PDF.
# Formerly RebuttalPeak2Gene f, which now uses these outputs by path. Both rules use the shared motif
# heatmap script: the data rule only selects the motifs and writes the CSV, the plot rule draws from it.
rule Fig2f_da_motifs_data:
    input:
        apt_rds="results/ATAC/PT_aPT_pseudobulk_DA_aPT_open_motif_enrichment.rds",
        pt_rds="results/ATAC/PT_aPT_pseudobulk_DA_PT_open_motif_enrichment.rds"
    output:
        csv="results/figures/Figure2/Fig2f_da_motifs.csv"
    params:
        top_n=15,
        min_peaks=0
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/2f_PT_aPT_da_motifs.R"


rule Fig2f_da_motifs:
    input:
        csv=rules.Fig2f_da_motifs_data.output.csv
    output:
        plot="plots/figures/Figure2/Fig2f_da_motifs.pdf",
        legend="plots/figures/Figure2/Fig2f_legend.pdf"
    params:
        row_mm=3.1,
        frame_cm=1.9,
        col_mm=5,
        legend_cm=1.6,
        width=2.8,
        title="All DA\npeaks",
        row_fontsize=7,
        legend_title="Enrichment\nvs tested peaks",
        palette="cividis"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/2f_PT_aPT_da_motifs.R"


rule all:
    input:
        rules.Fig2bc_mds.output.plot,
        rules.Fig2d_associations.output.plot,
        rules.Fig2e_egfr_factor1_apt_pt.output.plot,
        rules.Fig2f_da_motifs.output.plot


rule binned:
    input:
        rules.Fig2d_associations_binned.output.plot
