# Supplementary Figure 4: interpretation of Factors 2-5 (formerly RebuttalOtherFactors). Upstream tables (soup
# profile, nuclei QC, QC associations, gene classes) come from RebuttalOtherFactors.smk. Each panel has a *_data rule
# that writes source data to results/figures/SupplementaryFigure4/ and a plot rule that draws it from that CSV only.
FACTOR3_VIEWS = ["Immune", "EC", "POD", "Stromal"]
ANATOMICAL_VIEWS = ["POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune"]


module ExtendedDataFigure2:
    snakefile: "ExtendedDataFigure2.smk"
    config: config


# Supp Fig 4a: factor scores per condition, one panel per factor
rule SuppFig4a_factor_scores_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4a_factor_scores.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4a_factor_scores_data.R"


rule SuppFig4a_factor_scores:
    input:
        csv=rules.SuppFig4a_factor_scores_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4a_factor_scores.pdf"
    params:
        width=6.5,
        height=9.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4a_factor_scores.R"


# Supp Fig 4b: factor associations with clinical metadata and composition (the MCFA association tables, as Fig 2d)
# and with nuclei-level QC and SoupX rho; * = BH-adjusted P < 0.05
rule SuppFig4b_associations_data:
    input:
        pearson="results/MCFA/metadata_pearson_correlations.csv",
        anova="results/MCFA/metadata_anova.csv",
        clr="results/MCFA/clr_pearson_correlations.csv",
        qc="results/rebuttal/other_factors/qc_pearson_correlations.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4b_associations.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4b_associations_data.R"


rule SuppFig4b_associations:
    input:
        csv=rules.SuppFig4b_associations_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4b_associations.pdf"
    params:
        width=10.3,
        height=9.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4b_associations.R"


# Supp Fig 4c: similarity of each factor to the factors of 3- to 30-factor models; the ED Fig 2d source data,
# drawn in the 28 Oct 2026 layout (Arial 7 pt, 17 x 2.3 cm)
use rule EDFig2d_factor_robustness_data from ExtendedDataFigure2 as SuppFig4c_factor_robustness_data with:
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4c_factor_robustness.csv"


rule SuppFig4c_factor_robustness:
    input:
        csv="results/figures/SupplementaryFigure4/SuppFig4c_factor_robustness.csv"
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4c_factor_robustness.pdf"
    params:
        row_mm=2.5,
        width=17,
        height=2.3
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4c_factor_robustness.R"


# Supp Fig 4d: Factor 2 score versus the variance it explains per sample (mean over views); K68 labelled
rule SuppFig4d_factor2_r2_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        r2="results/MCFA/r2_by_sample~hvg~5.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.csv"
    params:
        factor="Factor2"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4d_factor2_r2_data.R"


rule SuppFig4d_factor2_r2:
    input:
        csv=rules.SuppFig4d_factor2_r2_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.pdf"
    params:
        factor="Factor2",
        label_samples=["K68"],
        aspect_ratio=1,
        width=4,
        height=5.2
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4d_factor2_r2.R"


# Supp Fig 4e: Factor 3 loadings versus mean SoupX soup fraction by level-1 marker status (Immune, EC, POD, Stromal);
# labelled: LRP2 (PT marker, contamination) and each view's own marker
rule SuppFig4e_factor3_soup_data:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        soup="results/rebuttal/other_factors/soup_profile.csv",
        markers="results/seurat/subset_high_quality/markers/findallmarkers_level1.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.csv"
    params:
        factor="Factor3",
        views=FACTOR3_VIEWS,
        contamination_gene="LRP2",
        view_markers={"Immune": "PTPRC", "EC": "CD34", "POD": "DDN", "Stromal": "C7"}
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4e_factor3_soup_data.R"


rule SuppFig4e_factor3_soup:
    input:
        csv=rules.SuppFig4e_factor3_soup_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.pdf"
    params:
        factor="Factor3",
        views=FACTOR3_VIEWS,
        ncol=4,
        aspect_ratio=1,
        width=12.8,
        height=5.2
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4e_factor3_soup.R"


# Supp Fig 4f: Factor 4 score versus median UMIs per nucleus (Pearson r, BH-adjusted P over the QC metrics)
rule SuppFig4f_factor4_umi_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        extra="results/rebuttal/other_factors/nuclei_qc_by_sample.csv",
        stats="results/rebuttal/other_factors/qc_pearson_correlations.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.csv"
    params:
        factor="Factor4",
        x="median_umi_per_nucleus"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4f_factor4_umi_data.R"


rule SuppFig4f_factor4_umi:
    input:
        csv=rules.SuppFig4f_factor4_umi_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.pdf"
    params:
        factor="Factor4",
        x_label="Median UMIs\nper nucleus",
        x_breaks=[2000, 4000, 6000],
        aspect_ratio=1,
        width=3.9,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4f_factor4_umi.R"


# Supp Fig 4g: Factor 4 loadings shared across views (top 5 positive and negative by mean loading, >= 5 views), dot
# plot with gene class
rule SuppFig4g_factor4_loadings_data:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        centering_means="results/MCFA/centering_means~hvg~5.csv",
        classes="results/rebuttal/other_factors/gene_classes.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.csv"
    params:
        factor="Factor4",
        views=ANATOMICAL_VIEWS,
        top_n=5,
        min_views=5,
        centering_group="group1"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4g_factor4_loadings_data.R"


rule SuppFig4g_factor4_loadings:
    input:
        csv=rules.SuppFig4g_factor4_loadings_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.pdf"
    params:
        factor="Factor4",
        views=ANATOMICAL_VIEWS,
        width=8,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4g_factor4_loadings.R"


# Supp Fig 4h: Factor 5 loadings of selected genes in every view
rule SuppFig4h_factor5_loadings_data:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        centering_means="results/MCFA/centering_means~hvg~5.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.csv"
    params:
        factor="Factor5",
        genes=["HIF1A", "OSMR", "DDN", "CDH1", "SLC5A12", "UMOD", "LHX1", "SCNN1G", "SLC4A1", "CD34", "C7",
               "PTPRC"],
        views=ANATOMICAL_VIEWS,
        centering_group="group1"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4h_factor5_loadings_data.R"


rule SuppFig4h_factor5_loadings:
    input:
        csv=rules.SuppFig4h_factor5_loadings_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.pdf"
    params:
        factor="Factor5",
        views=ANATOMICAL_VIEWS,
        width=4.7,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure4/suppfig4h_factor5_loadings.R"


# Binned alternative of Supp Fig 4b, from published data only: age as the rank of the Supplementary Data 1 age group
# instead of the exact age. Rebuilt by from_published in place of Supp Fig 4b.
use rule SuppFig4b_associations_data as SuppFig4b_associations_binned_data with:
    input:
        pearson="results/MCFA/metadata_pearson_correlations_binned.csv",
        anova="results/MCFA/metadata_anova_binned.csv",
        clr="results/MCFA/clr_pearson_correlations_binned.csv",
        qc="results/rebuttal/other_factors/qc_pearson_correlations.csv"
    output:
        csv="results/figures/SupplementaryFigure4/SuppFig4b_associations_binned.csv"


use rule SuppFig4b_associations as SuppFig4b_associations_binned with:
    input:
        csv=rules.SuppFig4b_associations_binned_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure4/SuppFig4b_associations_binned.pdf"


rule all:
    input:
        rules.SuppFig4a_factor_scores.output.plot,
        rules.SuppFig4b_associations.output.plot,
        rules.SuppFig4c_factor_robustness.output.plot,
        rules.SuppFig4d_factor2_r2.output.plot,
        rules.SuppFig4e_factor3_soup.output.plot,
        rules.SuppFig4f_factor4_umi.output.plot,
        rules.SuppFig4g_factor4_loadings.output.plot,
        rules.SuppFig4h_factor5_loadings.output.plot


rule binned:
    input:
        rules.SuppFig4b_associations_binned.output.plot
