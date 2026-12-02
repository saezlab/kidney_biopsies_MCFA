# Supplementary Figure 7: ambient RNA (formerly RebuttalAmbient1 a and RebuttalAmbient2 a-e). The SoupX-corrected and
# masked MCFA models and their matching to Factor 1 come from ambient.smk. Each panel has a *_data rule that writes
# source data to results/figures/SupplementaryFigure7/ and a plot rule that draws it from those CSVs only.
VIEWS = ["PT", "DCT", "PEC", "TAL", "CNT_PC", "IC", "Stromal", "EC", "Immune", "POD"]
MASK_MODELS = ["soupx~unmasked", "soupx~masked"]
SCATTER_VIEWS = ["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"]


# Supp Fig 7a: paper-model Factor 1 score vs SoupX contamination fraction (Pearson r, BH-adjusted P)
rule SuppFig7a_factor1_soupx_data:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        rho="results/rebuttal/soupx_rho_by_sample.csv",
        qc="results/rebuttal/other_factors/qc_pearson_correlations.csv"
    output:
        csv="results/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure7/suppfig7a_factor1_soupx_data.R"


rule SuppFig7a_factor1_soupx:
    input:
        csv=rules.SuppFig7a_factor1_soupx_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure7/suppfig7a_factor1_soupx.R"


# Supp Fig 7b, c, d, f source data (strict ambient mask on SoupX-corrected counts): b, genes kept and removed per
# view; c, masked vs unmasked Factor 1 score; d, masked Factor 1 vs eGFR; f, masked vs unmasked loadings per view
rule SuppFig7bcdf_mask_data:
    input:
        mask="results/ambient/mask.csv",
        checks=expand("results/ambient/compare/factor1_check~{model}.csv", model=MASK_MODELS),
        factors_obs=expand("results/ambient/mcfa/factors_obs~{model}.csv", model=MASK_MODELS),
        loadings=expand("results/ambient/mcfa/loadings~{model}.csv", model=MASK_MODELS)
    output:
        b_csv="results/figures/SupplementaryFigure7/SuppFig7b_mask_genes.csv",
        c_csv="results/figures/SupplementaryFigure7/SuppFig7c_masked_score.csv",
        d_csv="results/figures/SupplementaryFigure7/SuppFig7d_masked_egfr.csv",
        f_csv="results/figures/SupplementaryFigure7/SuppFig7f_masked_loadings.csv",
        summary="results/ambient/compare/mask_summary.csv"
    params:
        models=MASK_MODELS,
        views=VIEWS,
        scatter_views=SCATTER_VIEWS,
        n_label=3,
        n_label_scatter=2
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure7/suppfig7bcdf_mask_data.R"


# Supp Fig 7b: genes kept and removed by the mask per view, with the removed genes of largest |loading|;
# 7c: masked vs unmasked Factor 1 score; 7d: masked Factor 1 vs eGFR; 7f: masked vs unmasked Factor 1 loadings
# per view, removed genes below at their unmasked loading
rule SuppFig7bcdf_mask:
    input:
        b_csv=rules.SuppFig7bcdf_mask_data.output.b_csv,
        c_csv=rules.SuppFig7bcdf_mask_data.output.c_csv,
        d_csv=rules.SuppFig7bcdf_mask_data.output.d_csv,
        f_csv=rules.SuppFig7bcdf_mask_data.output.f_csv
    output:
        b="plots/figures/SupplementaryFigure7/SuppFig7b_mask_genes.pdf",
        c="plots/figures/SupplementaryFigure7/SuppFig7c_masked_score.pdf",
        d="plots/figures/SupplementaryFigure7/SuppFig7d_masked_egfr.pdf",
        f="plots/figures/SupplementaryFigure7/SuppFig7f_masked_loadings.pdf"
    params:
        views=VIEWS,
        scatter_views=SCATTER_VIEWS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure7/suppfig7bcdf_mask.R"


# Supp Fig 7e: top Factor 1 loadings of the masked model (SoupX + mask) in the views of Figure 3a, drawn as
# Figure 3a (shared dotplot script: the data rule selects the genes, the plot rule draws)
rule SuppFig7e_masked_top_loadings_data:
    input:
        loadings="results/ambient/mcfa/loadings~soupx~masked.csv",
        centering_means="results/ambient/mcfa/centering_means~soupx~masked.csv"
    output:
        csv="results/figures/SupplementaryFigure7/SuppFig7e_masked_top_loadings.csv"
    params:
        factor="Factor1",
        top_n_by_view={"PT": 20, "DCT": 10, "PEC": 10, "TAL": 10, "CNT_PC": 10, "Stromal": 10},
        centering_group="group1",
        views=SCATTER_VIEWS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/3a_plot_toploadings_dotplot.R"


rule SuppFig7e_masked_top_loadings:
    input:
        csv=rules.SuppFig7e_masked_top_loadings_data.output.csv
    output:
        pdf="plots/figures/SupplementaryFigure7/SuppFig7e_masked_top_loadings.pdf"
    params:
        views=SCATTER_VIEWS,
        panel_groups=[["PT"], ["DCT", "PEC"], ["TAL", "CNT_PC"], ["Stromal"]],
        rel_widths=[1.16, 1, 1, 0.88],
        width=17,
        height=7.5,
        font_size=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/3a_plot_toploadings_dotplot.R"


rule all:
    input:
        rules.SuppFig7a_factor1_soupx.output.plot,
        rules.SuppFig7bcdf_mask.output,
        rules.SuppFig7e_masked_top_loadings.output.pdf
