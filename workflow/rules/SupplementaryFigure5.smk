# Supplementary Figure 5: Factor 1 in the MCFA refit without controls compared with the full model (formerly
# RebuttalExcludeControls). The refit and its matching to Factor 1 (compare_exclude_controls_factor1) stay in
# RebuttalExcludeControls.smk. One data rule writes the source data of the four panels to
# results/figures/SupplementaryFigure5/; one plot rule draws the four panels from those CSVs only.


# Supp Fig 5 source data: a, Factor 1 vs eGFR per model; b, Factor 1 scores between the models; c, PT Factor 1
# loadings between the models; d, loading r per view with Factor 1 R2 with controls
rule SuppFig5_exclude_controls_data:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5~exclude-controls.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        check="results/rebuttal/exclude_controls/factor1_check.csv",
        score_pairs="results/rebuttal/exclude_controls/score_pairs.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        loadings="results/MCFA/loadings~hvg~5~exclude-controls.csv",
        loading_correlations="results/rebuttal/exclude_controls/loading_correlations.csv",
        r2="results/MCFA/r2_total~hvg~5.csv"
    output:
        egfr_csv="results/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.csv",
        scores_csv="results/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.csv",
        loadings_csv="results/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.csv",
        views_csv="results/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.csv"
    params:
        view="PT"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure5/suppfig5_exclude_controls_data.R"


# Supp Fig 5a: Factor 1 vs eGFR with and without controls (Pearson r, controls coloured); 5b, c: Factor 1 scores
# and PT loadings between the two models; 5d: loading r per view, ordered by Factor 1 R2 with controls
rule SuppFig5_exclude_controls:
    input:
        egfr_csv=rules.SuppFig5_exclude_controls_data.output.egfr_csv,
        scores_csv=rules.SuppFig5_exclude_controls_data.output.scores_csv,
        loadings_csv=rules.SuppFig5_exclude_controls_data.output.loadings_csv,
        views_csv=rules.SuppFig5_exclude_controls_data.output.views_csv
    output:
        egfr_plot="plots/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.pdf",
        scores_plot="plots/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.pdf",
        loadings_plot="plots/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.pdf",
        views_plot="plots/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.pdf"
    params:
        view="PT"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure5/suppfig5_exclude_controls.R"


rule all:
    input:
        rules.SuppFig5_exclude_controls.output
