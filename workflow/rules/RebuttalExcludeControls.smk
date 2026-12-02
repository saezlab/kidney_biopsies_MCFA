# RebuttalExcludeControls: Factor 1 in the MCFA refit without controls compared with the full model.
# Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md.

# Match and orient the refit's Factor 1 to the full model (by |eGFR rho|, then score r)
rule compare_exclude_controls_factor1:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        exclude_factors_obs="results/MCFA/factors_obs~hvg~5~exclude-controls.csv",
        exclude_loadings="results/MCFA/loadings~hvg~5~exclude-controls.csv"
    output:
        check="results/rebuttal/exclude_controls/factor1_check.csv",
        loading_correlations="results/rebuttal/exclude_controls/loading_correlations.csv",
        score_pairs="results/rebuttal/exclude_controls/score_pairs.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/compare_mofa_sensitivity.R"


# a-d are Supplementary Fig 5a-d (SupplementaryFigure5.smk), used here by path


rule assemble:
    input:
        a="plots/figures/SupplementaryFigure5/SuppFig5a_factor1_egfr.pdf",
        b="plots/figures/SupplementaryFigure5/SuppFig5b_factor1_scores.pdf",
        c="plots/figures/SupplementaryFigure5/SuppFig5c_pt_loadings.pdf",
        d="plots/figures/SupplementaryFigure5/SuppFig5d_loading_r_per_view.pdf"
    output:
        plot="plots/figures/RebuttalExcludeControls/RebuttalExcludeControls.pdf"
    params:
        rows=[["a", "b"], ["c", "d"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
