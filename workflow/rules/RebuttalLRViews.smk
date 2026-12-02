# RebuttalLRViews: Factor 1 in the MCFA model with L-R views compared with the full model.
# Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md.

# Match and orient the L-R model's Factor 1 to the full model (by |eGFR rho|, then score r)
rule compare_lr_views_factor1:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        exclude_factors_obs="results/MCFA/factors_obs~liana_hvg~5.csv",
        exclude_loadings="results/MCFA/loadings~liana_hvg~5.csv"
    output:
        check="results/rebuttal/lr_views/factor1_check.csv",
        loading_correlations="results/rebuttal/lr_views/loading_correlations.csv",
        score_pairs="results/rebuttal/lr_views/score_pairs.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/compare_mofa_sensitivity.R"


# a: Factor 1 versus eGFR with and without L-R views; b, c: score and PT loading agreement
# between the two models; d: loading r per shared view
rule plot_lr_views_factor1:
    input:
        factors_obs="results/MCFA/factors_obs~liana_hvg~5.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        check=rules.compare_lr_views_factor1.output.check,
        score_pairs=rules.compare_lr_views_factor1.output.score_pairs,
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        loadings="results/MCFA/loadings~liana_hvg~5.csv",
        loading_correlations=rules.compare_lr_views_factor1.output.loading_correlations,
        r2="results/MCFA/r2_total~hvg~5.csv"
    output:
        egfr_plot="plots/figures/RebuttalLRViews/a_factor1_egfr.pdf",
        scores_plot="plots/figures/RebuttalLRViews/b_factor1_scores.pdf",
        loadings_plot="plots/figures/RebuttalLRViews/c_view_loadings.pdf",
        views_plot="plots/figures/RebuttalLRViews/d_loading_r_per_view.pdf"
    params:
        view="PT"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/lr_views_factor1_summary.R"


rule assemble:
    input:
        a=rules.plot_lr_views_factor1.output.egfr_plot,
        b=rules.plot_lr_views_factor1.output.scores_plot,
        c=rules.plot_lr_views_factor1.output.loadings_plot,
        d=rules.plot_lr_views_factor1.output.views_plot
    output:
        plot="plots/figures/RebuttalLRViews/RebuttalLRViews.pdf"
    params:
        rows=[["a", "b"], ["c", "d"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
