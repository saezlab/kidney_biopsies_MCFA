# Supplementary Figure 26: Factor 1 in five-factor MCFA refits on one disease plus the controls (R2-09), compared with
# the full model on the union of HVGs (formerly RebuttalDiseaseRefits). The refits, the union full model and the
# matching of refit factors come from RebuttalDiseaseRefits.smk and rebuttal.smk. Each panel has a data rule that
# writes source data to results/figures/SupplementaryFigure26/ and a plot rule that draws it from those CSVs only.
REFITS = ["MN", "IgAN", "FSGS", "DN", "TIN"]
U = "results/rebuttal/disease_refits_union"


# Supp Fig 26c: loading r of the matched refit factor with full-model Factor 1 per view (rows) and refit (columns),
# with the full-model Factor 1 R2 per view as bars. The plot rule also writes the position of the heatmap body,
# which aligns panel d with it
rule SuppFig26c_refit_overview_data:
    input:
        r2=f"{U}/full_model/r2_total.csv",
        factors=expand(f"{U}/{{refit}}_control_factors.csv", refit=REFITS),
        loading_correlations=expand(f"{U}/{{refit}}_control_loading_correlations.csv", refit=REFITS)
    output:
        csv="results/figures/SupplementaryFigure26/SuppFig26c_refit_overview.csv"
    params:
        labels=REFITS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure26/suppfig26c_refit_overview_data.R"


rule SuppFig26c_refit_overview:
    input:
        csv=rules.SuppFig26c_refit_overview_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure26/SuppFig26c_refit_overview.pdf",
        layout=f"{U}/c_heatmap_body.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure26/suppfig26c_refit_overview.R"


# Supp Fig 26a, b, d source data: a, similarity of all refit factors to all full-model factors with the refit
# factors' mean R2; b, matched factor vs full-model Factor 1 scores; d, matched factor R2 vs loading r per view
rule SuppFig26abd_disease_refits_data:
    input:
        factors_obs=expand("results/MCFA/factors_obs~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS),
        factors=expand(f"{U}/{{refit}}_control_factors.csv", refit=REFITS),
        loading_correlations=expand(f"{U}/{{refit}}_control_loading_correlations.csv", refit=REFITS),
        base_factors_obs=f"{U}/full_model/factors_obs.csv",
        refit_r2=expand("results/MCFA/r2_total~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS),
        similarity=f"{U}/factor_similarity.csv"
    output:
        similarity_csv="results/figures/SupplementaryFigure26/SuppFig26a_factor_similarity.csv",
        scores_csv="results/figures/SupplementaryFigure26/SuppFig26b_factor1_scores.csv",
        r2_csv="results/figures/SupplementaryFigure26/SuppFig26d_r2_vs_loading_r.csv"
    params:
        refits=REFITS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure26/suppfig26abd_disease_refits_data.R"


# Supp Fig 26a: similarity (score r x loading r) of every refit factor to every full-model factor, one block per
# refit; 26b: matched factor vs full-model Factor 1 score per refit (drawn in one grid with a so the columns line
# up); 26d: matched factor R2 vs loading r per view and refit, aligned with the heatmap body of c
rule SuppFig26abd_disease_refits:
    input:
        similarity_csv=rules.SuppFig26abd_disease_refits_data.output.similarity_csv,
        scores_csv=rules.SuppFig26abd_disease_refits_data.output.scores_csv,
        r2_csv=rules.SuppFig26abd_disease_refits_data.output.r2_csv,
        c_layout=rules.SuppFig26c_refit_overview.output.layout
    output:
        similarity_plot="plots/figures/SupplementaryFigure26/SuppFig26a_factor_similarity.pdf",
        scores_plot="plots/figures/SupplementaryFigure26/SuppFig26b_factor1_scores.pdf",
        r2_scatter_plot="plots/figures/SupplementaryFigure26/SuppFig26d_r2_vs_loading_r.pdf"
    params:
        refits=REFITS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure26/suppfig26abd_disease_refits.R"


rule all:
    input:
        rules.SuppFig26abd_disease_refits.output,
        rules.SuppFig26c_refit_overview.output.plot
