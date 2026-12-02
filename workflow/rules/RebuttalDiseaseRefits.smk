# RebuttalDiseaseRefits: Factor 1 in five-factor MCFA refits on one disease plus the controls (R2-09),
# compared with the full model. Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md.
#
# Full model: the all-sample model fit on the union of the HVGs selected on all samples and on
# each disease plus controls (hvg_union in MCFA.smk; union~5~exclude-none). Its factors are
# renamed and sign-aligned to their one-to-one best match in the original model (hvg~5)
# (union_factor_mapping), so factor numbers follow the manuscript.
# Disease refits: one disease plus the controls, each on HVGs reselected on its own samples
# (hvgsub~5~exclude-{refit}_control). These HVGs are all part of the union, so every refit gene
# is also in the full model. The refits are matched to Factor 1 by compare_disease_refit_union
# (rebuttal.smk).
REFITS = ["MN", "IgAN", "FSGS", "DN", "TIN"]


# Similarity of every union all-sample factor to every original full-model factor: score r
# (shared samples) x loading r (shared view-variables, pooled over views)
rule union_full_factor_similarity:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        factors_obs=["results/MCFA/factors_obs~union~5~exclude-none.csv"],
        loadings=["results/MCFA/loadings~union~5~exclude-none.csv"],
        r2=["results/MCFA/r2_total~union~5~exclude-none.csv"]
    output:
        csv="results/rebuttal/disease_refits_union/full_factor_similarity.csv"
    params:
        refits=["union"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/refit_factor_similarity.R"


# Union all-sample factors renamed after their one-to-one best match among the original factors
rule union_factor_mapping:
    input:
        similarity=rules.union_full_factor_similarity.output.csv,
        scores="results/MCFA/scores~union~5~exclude-none.csv",
        loadings="results/MCFA/loadings~union~5~exclude-none.csv",
        r2="results/MCFA/r2_total~union~5~exclude-none.csv",
        factors_obs="results/MCFA/factors_obs~union~5~exclude-none.csv"
    output:
        mapping="results/rebuttal/disease_refits_union/full_model/factor_mapping.csv",
        scores="results/rebuttal/disease_refits_union/full_model/scores.csv",
        loadings="results/rebuttal/disease_refits_union/full_model/loadings.csv",
        r2="results/rebuttal/disease_refits_union/full_model/r2_total.csv",
        factors_obs="results/rebuttal/disease_refits_union/full_model/factors_obs.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/rebuttal/union_factor_mapping.py"


# Similarity of every refit factor to every full-model factor, as in the factor robustness figure
rule refit_factor_similarity:
    input:
        base_scores=rules.union_factor_mapping.output.scores,
        base_loadings=rules.union_factor_mapping.output.loadings,
        factors_obs=expand("results/MCFA/factors_obs~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS),
        loadings=expand("results/MCFA/loadings~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS),
        r2=expand("results/MCFA/r2_total~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS)
    output:
        csv="results/rebuttal/disease_refits_union/factor_similarity.csv"
    params:
        refits=REFITS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/refit_factor_similarity.R"


# Numbers for the R2-09 text: rank and best full-model match of every refit factor, and the matched
# factor's R² and loading r per view (panel d) with threshold summaries
rule refit_factor_summary:
    input:
        similarity=rules.refit_factor_similarity.output.csv,
        factors=expand("results/rebuttal/disease_refits_union/{refit}_control_factors.csv", refit=REFITS),
        loading_correlations=expand("results/rebuttal/disease_refits_union/{refit}_control_loading_correlations.csv",
                                    refit=REFITS),
        refit_r2=expand("results/MCFA/r2_total~hvgsub~5~exclude-{refit}_control.csv", refit=REFITS)
    output:
        matches="results/rebuttal/disease_refits_union/refit_factor_matches.csv",
        views="results/rebuttal/disease_refits_union/matched_factor_views.csv",
        views_summary="results/rebuttal/disease_refits_union/matched_factor_views_summary.csv"
    params:
        refits=REFITS,
        r2_thresholds=[10, 15, 20]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/refit_factor_summary.R"


# a-d are Supplementary Fig 26a-d (SupplementaryFigure26.smk), used by path in assemble


rule assemble:
    input:
        a="plots/figures/SupplementaryFigure26/SuppFig26a_factor_similarity.pdf",
        b="plots/figures/SupplementaryFigure26/SuppFig26b_factor1_scores.pdf",
        c="plots/figures/SupplementaryFigure26/SuppFig26c_refit_overview.pdf",
        d="plots/figures/SupplementaryFigure26/SuppFig26d_r2_vs_loading_r.pdf"
    output:
        plot="plots/figures/RebuttalDiseaseRefits/RebuttalDiseaseRefits.pdf"
    params:
        rows=[["a"], ["b"], ["c", "d"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
