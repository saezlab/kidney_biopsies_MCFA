# Supplementary Figure 6: biopsy age (formerly RebuttalBiopsyAge, layout without the snATAC-seq panel).
# Each panel has *_data rule(s) that write source data to results/figures/SupplementaryFigure6/ and a plot rule that
# draws the panel from those CSVs only. The biopsy-age tests and refits come from biopsy_age.smk.


module SupplementaryFigure2:
    snakefile: "SupplementaryFigure2.smk"
    config: config


# Supp Fig 6a: snRNA-seq library quality per sample against biopsy age; the same panel as Supplementary Fig 2c,
# imported here with this figure's output paths
use rule SuppFig2c_rna_qc_biopsy_age_data from SupplementaryFigure2 as SuppFig6a_rna_qc_biopsy_age_data with:
    output:
        source="results/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age.csv"


use rule SuppFig2c_rna_qc_biopsy_age from SupplementaryFigure2 as SuppFig6a_rna_qc_biopsy_age with:
    input:
        source="results/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age.csv"
    output:
        plot="plots/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age.pdf"


# Supp Fig 6b: Factor 1 score versus biopsy age in the full model and the refit on biopsies < 10 years, controls
# coloured; Spearman rho for all samples and disease biopsies only
rule SuppFig6b_factor1_biopsy_age_data:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin.csv",
        stats="results/biopsy_age/factor_age_spearman.csv",
        stats_disease="results/biopsy_age/factor_age_spearman_disease_only.csv",
        score_pairs=["results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv"],
        refit_stats=["results/biopsy_age/mofa_sensitivity_ge10_factor1_age_spearman.csv"]
    output:
        csv="results/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.csv"
    params:
        refit_titles=["Refit, biopsies < 10 years"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure6/suppfig6b_factor1_biopsy_age_data.R"


rule SuppFig6b_factor1_biopsy_age:
    input:
        csv=rules.SuppFig6b_factor1_biopsy_age_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure6/suppfig6b_factor1_biopsy_age.R"


# Supp Fig 6c: Factor 1 in the refit on biopsies < 10 years: vs eGFR, scores and PT loadings against the full
# model, and loading r per view; one source CSV per component
rule SuppFig6c_refit_under10_data:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5~exclude-ge10.csv",
        check="results/biopsy_age/mofa_sensitivity_ge10_factor1_check.csv",
        score_pairs="results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        loadings="results/MCFA/loadings~hvg~5~exclude-ge10.csv",
        loading_correlations="results/biopsy_age/mofa_sensitivity_ge10_loading_correlations.csv",
        r2="results/MCFA/r2_total~hvg~5.csv"
    output:
        egfr_csv="results/figures/SupplementaryFigure6/SuppFig6c_refit_egfr.csv",
        scores_csv="results/figures/SupplementaryFigure6/SuppFig6c_refit_scores.csv",
        loadings_csv="results/figures/SupplementaryFigure6/SuppFig6c_refit_pt_loadings.csv",
        views_csv="results/figures/SupplementaryFigure6/SuppFig6c_refit_loading_r_per_view.csv"
    params:
        view="PT"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure6/suppfig6c_refit_under10_data.R"


rule SuppFig6c_refit_under10:
    input:
        egfr_csv=rules.SuppFig6c_refit_under10_data.output.egfr_csv,
        scores_csv=rules.SuppFig6c_refit_under10_data.output.scores_csv,
        loadings_csv=rules.SuppFig6c_refit_under10_data.output.loadings_csv,
        views_csv=rules.SuppFig6c_refit_under10_data.output.views_csv
    output:
        plot="plots/figures/SupplementaryFigure6/SuppFig6c_refit_under10.pdf"
    params:
        view="PT"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure6/suppfig6c_refit_under10.R"


# Binned alternatives of Supp Fig 6a and 6b, from published data only: biopsy age in 5-year bins (Spearman on the bin
# rank), boxplots per bin. Rebuilt by from_published in place of 6a and 6b, which need the exact biopsy age. 6c does
# not use biopsy age beyond the configured ge10 sample list and has no binned version.
use rule SuppFig2c_rna_qc_biopsy_age_binned_data from SupplementaryFigure2 as SuppFig6a_rna_qc_biopsy_age_binned_data with:
    output:
        source="results/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age_binned.csv"


use rule SuppFig2c_rna_qc_biopsy_age_binned from SupplementaryFigure2 as SuppFig6a_rna_qc_biopsy_age_binned with:
    input:
        source="results/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age_binned.csv"
    output:
        plot="plots/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age_binned.pdf"


use rule SuppFig6b_factor1_biopsy_age_data as SuppFig6b_factor1_biopsy_age_binned_data with:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin_binned.csv",
        stats="results/biopsy_age/factor_age_spearman_binned.csv",
        stats_disease="results/biopsy_age/factor_age_spearman_disease_only_binned.csv",
        score_pairs=["results/biopsy_age/mofa_sensitivity_ge10_score_pairs.csv"],
        refit_stats=["results/biopsy_age/mofa_sensitivity_ge10_factor1_age_spearman_binned.csv"]
    output:
        csv="results/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age_binned.csv"
    params:
        refit_titles=["Refit, biopsies < 10 years"],
        age_column="biopsy_age_bin_rank"


use rule SuppFig6b_factor1_biopsy_age as SuppFig6b_factor1_biopsy_age_binned with:
    input:
        csv=rules.SuppFig6b_factor1_biopsy_age_binned_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age_binned.pdf"


rule all:
    input:
        "plots/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age.pdf",
        rules.SuppFig6b_factor1_biopsy_age.output.plot,
        rules.SuppFig6c_refit_under10.output.plot


rule binned:
    input:
        "plots/figures/SupplementaryFigure6/SuppFig6a_rna_qc_biopsy_age_binned.pdf",
        rules.SuppFig6b_factor1_biopsy_age_binned.output.plot
