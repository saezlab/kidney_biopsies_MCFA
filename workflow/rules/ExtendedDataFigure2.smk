# Extended Data Figure 2: choice and properties of the 5-factor MCFA model, and composition differences.
# Each panel has a *_data rule that writes source data to results/figures/ExtendedDataFigure2/ and a plot
# rule that draws the panel from that CSV only.


# ED Fig 2a: model explanatory power (0.95 quantile of sample-level R2, averaged over factors) per view
# against the number of factors (3-30)
rule EDFig2a_explanatory_power_data:
    input:
        r2_by_sample="results/MCFA/robustness_r2_by_sample~hvg.csv"
    output:
        csv="results/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2a_explanatory_power_data.R"


rule EDFig2a_explanatory_power:
    input:
        csv=rules.EDFig2a_explanatory_power_data.output.csv
    output:
        pdf="plots/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.pdf",
        png="plots/figures/ExtendedDataFigure2/EDFig2a_explanatory_power.png"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2a_explanatory_power.R"


# ED Fig 2b: variance explained (%) per view by each factor of the 5-factor model; views ordered by Factor 1
rule EDFig2b_variance_explained_data:
    input:
        csv="results/MCFA/r2_total~hvg~5.csv"
    output:
        csv="results/figures/ExtendedDataFigure2/EDFig2b_variance_explained.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2b_variance_explained_data.R"


rule EDFig2b_variance_explained:
    input:
        csv=rules.EDFig2b_variance_explained_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure2/EDFig2b_variance_explained.pdf"
    params:
        factor="Factor1"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2b_variance_explained.R"


# ED Fig 2c: factor scores per condition, boxplots with samples, one panel per factor
rule EDFig2c_factor_scores_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv"
    output:
        csv="results/figures/ExtendedDataFigure2/EDFig2c_factor_scores.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2c_factor_scores_data.R"


rule EDFig2c_factor_scores:
    input:
        csv=rules.EDFig2c_factor_scores_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure2/EDFig2c_factor_scores.pdf"
    params:
        width=18,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2c_factor_scores.R"


# ED Fig 2d: similarity of the 5 factors to the factors of models with 3-30 factors; * = similarity >= 0.81
# (26 Sep 2026 layout)
rule EDFig2d_factor_robustness_data:
    input:
        csv="results/MCFA/factor_robustness.csv"
    output:
        csv="results/figures/ExtendedDataFigure2/EDFig2d_factor_robustness.csv"
    params:
        n_factors=5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2d_factor_robustness_data.R"


rule EDFig2d_factor_robustness:
    input:
        csv=rules.EDFig2d_factor_robustness_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure2/EDFig2d_factor_robustness.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2d_factor_robustness.R"


# ED Fig 2e: CLR-transformed abundance of aPT, PT and Immune by condition, eGFR at biopsy and IF/TA, with
# t-tests (diseases vs controls; lowest eGFR / IF/TA bin vs the others)
rule EDFig2e_clr_compositions_data:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv"
    output:
        csv="results/figures/ExtendedDataFigure2/EDFig2e_clr_compositions.csv"
    params:
        cell_types=["aPT", "PT", "Immune"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2e_clr_compositions_data.R"


rule EDFig2e_clr_compositions:
    input:
        csv=rules.EDFig2e_clr_compositions_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure2/EDFig2e_clr_compositions.pdf"
    params:
        cell_types=["aPT", "PT", "Immune"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure2/edfig2e_clr_compositions.R"


rule all:
    input:
        rules.EDFig2a_explanatory_power.output.pdf,
        rules.EDFig2b_variance_explained.output.plot,
        rules.EDFig2c_factor_scores.output.plot,
        rules.EDFig2d_factor_robustness.output.plot,
        rules.EDFig2e_clr_compositions.output.plot
