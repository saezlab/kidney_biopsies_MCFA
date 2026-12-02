# Supplementary Figure 27: Factor 1 in Xenium (TMA cores, no droplet ambient RNA), projected on the nuclear
# pseudobulks (xenium.smk); formerly RebuttalAmbient3. One data rule writes the source data to
# results/figures/SupplementaryFigure27/; one plot rule draws the three panels from those CSVs only.
HEAT_VIEWS = ["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"]


rule SuppFig27_xenium_factor1_data:
    input:
        scores="results/xenium/factor1_scores_nuclear.csv",
        factors_obs="results/MCFA/factors_obs~hvg~5.csv"
    output:
        a_csv="results/figures/SupplementaryFigure27/SuppFig27a_xenium_snrna.csv",
        b_csv="results/figures/SupplementaryFigure27/SuppFig27b_xenium_egfr.csv",
        c_csv="results/figures/SupplementaryFigure27/SuppFig27c_xenium_view_r.csv",
        c_scores_csv="results/figures/SupplementaryFigure27/SuppFig27c_xenium_view_scores.csv"
    params:
        heat_views=HEAT_VIEWS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure27/suppfig27_xenium_factor1_data.R"


# Supp Fig 27a: overall Xenium Factor 1 score vs snRNA-seq Factor 1 of the same biopsies; 27b: vs eGFR, controls
# marked; 27c: per-cell-type Factor 1 scores correlated between the cell types of Figure 3a (all Spearman)
rule SuppFig27_xenium_factor1:
    input:
        a_csv=rules.SuppFig27_xenium_factor1_data.output.a_csv,
        b_csv=rules.SuppFig27_xenium_factor1_data.output.b_csv,
        c_csv=rules.SuppFig27_xenium_factor1_data.output.c_csv
    output:
        a="plots/figures/SupplementaryFigure27/SuppFig27a_xenium_snrna.pdf",
        b="plots/figures/SupplementaryFigure27/SuppFig27b_xenium_egfr.pdf",
        c="plots/figures/SupplementaryFigure27/SuppFig27c_xenium_view_scores.pdf"
    params:
        heat_views=HEAT_VIEWS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure27/suppfig27_xenium_factor1.R"


rule all:
    input:
        rules.SuppFig27_xenium_factor1.output
