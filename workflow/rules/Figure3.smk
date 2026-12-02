# Figure 3: Factor 1 loadings across cell types.
# Each panel has a *_data rule that writes source data to results/figures/Figure3/ and a plot rule
# that draws the panel from that CSV only.


# Fig 3a: Factor 1 top loadings per view (20 for PT, 10 for the other views; 5-factor hvg model):
# dot colour = loading of the gene in each view, dot size = mean log1p expression (centering mean).
# Both rules use the shared dotplot script (also used by RebuttalAmbient2 d): the data rule only
# selects the genes and writes the CSV, the plot rule draws from it. Formerly RebuttalAmbient1 e.
rule Fig3a_loadings_data:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        centering_means="results/MCFA/centering_means~hvg~5.csv"
    output:
        csv="results/figures/Figure3/Fig3a_loadings.csv"
    params:
        factor="Factor1",
        top_n_by_view={"PT": 20, "DCT": 10, "PEC": 10, "TAL": 10, "CNT_PC": 10, "Stromal": 10},
        centering_group="group1",
        views=["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/3a_plot_toploadings_dotplot.R"


rule Fig3a_loadings:
    input:
        csv=rules.Fig3a_loadings_data.output.csv
    output:
        pdf="plots/figures/Figure3/Fig3a_loadings.pdf"
    params:
        views=["PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal"],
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
        rules.Fig3a_loadings.output.pdf
