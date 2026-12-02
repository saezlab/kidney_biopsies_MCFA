# Supplementary Figure 3: proximal tubule states in snRNA-seq (formerly RebuttalPT). The input tables come from
# rebuttal.smk (summarize_expression, summarize_metadata). Each panel has a *_data rule that writes source data
# to results/figures/SupplementaryFigure3/ (dPT named aPT2) and a plot rule that draws it from that CSV only.


# Supp Fig 3a,b source data: both marker panels, which share the colour limits
rule SuppFig3ab_markers_data:
    input:
        expression="results/rebuttal/expression.csv"
    output:
        csv="results/figures/SupplementaryFigure3/SuppFig3ab_markers.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3ab_markers_data.R"


# Supp Fig 3a: PT identity and injury markers per level-2 cell type (dot colour = expression z-scored per gene,
# size = % nuclei expressing); PT states shaded
rule SuppFig3a_pt_markers:
    input:
        csv=rules.SuppFig3ab_markers_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure3/SuppFig3a_pt_markers.pdf"
    params:
        panel="A",
        width=8.3,
        height=7.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3ab_markers.R"


# Supp Fig 3b: top 10 aPT2 markers, as 3a
use rule SuppFig3a_pt_markers as SuppFig3b_apt2_markers with:
    output:
        plot="plots/figures/SupplementaryFigure3/SuppFig3b_apt2_markers.pdf"
    params:
        panel="B",
        width=8.3,
        height=7.5


# Supp Fig 3c: nucleus quality metrics (UMIs, genes, mitochondrial %, doublet score) per level-2 cell type,
# boxplots from per-type quartiles and whiskers
rule SuppFig3c_qc_data:
    input:
        qc="results/rebuttal/qc.csv"
    output:
        csv="results/figures/SupplementaryFigure3/SuppFig3c_qc.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3c_qc_data.R"


rule SuppFig3c_qc:
    input:
        csv=rules.SuppFig3c_qc_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure3/SuppFig3c_qc.pdf"
    params:
        width=17,
        height=9
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3c_qc.R"


# Supp Fig 3d: aPT2 share per sample vs biopsy age, SoupX contamination and eGFR (and its share of PT-lineage
# nuclei vs eGFR); Spearman rho, BH-adjusted P
rule SuppFig3d_associations_data:
    input:
        samples="results/rebuttal/samples.csv",
        correlations="results/rebuttal/correlations.csv"
    output:
        csv="results/figures/SupplementaryFigure3/SuppFig3d_associations.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3d_associations_data.R"


rule SuppFig3d_associations:
    input:
        csv=rules.SuppFig3d_associations_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure3/SuppFig3d_associations.pdf"
    params:
        width=17,
        height=5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure3/suppfig3d_associations.R"


# Binned alternative of Supp Fig 3d, from published data only: biopsy age in 5-year bins (Spearman on the bin rank; BH
# across the four all-sample tests, recomputed with the binned test), from rebuttal.smk summarize_metadata_binned.
# Rebuilt by from_published in place of Supp Fig 3d, which needs the exact biopsy age.
use rule SuppFig3d_associations_data as SuppFig3d_associations_binned_data with:
    input:
        samples="results/rebuttal/samples_binned.csv",
        correlations="results/rebuttal/correlations_binned.csv"
    output:
        csv="results/figures/SupplementaryFigure3/SuppFig3d_associations_binned.csv"
    params:
        age_variable="biopsy_age_bin_rank"


use rule SuppFig3d_associations as SuppFig3d_associations_binned with:
    input:
        csv=rules.SuppFig3d_associations_binned_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure3/SuppFig3d_associations_binned.pdf"


rule all:
    input:
        rules.SuppFig3a_pt_markers.output.plot,
        "plots/figures/SupplementaryFigure3/SuppFig3b_apt2_markers.pdf",
        rules.SuppFig3c_qc.output.plot,
        rules.SuppFig3d_associations.output.plot


rule binned:
    input:
        rules.SuppFig3d_associations_binned.output.plot
