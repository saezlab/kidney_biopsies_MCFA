# Supplementary Figure 2 (panels built in this repository): biopsy age and library quality.
# Each panel has a *_data rule that writes source data to results/figures/SupplementaryFigure2/ and a plot rule
# that draws the panel from that CSV only.


# Supp Fig 2c: snRNA-seq library quality per sample (median UMIs and genes per nucleus, nuclei, median
# mitochondrial fraction, median doublet score) against biopsy age (years); Spearman rho with BH-adjusted P
# (biopsy_age.smk test_rna_qc_biopsy_age_years_correlation), linear fit for visualisation only
# (formerly RebuttalBiopsyAge a)
rule SuppFig2c_rna_qc_biopsy_age_data:
    input:
        csv="results/biopsy_age/rna_qc_by_sample.csv",
        stats="results/biopsy_age/rna_qc_spearman.csv"
    output:
        source="results/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/qc_vs_biopsy_age.R"


rule SuppFig2c_rna_qc_biopsy_age:
    input:
        source=rules.SuppFig2c_rna_qc_biopsy_age_data.output.source
    output:
        plot="plots/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/qc_vs_biopsy_age.R"


# Binned alternative of Supp Fig 2c, from published data only: biopsy age in 5-year bins (Spearman on the bin rank,
# BH as above), boxplots per bin. Rebuilt by from_published in place of Supp Fig 2c, which needs the exact biopsy age.
rule SuppFig2c_rna_qc_biopsy_age_binned_data:
    input:
        csv="results/biopsy_age/rna_qc_by_sample_binned.csv",
        stats="results/biopsy_age/rna_qc_spearman_binned.csv"
    output:
        source="results/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age_binned.csv"
    params:
        age_column="biopsy_age_bin_rank"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/qc_vs_biopsy_age.R"


rule SuppFig2c_rna_qc_biopsy_age_binned:
    input:
        source=rules.SuppFig2c_rna_qc_biopsy_age_binned_data.output.source
    output:
        plot="plots/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age_binned.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/qc_vs_biopsy_age.R"


rule all:
    input:
        rules.SuppFig2c_rna_qc_biopsy_age.output.plot


rule binned:
    input:
        rules.SuppFig2c_rna_qc_biopsy_age_binned.output.plot
