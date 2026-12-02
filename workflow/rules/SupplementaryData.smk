# Supplementary Data: tables of the revised manuscript, exported from the analysis results to
# results/SupplementaryData/ (values unchanged; dPT named aPT2).


# Supplementary Data 2: snRNA-seq marker genes of the level-1 cell types and the level-2 states, full Seurat
# FindAllMarkers results (SCT, positive markers, log2FC >= 0.25, min.pct 0.1, Wilcoxon, Bonferroni-adjusted P)
rule SuppData2_rna_markers:
    input:
        level1="results/seurat/subset_high_quality/markers/findallmarkers_level1.csv",
        level2="results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
    output:
        level1="results/SupplementaryData/SupplementaryData2_rna_markers_level1.csv",
        level2="results/SupplementaryData/SupplementaryData2_rna_markers_level2.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/SupplementaryData/suppdata2_rna_markers.R"


# Supplementary Data 3: associations of the five MCFA factors with clinical metadata (Pearson for continuous,
# ANOVA F for categorical), level-2 composition (CLR, Pearson) and nuclei-level QC and SoupX rho (Pearson); BH-adjusted
# P. A byte-for-byte copy of the Supplementary Fig 4b source data (block = metadata group; Metadata = row label as
# drawn, metadata_key = variable; significant = adjusted P < 0.05)
rule SuppData3_factor_associations:
    input:
        csv="results/figures/SupplementaryFigure4/SuppFig4b_associations.csv"
    output:
        csv="results/SupplementaryData/SupplementaryData3_factor_associations.csv"
    shell:
        "cp {input.csv} {output.csv}"


# Binned alternative of Supplementary Data 3, from published data only: copy of the binned Supp Fig 4b source data
# (age as the rank of the Supplementary Data 1 age group instead of the exact age)
rule SuppData3_factor_associations_binned:
    input:
        csv="results/figures/SupplementaryFigure4/SuppFig4b_associations_binned.csv"
    output:
        csv="results/SupplementaryData/SupplementaryData3_factor_associations_binned.csv"
    shell:
        "cp {input.csv} {output.csv}"


rule all:
    input:
        rules.SuppData2_rna_markers.output,
        rules.SuppData3_factor_associations.output


rule binned:
    input:
        rules.SuppData3_factor_associations_binned.output
