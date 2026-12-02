# RebuttalGlue: snRNA-seq/snATAC-seq integration at level 1 (R4-07, R3-06, R3-07), on the GLUE variant
# with all samples. Layout of the 30 October draft: a co-embedding, b ATAC -> RNA k-NN, c Extended
# Figure 1e. The 30 October afternoon version (extra RNA -> ATAC k-NN panel, no_pt_C5 backup) is in
# archive/RebuttalGlue_20261111.smk; the 28 October one (no_control_AKI, level-2 heatmaps per ATAC
# cluster) in archive/RebuttalGlue_20261030.smk. Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md.
LEVEL1_ORDER = ["POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune"]


# a and b are Extended Data Fig 1i and 1j (ExtendedDataFigure1.smk), used here by path


# c is Extended Data Fig 1f (ExtendedDataFigure1.smk), the RNA level-1 marker signatures on ATAC level-1 cell types
rule assemble:
    input:
        a="plots/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.pdf",
        b="plots/figures/ExtendedDataFigure1/EDFig1j_glue_knn.pdf",
        c="plots/figures/ExtendedDataFigure1/EDFig1f_rna_signatures_atac.pdf"
    output:
        plot="plots/figures/RebuttalGlue/RebuttalGlue.pdf"
    params:
        rows=[["a"], ["b", "c"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
