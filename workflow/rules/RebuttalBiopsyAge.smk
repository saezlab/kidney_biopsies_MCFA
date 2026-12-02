# RebuttalBiopsyAge: biopsy age (R1-01). Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md.

# a [F01]: snRNA-seq QC metrics versus biopsy age is Supplementary Fig 2c (SupplementaryFigure2.smk), used by path


# c [F03] and d [F04] are Supplementary Fig 6b and 6c (SupplementaryFigure6.smk), used here by path


# Without the snATAC-seq panel, the panels are lettered a-c
rule assemble:
    input:
        a="plots/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age.pdf",
        b="plots/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age.pdf",
        c="plots/figures/SupplementaryFigure6/SuppFig6c_refit_under10.pdf"
    output:
        plot="plots/figures/RebuttalBiopsyAge/RebuttalBiopsyAge.pdf"
    params:
        rows=[["a"], ["b"], ["c"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot


# Binned alternative, from published data only: panels a and b replaced by their 5-year-bin versions (Supp Fig 2c and
# 6b binned); c unchanged. Rebuilt by from_published in place of the figure above, which needs the exact biopsy age.
use rule assemble as assemble_binned with:
    input:
        a="plots/figures/SupplementaryFigure2/SuppFig2c_rna_qc_biopsy_age_binned.pdf",
        b="plots/figures/SupplementaryFigure6/SuppFig6b_factor1_biopsy_age_binned.pdf",
        c="plots/figures/SupplementaryFigure6/SuppFig6c_refit_under10.pdf"
    output:
        plot="plots/figures/RebuttalBiopsyAge/RebuttalBiopsyAge_binned.pdf"


rule binned:
    input:
        rules.assemble_binned.output.plot
