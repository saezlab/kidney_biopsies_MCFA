# RebuttalPT: proximal tubule states (R3-05, R3-07) at Nature sizes; replaces PT_evidence.pdf of the
# archived Rebuttal8.smk. Panel tags [Fxx] as in reports/rebuttal/rebuttal_figures.md. The tables come
# from rebuttal.smk (summarize_expression, summarize_metadata).


# a-d [F41-F43] are Supplementary Fig 3a-d (SupplementaryFigure3.smk), used here by path


rule assemble:
    input:
        a="plots/figures/SupplementaryFigure3/SuppFig3a_pt_markers.pdf",
        b="plots/figures/SupplementaryFigure3/SuppFig3b_apt2_markers.pdf",
        c="plots/figures/SupplementaryFigure3/SuppFig3c_qc.pdf",
        d="plots/figures/SupplementaryFigure3/SuppFig3d_associations.pdf"
    output:
        plot="plots/figures/RebuttalPT/RebuttalPT.pdf"
    params:
        rows=[["a", "b"], ["c"], ["d"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot


# Binned alternative, from published data only: panel d replaced by its 5-year-bin version (Supp Fig 3d binned);
# a-c unchanged. Rebuilt by from_published in place of the figure above, which needs the exact biopsy age.
use rule assemble as assemble_binned with:
    input:
        a="plots/figures/SupplementaryFigure3/SuppFig3a_pt_markers.pdf",
        b="plots/figures/SupplementaryFigure3/SuppFig3b_apt2_markers.pdf",
        c="plots/figures/SupplementaryFigure3/SuppFig3c_qc.pdf",
        d="plots/figures/SupplementaryFigure3/SuppFig3d_associations_binned.pdf"
    output:
        plot="plots/figures/RebuttalPT/RebuttalPT_binned.pdf"


rule binned:
    input:
        rules.assemble_binned.output.plot
