# RebuttalATACPT (Rebuttal Figure 17, R3-05): the snATAC-seq PT clusters and their correspondence to the snRNA-seq PT
# states, on the GLUE variant with all samples (AKI and pt_C5 included). Previous versions are in archive/RebuttalATACPT_20261030.smk and _20261030b.smk.
#   a  snATAC-seq PT clusters in the snATAC-seq UMAP
#   b  snATAC-seq PT clusters and snRNA-seq PT states in the GLUE co-embedding (one letter, two plots)
#   c  nuclei, Simpson index and QC per snATAC-seq PT cluster
#   d  snRNA-seq neighbours of the largest snATAC-seq PT clusters
#   e  snATAC-seq neighbours of the snRNA-seq PT states
#   f  snRNA-seq marker signatures on the largest snATAC-seq PT clusters
# aPT2 is drawn via display_labels (data label dPT).
# The panels a-f are Supplementary Fig 25a-f (SupplementaryFigure25.smk), used here by path.


# Rows: a and b on one row (three equal 3.8 cm UMAPs), c, then d-f
rule assemble:
    input:
        a="plots/figures/SupplementaryFigure25/SuppFig25a_atac_umap.pdf",
        b="plots/figures/SupplementaryFigure25/SuppFig25b_glue_pt_atac.pdf",
        b_rna="plots/figures/SupplementaryFigure25/SuppFig25b_glue_pt_rna.pdf",
        c="plots/figures/SupplementaryFigure25/SuppFig25c_qc.pdf",
        d="plots/figures/SupplementaryFigure25/SuppFig25d_knn.pdf",
        e="plots/figures/SupplementaryFigure25/SuppFig25e_atac_knn.pdf",
        f="plots/figures/SupplementaryFigure25/SuppFig25f_marker_enrichment.pdf"
    output:
        plot="plots/figures/RebuttalATACPT/RebuttalATACPT.pdf"
    params:
        rows=[["a", "b", "b_rna"], ["c"], ["d", "e", "f"]],
        letters={"b_rna": ""}
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
