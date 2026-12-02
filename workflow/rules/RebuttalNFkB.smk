# RebuttalNFkB: NF-kB at aPT gene elements and the RelA knockout (R1-07, R3-09).
# Browser tracks of aPT-up genes with NF-kB-motif aPT-open peaks, and the RelA KO response of such genes. Split
# from RebuttalPeak2Gene.
TRACK_GENES = ["RHEX", "VCAM1"]


# a, b: browser tracks of RHEX and VCAM1 are Extended Data Fig 3i and 3j (ExtendedDataFigure3.smk), used here by path


# c, d: RelA KO volcano and GSEA are Extended Data Fig 6f and 6g (ExtendedDataFigure6.smk), used here by path


rule assemble:
    input:
        a="plots/figures/ExtendedDataFigure3/EDFig3i_track_RHEX.pdf",
        b="plots/figures/ExtendedDataFigure3/EDFig3j_track_VCAM1.pdf",
        c="plots/figures/ExtendedDataFigure6/EDFig6f_rela_ko_volcano.pdf",
        d="plots/figures/ExtendedDataFigure6/EDFig6g_rela_ko_gsea.pdf"
    output:
        plot="plots/figures/RebuttalNFkB/RebuttalNFkB.pdf"
    params:
        rows=[["a"], ["b"], ["c", "d"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
