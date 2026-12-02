# RebuttalPeak2Gene: PT->aPT accessibility and its link to gene expression (R1-07, R3-09).
# Peak-to-gene definitions as in ATAC.smk (da_linked_gene_sets, da_linked_peak_motif_enrichment). The browser
# tracks and RelA KO panels are in RebuttalNFkB. The figure shows the ArchR promoter links.


# Layout: a, b over c, d; f and g to their right at the height of that block, with their colour scales side by side
# below them (own PDFs; the "* adjusted P < 0.05" key goes in the figure legend); e, h and i in the last row.
# Panels a-e and g-i are Extended Data Fig 3a-h (ExtendedDataFigure3.smk), f is Fig 2f; all used here by path.


rule assemble:
    input:
        a="plots/figures/ExtendedDataFigure3/EDFig3a_glue_pt_coembedding.pdf",
        b="plots/figures/ExtendedDataFigure3/EDFig3b_glue_pt_knn.pdf",
        c="plots/figures/ExtendedDataFigure3/EDFig3c_rna_volcano.pdf",
        d="plots/figures/ExtendedDataFigure3/EDFig3d_atac_volcano.pdf",
        e="plots/figures/ExtendedDataFigure3/EDFig3e_peak_types.pdf",
        f="plots/figures/Figure2/Fig2f_da_motifs.pdf",
        g="plots/figures/ExtendedDataFigure3/EDFig3f_linked_peak_motifs.pdf",
        h="plots/figures/ExtendedDataFigure3/EDFig3g_gsea_de.pdf",
        i="plots/figures/ExtendedDataFigure3/EDFig3h_gsea_factor1.pdf",
        f_legend="plots/figures/Figure2/Fig2f_legend.pdf",
        g_legend="plots/figures/ExtendedDataFigure3/EDFig3f_legend.pdf"
    output:
        plot="plots/figures/RebuttalPeak2Gene/RebuttalPeak2Gene.pdf"
    params:
        rows=[[[["a", "b"], ["c", "d"]], [["f", "g"], ["f_legend", "g_legend"]]], ["e", "h", "i"]],
        letters={"f_legend": "", "g_legend": ""}
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
