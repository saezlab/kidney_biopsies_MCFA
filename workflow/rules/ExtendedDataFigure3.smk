# Extended Data Figure 3: PT and aPT in snRNA-seq and snATAC-seq, their differential accessibility and its
# link to gene expression (formerly the RebuttalPeak2Gene panels and the RebuttalNFkB browser tracks).
# Each panel has a *_data rule that writes source data to results/figures/ExtendedDataFigure3/ and a plot rule
# that draws the panel from that CSV only; the browser tracks (i, j) write their source data next to the plot.
# The shared plotting scripts take an optional source/csv input (draw from it) and run without a plot output
# (write it only).
GLUE_PT_VARIANT = "no_control_AKI_no_pt_C5"
PT_COLOURS = {"PT": "#0072B2", "aPT": "#D55E00"}
ATAC_LABELS = {"pt_C3": "PT", "pt_C6": "aPT"}


# ED Fig 3a: GLUE co-embedding UMAP (without control_AKI and pt_C5) of snRNA-seq PT and aPT nuclei and
# snATAC-seq pt_C3 (PT) and pt_C6 (aPT) nuclei, one shared legend
rule EDFig3a_glue_pt_coembedding_data:
    input:
        coords=f"results/glue/{GLUE_PT_VARIANT}/coembedding_umap.csv",
        annotations=f"results/glue/{GLUE_PT_VARIANT}/coembedding_annotations.csv"
    output:
        csv="results/figures/ExtendedDataFigure3/EDFig3a_glue_pt_coembedding.csv"
    params:
        rna_colours=PT_COLOURS,
        atac_labels=ATAC_LABELS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/a_coembedding.R"


rule EDFig3a_glue_pt_coembedding:
    input:
        csv=rules.EDFig3a_glue_pt_coembedding_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3a_glue_pt_coembedding.pdf"
    params:
        rna_colours=PT_COLOURS,
        atac_colours=PT_COLOURS,
        shared_legend=True,
        rna_legend_rows=1,
        atac_legend_rows=1,
        panels=["rna", "atac"],
        width=7.2,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/a_coembedding.R"


# ED Fig 3b: fraction of RNA PT, aPT and other labels among the k = 100 nearest snRNA-seq neighbours (GLUE space)
# of snATAC-seq PT and aPT nuclei
rule EDFig3b_glue_pt_knn_data:
    input:
        knn=f"results/glue/{GLUE_PT_VARIANT}/atac_cluster_rna_level2_knn_enrichment.csv"
    output:
        csv="results/figures/ExtendedDataFigure3/EDFig3b_glue_pt_knn.csv"
    params:
        atac_labels=ATAC_LABELS,
        rna_labels=list(PT_COLOURS),
        k=100
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/b_knn.R"


rule EDFig3b_glue_pt_knn:
    input:
        source=rules.EDFig3b_glue_pt_knn_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3b_glue_pt_knn.pdf"
    params:
        atac_labels=ATAC_LABELS,
        rna_labels=list(PT_COLOURS),
        k=100,
        wrap_title=True,
        width=3.5,
        height=6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/b_knn.R"


# ED Fig 3c: snRNA-seq pseudobulk (limma-voom, donor-paired) DE volcano, aPT vs PT
rule EDFig3c_rna_volcano_data:
    input:
        csv="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz"
    output:
        source="results/figures/ExtendedDataFigure3/EDFig3c_rna_volcano.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/volcano.R"


rule EDFig3c_rna_volcano:
    input:
        source=rules.EDFig3c_rna_volcano_data.output.source
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3c_rna_volcano.pdf"
    params:
        title="snRNA-seq genes",
        x_label="log2 FC (aPT vs PT)",
        width=5.3,
        height=6.2
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/volcano.R"


# ED Fig 3d: snATAC-seq pseudobulk DA volcano, aPT vs PT
rule EDFig3d_atac_volcano_data:
    input:
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    output:
        source="results/figures/ExtendedDataFigure3/EDFig3d_atac_volcano.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/volcano.R"


rule EDFig3d_atac_volcano:
    input:
        source=rules.EDFig3d_atac_volcano_data.output.source
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3d_atac_volcano.pdf"
    params:
        title="snATAC-seq peaks",
        x_label="log2 FC (aPT vs PT)",
        width=5.3,
        height=6.2
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/volcano.R"


# ED Fig 3e: ArchR peak type (promoter, exonic, intronic, distal) of all tested, PT-open and aPT-open peaks
# (ATAC.smk da_peak_genomic_context)
rule EDFig3e_peak_types_data:
    input:
        csv="results/ATAC/PT_aPT_DA_genomic_context.csv"
    output:
        source="results/figures/ExtendedDataFigure3/EDFig3e_peak_types.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/da_genomic_context_bar.R"


rule EDFig3e_peak_types:
    input:
        source=rules.EDFig3e_peak_types_data.output.source
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3e_peak_types.pdf"
    params:
        width=5.4,
        height=5.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/da_genomic_context_bar.R"


# ED Fig 3f: motif enrichment in DA peaks linked by ArchR promoter to a DE gene of the same direction, against all
# linkable peaks (ATAC.smk da_linked_peak_motif_enrichment); top 15 motifs per direction, NF-kB family in bold,
# legend as a separate PDF
rule EDFig3f_linked_peak_motifs_data:
    input:
        apt_rds=["results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_aPT_open.rds"],
        pt_rds=["results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_PT_open.rds"]
    output:
        csv="results/figures/ExtendedDataFigure3/EDFig3f_linked_peak_motifs.csv"
    params:
        top_n=15,
        min_peaks=10
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/2f_PT_aPT_da_motifs.R"


rule EDFig3f_linked_peak_motifs:
    input:
        csv=rules.EDFig3f_linked_peak_motifs_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3f_linked_peak_motifs.pdf",
        legend="plots/figures/ExtendedDataFigure3/EDFig3f_legend.pdf"
    params:
        row_mm=3.1,
        frame_cm=1.9,
        col_mm=5,
        legend_cm=1.6,
        legend_title="Enrichment vs\nlinkable peaks",
        width=2.8,
        title="ArchR\npromoter",
        palette="mako",
        bold_motifs=["REL", "RELA", "RELB", "NFKB1", "NFKB2"],
        row_fontsize=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/2f_PT_aPT_da_motifs.R"


# ED Fig 3g: GSEA running enrichment score of the ArchR promoter-linked genes of aPT-open and PT-open peaks along
# the snRNA-seq DE t statistic (ATAC.smk da_linked_gene_gsea)
rule EDFig3g_gsea_de_data:
    input:
        gene_sets="results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv",
        scores="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz",
        csv="results/ATAC/PT_aPT_DA_linked_genes/gsea_de.csv"
    output:
        source="results/figures/ExtendedDataFigure3/EDFig3g_gsea_de.csv"
    params:
        ranking="de",
        definitions=["promoter"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/linked_gene_gsea_running_sum.R"


rule EDFig3g_gsea_de:
    input:
        source=rules.EDFig3g_gsea_de_data.output.source
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3g_gsea_de.pdf"
    params:
        ranking="de",
        definitions=["promoter"],
        definition_labels=["ArchR promoter-linked genes"],
        width=5.4,
        height=5.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/linked_gene_gsea_running_sum.R"


# ED Fig 3h: as 3g, along the PT Factor 1 loadings
rule EDFig3h_gsea_factor1_data:
    input:
        gene_sets="results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv",
        scores="results/MCFA/loadings~hvg~5.csv",
        csv="results/ATAC/PT_aPT_DA_linked_genes/gsea_factor1.csv"
    output:
        source="results/figures/ExtendedDataFigure3/EDFig3h_gsea_factor1.csv"
    params:
        ranking="factor1",
        definitions=["promoter"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/linked_gene_gsea_running_sum.R"


rule EDFig3h_gsea_factor1:
    input:
        source=rules.EDFig3h_gsea_factor1_data.output.source
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3h_gsea_factor1.pdf"
    params:
        ranking="factor1",
        definitions=["promoter"],
        definition_labels=["ArchR promoter-linked genes"],
        width=5.4,
        height=5.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/linked_gene_gsea_running_sum.R"


# ED Fig 3i: browser track of RHEX: normalised accessibility of PT (pt_C3) and aPT (pt_C6), DA peaks, NF-kB motif
# peaks and ArchR promoter-linked peaks; gold = DA peaks linked to the gene. Drawn from the cohort nuclei only
# (proj_peaks2_clean). Source data written by the same script: the peaks shown and the coverage per tile.
# The ArchR image has no Arial; the font is replaced afterwards.
rule EDFig3i_track_RHEX:
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean"),
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        peak_gene_table="results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3i_track_RHEX.pdf",
        csv="results/figures/ExtendedDataFigure3/EDFig3i_track_RHEX_peaks.csv",
        coverage_csv="results/figures/ExtendedDataFigure3/EDFig3i_track_RHEX_coverage.csv"
    params:
        gene="RHEX",
        definitions=["ArchR promoter"],
        flank=10000,
        max_width=100000,
        width=17,
        height=5.9
    threads: 4
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/plot_da_de_gene_browser_track.R"


# ED Fig 3j: as 3i, for VCAM1
use rule EDFig3i_track_RHEX as EDFig3j_track_VCAM1 with:
    output:
        plot="plots/figures/ExtendedDataFigure3/EDFig3j_track_VCAM1.pdf",
        csv="results/figures/ExtendedDataFigure3/EDFig3j_track_VCAM1_peaks.csv",
        coverage_csv="results/figures/ExtendedDataFigure3/EDFig3j_track_VCAM1_coverage.csv"
    params:
        gene="VCAM1",
        definitions=["ArchR promoter"],
        flank=10000,
        max_width=100000,
        width=17,
        height=5.9


rule all:
    input:
        rules.EDFig3a_glue_pt_coembedding.output.plot,
        rules.EDFig3b_glue_pt_knn.output.plot,
        rules.EDFig3c_rna_volcano.output.plot,
        rules.EDFig3d_atac_volcano.output.plot,
        rules.EDFig3e_peak_types.output.plot,
        rules.EDFig3f_linked_peak_motifs.output.plot,
        rules.EDFig3g_gsea_de.output.plot,
        rules.EDFig3h_gsea_factor1.output.plot,
        rules.EDFig3i_track_RHEX.output.plot,
        "plots/figures/ExtendedDataFigure3/EDFig3j_track_VCAM1.pdf"
