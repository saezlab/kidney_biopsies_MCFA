# Extended Data Figure 1: cohort, cell type annotation of snRNA-seq and snATAC-seq, and their integration.
# Each panel has a *_data rule that writes source data to results/figures/ExtendedDataFigure1/ and a plot
# rule that draws the panel from that CSV only.
LEVEL1_ORDER = ["POD", "PEC", "PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "Stromal", "Immune"]


module Figure1:
    snakefile: "Figure1.smk"
    config: config


# ED Fig 1a: UpSet plot of samples per combination of modalities (snRNA-seq, snATAC-seq, Xenium)
rule EDFig1a_modalities_upset_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1a_modalities_upset.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1a_modalities_upset_data.R"


rule EDFig1a_modalities_upset:
    input:
        csv=rules.EDFig1a_modalities_upset_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1a_modalities_upset.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1a_modalities_upset.R"


# ED Fig 1b: age at biopsy per condition, boxplot with jittered samples
rule EDFig1b_age_at_biopsy_data:
    input:
        metadata="results/metadata/sample_metadata_exact_ages.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1b_age_at_biopsy.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1b_age_at_biopsy_data.R"


rule EDFig1b_age_at_biopsy:
    input:
        csv=rules.EDFig1b_age_at_biopsy_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1b_age_at_biopsy.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1b_age_at_biopsy.R"



# Binned alternative of ED Fig 1b, from published data only: samples per age group of Supplementary Data 1 by
# condition. Rebuilt by from_published in place of ED Fig 1b, which needs the exact age.
rule EDFig1b_age_group_binned_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1b_age_group_binned.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1b_age_group_binned_data.R"


rule EDFig1b_age_group_binned:
    input:
        csv=rules.EDFig1b_age_group_binned_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1b_age_group_binned.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1b_age_group_binned.R"

# ED Fig 1c: endpoints reached (yes / no / NA) per disease group and for all diseases; the same table
# as Fig 1d (Figure1.smk), imported here with this figure's output paths
use rule Fig1d_endpoints_data from Figure1 as EDFig1c_endpoints_data with:
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1c_endpoints.csv"


use rule Fig1d_endpoints from Figure1 as EDFig1c_endpoints with:
    input:
        csv="results/figures/ExtendedDataFigure1/EDFig1c_endpoints.csv"
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1c_endpoints.pdf"


# ED Fig 1d: snRNA-seq level2 marker genes (top 3 per level2 state by avg_log2FC, adjusted P < 0.05),
# dot size = % nuclei expressing, colour = scaled mean SCT expression; dPT shown as aPT2.
# The data rule loads the 47 GB Seurat object.
rule EDFig1d_rna_level2_markers_data:
    input:
        rds="results/seurat/subset_high_quality/level2_marker_expression.rds"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1d_rna_level2_markers.csv"
    params:
        level2_column="level2"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1d_rna_level2_markers_data.R"


rule EDFig1d_rna_level2_markers:
    input:
        csv=rules.EDFig1d_rna_level2_markers_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1d_rna_level2_markers.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1d_rna_level2_markers.R"


# ED Fig 1e: snATAC-seq level1 marker motifs (top 5 per cell type by pi-score among motifs with BH
# -log10 adjusted P > 20; each motif kept in its best group), colour = row-normalised -log10 adjusted P.
# Shared script (also the unassigned enrichment variant): the data rule selects, the plot rule draws.
rule EDFig1e_atac_marker_motifs_data:
    input:
        rds="results/ATAC/enrich_motifs.rds"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1e_atac_marker_motifs.csv"
    params:
        top_n=5,
        cutoff=20,
        level1_order=["PT", "TAL", "DCT", "CNT_PC", "IC", "EC", "POD", "PEC", "Stromal", "Immune"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1e_atac_marker_motifs.R"


rule EDFig1e_atac_marker_motifs:
    input:
        csv=rules.EDFig1e_atac_marker_motifs_data.output.csv
    output:
        pdf="plots/figures/ExtendedDataFigure1/EDFig1e_atac_marker_motifs.pdf",
        png="plots/figures/ExtendedDataFigure1/EDFig1e_atac_marker_motifs.png"
    params:
        plot_width_cm=17,
        row_height_mm=4,
        fontsize=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1e_atac_marker_motifs.R"


# ED Fig 1f: snRNA-seq level1 marker signatures scored (ULM) on snATAC-seq gene scores, mean per ATAC
# level1 cell type (all nuclei, including pt_C5), z-scored per row. Shared script (also the unassigned
# no_pt_C5 and per-cluster level2 variants)
rule EDFig1f_rna_signatures_atac_data:
    input:
        csv="results/ATAC/level1_marker_ulm_scores.csv",
        annotations="data/ATAC/cell_clusters.csv",
        annotation_csv="config/ATAC_level1_annotations.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1f_rna_signatures_atac.csv"
    params:
        level1_order=LEVEL1_ORDER,
        signature_order=LEVEL1_ORDER
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1f_rna_signatures_atac.R"


rule EDFig1f_rna_signatures_atac:
    input:
        source=rules.EDFig1f_rna_signatures_atac_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1f_rna_signatures_atac.pdf"
    params:
        signature_label="RNA marker enrichment (level1)"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1f_rna_signatures_atac.R"


# ED Fig 1g: snRNA-seq composition (level2, dPT shown as aPT2) per condition; source data = nuclei per
# sample and label. Shared script with 1h
rule EDFig1g_rna_composition_data:
    input:
        annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1g_rna_composition.csv"
    params:
        modality="rna"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1gh_composition.R"


rule EDFig1g_rna_composition:
    input:
        source=rules.EDFig1g_rna_composition_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1g_rna_composition.pdf"
    params:
        modality="rna"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1gh_composition.R"


# ED Fig 1h: snATAC-seq composition (level1, all nuclei including pt_C5) per condition
rule EDFig1h_atac_composition_data:
    input:
        annotations="data/ATAC/cell_clusters.csv",
        metadata="results/metadata/sample_metadata_public.csv",
        annotation_csv="config/ATAC_level1_annotations.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1h_atac_composition.csv"
    params:
        modality="atac"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1gh_composition.R"


rule EDFig1h_atac_composition:
    input:
        source=rules.EDFig1h_atac_composition_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1h_atac_composition.pdf"
    params:
        modality="atac"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1gh_composition.R"


# ED Fig 1i: GLUE co-embedding UMAP (variant "all"), snRNA-seq and snATAC-seq both coloured by level1
# (formerly RebuttalGlue a)
rule EDFig1i_glue_coembedding_data:
    input:
        coords="results/glue/all/coembedding_umap.csv",
        annotations="results/glue/all/coembedding_annotations.csv",
        rna_annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        atac_level1_annotations="config/ATAC_level1_annotations.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1i_glue_coembedding_data.R"


rule EDFig1i_glue_coembedding:
    input:
        csv=rules.EDFig1i_glue_coembedding_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1i_glue_coembedding.pdf"
    params:
        level1_order=LEVEL1_ORDER,
        width=17,
        height=9.5
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1i_glue_coembedding.R"


# ED Fig 1j: fraction of RNA level1 labels among the k = 100 nearest snRNA-seq neighbours in GLUE space,
# per snATAC-seq level1 cell type (glue.smk compute_atac_cluster_rna_knn_composition; formerly RebuttalGlue b)
rule EDFig1j_glue_knn_data:
    input:
        knn="results/glue/all/atac_cluster_rna_level2_knn_enrichment.csv",
        rna_annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        atac_level1_annotations="config/ATAC_level1_annotations.csv"
    output:
        csv="results/figures/ExtendedDataFigure1/EDFig1j_glue_knn.csv"
    params:
        level1_order=LEVEL1_ORDER,
        k=100
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1j_glue_knn_data.R"


rule EDFig1j_glue_knn:
    input:
        csv=rules.EDFig1j_glue_knn_data.output.csv
    output:
        plot="plots/figures/ExtendedDataFigure1/EDFig1j_glue_knn.pdf"
    params:
        level1_order=LEVEL1_ORDER
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/ExtendedDataFigure1/edfig1j_glue_knn.R"


rule all:
    input:
        rules.EDFig1a_modalities_upset.output.plot,
        rules.EDFig1b_age_at_biopsy.output.plot,
        "plots/figures/ExtendedDataFigure1/EDFig1c_endpoints.pdf",
        rules.EDFig1d_rna_level2_markers.output.plot,
        rules.EDFig1e_atac_marker_motifs.output.pdf,
        rules.EDFig1f_rna_signatures_atac.output.plot,
        rules.EDFig1g_rna_composition.output.plot,
        rules.EDFig1h_atac_composition.output.plot,
        rules.EDFig1i_glue_coembedding.output.plot,
        rules.EDFig1j_glue_knn.output.plot


rule binned:
    input:
        rules.EDFig1b_age_group_binned.output.plot
