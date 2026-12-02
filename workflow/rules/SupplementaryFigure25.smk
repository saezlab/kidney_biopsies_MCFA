# Supplementary Figure 25: the snATAC-seq PT clusters and their correspondence to the snRNA-seq PT states, on the GLUE
# variant with all samples (AKI and pt_C5 included); formerly RebuttalATACPT. Each panel has a *_data rule that writes
# source data to results/figures/SupplementaryFigure25/ (dPT named aPT2) and plot rule(s) drawing from it only.
RNA_COLOURS = {"PT": "#0072B2", "aPT": "#D55E00", "dPT": "#009E73"}
ATAC_COLOURS = {"pt_C1": "#E69F00", "pt_C2": "#CC79A7", "pt_C3": "#0072B2", "pt_C4": "#56B4E9",
                "pt_C5": "#666666", "pt_C6": "#D55E00"}
# Panels d and f: the three largest clusters
LARGEST_CLUSTERS = {cluster: cluster for cluster in ["pt_C3", "pt_C5", "pt_C6"]}
DISPLAY_LABELS = {"dPT": "aPT2"}


# Supp Fig 25a: the snATAC-seq PT clusters in the UMAP of all snATAC-seq nuclei (other nuclei grey)
rule SuppFig25a_atac_umap_data:
    input:
        coords=ancient("results/ATAC/archr/coordinates.csv"),
        annotations="results/glue/all/coembedding_annotations.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25a_atac_umap.csv"
    params:
        embedding="HarmonyLeidenUMAP",
        atac_colours=ATAC_COLOURS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25a_atac_umap_data.R"


rule SuppFig25a_atac_umap:
    input:
        csv=rules.SuppFig25a_atac_umap_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25a_atac_umap.pdf"
    params:
        atac_colours=ATAC_COLOURS,
        legend_position="bottom",
        legend_rows=3,
        panel_size_cm=3.8,
        title="snATAC-seq embedding\n ",
        width=5.6,
        height=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25a_atac_umap.R"


# Supp Fig 25b source data: snATAC-seq PT nuclei (by cluster) and snRNA-seq PT nuclei (by state) in the GLUE
# co-embedding; one table for both plots, which share the axis limits
rule SuppFig25b_glue_pt_data:
    input:
        coords="results/glue/all/coembedding_umap.csv",
        annotations="results/glue/all/coembedding_annotations.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25b_glue_pt.csv"
    params:
        rna_colours=RNA_COLOURS,
        atac_labels={cluster: cluster for cluster in ATAC_COLOURS},
        display_labels=DISPLAY_LABELS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/a_coembedding.R"


# Supp Fig 25b (left): snATAC-seq PT nuclei by cluster in the GLUE co-embedding
rule SuppFig25b_glue_pt_atac:
    input:
        csv=rules.SuppFig25b_glue_pt_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25b_glue_pt_atac.pdf"
    params:
        rna_colours=RNA_COLOURS,
        atac_colours=ATAC_COLOURS,
        shared_legend=False,
        rna_legend_rows=3,
        atac_legend_rows=3,
        panels=["atac"],
        square_panel=True,
        panel_size_cm=3.8,
        atac_title="snATAC-seq PT (%s nuclei),\njoint embedding",
        display_labels=DISPLAY_LABELS,
        width=5.6,
        height=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/a_coembedding.R"


# Supp Fig 25b (right): snRNA-seq PT nuclei by state (dPT shown as aPT2) in the GLUE co-embedding
rule SuppFig25b_glue_pt_rna:
    input:
        csv=rules.SuppFig25b_glue_pt_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25b_glue_pt_rna.pdf"
    params:
        rna_colours=RNA_COLOURS,
        atac_colours=ATAC_COLOURS,
        shared_legend=False,
        rna_legend_rows=3,
        atac_legend_rows=3,
        panels=["rna"],
        square_panel=True,
        panel_size_cm=3.8,
        rna_title="snRNA-seq PT (%s nuclei),\njoint embedding",
        display_labels=DISPLAY_LABELS,
        width=5.6,
        height=7
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/a_coembedding.R"


# Supp Fig 25c: nuclei, Simpson index of sample shares, QC metrics and doublet enrichment per snATAC-seq PT
# cluster (per-nucleus metrics from exploratory.smk plot_atac_pt_cluster_qc_report, a fixed input); two tables
rule SuppFig25c_qc_data:
    input:
        metrics="results/ATAC/pt_cluster_qc_cell_metrics.csv",
        annotations="results/glue/all/coembedding_annotations.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25c_qc_boxes.csv",
        simpson_csv="results/figures/SupplementaryFigure25/SuppFig25c_qc_nuclei_simpson.csv"
    params:
        modality="ATAC",
        id_column="barcode",
        cluster_column="cluster",
        annotation_column="atac_cluster",
        sample_column="sample_ID",
        metric_labels={"nFrags": "Fragments (log10)", "TSSEnrichment": "TSS enrichment",
                       "NucleosomeRatio": "Nucleosome (log10)", "PromoterRatio": "Promoter ratio",
                       "BlacklistRatio": "Blacklist ratio", "DoubletEnrichment": "Doublet enrichment"},
        log10_metrics=["nFrags", "NucleosomeRatio"],
        colours=ATAC_COLOURS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25c_qc_data.R"


rule SuppFig25c_qc:
    input:
        csv=rules.SuppFig25c_qc_data.output.csv,
        simpson_csv=rules.SuppFig25c_qc_data.output.simpson_csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25c_qc.pdf"
    params:
        metric_labels={"nFrags": "Fragments (log10)", "TSSEnrichment": "TSS enrichment",
                       "NucleosomeRatio": "Nucleosome (log10)", "PromoterRatio": "Promoter ratio",
                       "BlacklistRatio": "Blacklist ratio", "DoubletEnrichment": "Doublet enrichment"},
        colours=ATAC_COLOURS,
        y_label="ATAC cluster",
        n_breaks=3,
        width=17,
        height=4.3
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25c_qc.R"


# Supp Fig 25d: fraction of snRNA-seq PT, aPT, aPT2 and other labels among the k = 100 nearest snRNA-seq neighbours of
# the three largest snATAC-seq PT clusters
rule SuppFig25d_knn_data:
    input:
        knn="results/glue/all/atac_cluster_rna_level2_knn_enrichment.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25d_knn.csv"
    params:
        atac_labels=LARGEST_CLUSTERS,
        rna_labels=list(RNA_COLOURS),
        display_labels=DISPLAY_LABELS,
        k=100
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/b_knn.R"


rule SuppFig25d_knn:
    input:
        source=rules.SuppFig25d_knn_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25d_knn.pdf"
    params:
        atac_labels=LARGEST_CLUSTERS,
        rna_labels=list(RNA_COLOURS),
        display_labels=DISPLAY_LABELS,
        k=100,
        width=5.5,
        height=4.4
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/b_knn.R"


# Supp Fig 25e: fraction of snATAC-seq PT clusters among the k = 100 nearest snATAC-seq neighbours of snRNA-seq PT,
# aPT and aPT2
rule SuppFig25e_atac_knn_data:
    input:
        knn="results/glue/all/rna_level2_atac_cluster_knn_composition.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25e_atac_knn.csv"
    params:
        rna_labels=list(RNA_COLOURS),
        atac_clusters=list(ATAC_COLOURS),
        display_labels=DISPLAY_LABELS,
        k=100
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25e_atac_knn_data.R"


rule SuppFig25e_atac_knn:
    input:
        csv=rules.SuppFig25e_atac_knn_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25e_atac_knn.pdf"
    params:
        rna_labels=list(RNA_COLOURS),
        atac_clusters=list(ATAC_COLOURS),
        display_labels=DISPLAY_LABELS,
        k=100,
        width=6,
        height=4.4
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/SupplementaryFigure25/suppfig25e_atac_knn.R"


# Supp Fig 25f: all snRNA-seq level-2 marker signatures (mean ULM score, z-scored per cluster) on the three largest
# snATAC-seq PT clusters
rule SuppFig25f_marker_enrichment_data:
    input:
        scores="results/ATAC/level2_marker_ulm_scores.csv",
        annotations="results/glue/all/coembedding_annotations.csv"
    output:
        csv="results/figures/SupplementaryFigure25/SuppFig25f_marker_enrichment.csv"
    params:
        atac_labels=LARGEST_CLUSTERS,
        display_labels=DISPLAY_LABELS
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/c_marker_enrichment.R"


rule SuppFig25f_marker_enrichment:
    input:
        source=rules.SuppFig25f_marker_enrichment_data.output.csv
    output:
        plot="plots/figures/SupplementaryFigure25/SuppFig25f_marker_enrichment.pdf"
    params:
        atac_labels=LARGEST_CLUSTERS,
        signatures=["PT", "aPT", "dPT", "TAL", "DCT", "CNT", "PC", "IC-A", "IC-B",
                    "EC", "POD", "PEC", "FIB", "VSM-P", "MES", "Immune"],
        display_labels=DISPLAY_LABELS,
        cell_width=2.3,
        width=5.1,
        height=4.8
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalGluePT/c_marker_enrichment.R"


rule all:
    input:
        rules.SuppFig25a_atac_umap.output.plot,
        rules.SuppFig25b_glue_pt_atac.output.plot,
        rules.SuppFig25b_glue_pt_rna.output.plot,
        rules.SuppFig25c_qc.output.plot,
        rules.SuppFig25d_knn.output.plot,
        rules.SuppFig25e_atac_knn.output.plot,
        rules.SuppFig25f_marker_enrichment.output.plot
