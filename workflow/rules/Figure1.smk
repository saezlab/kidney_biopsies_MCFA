# Figure 1: cohort, clinical follow-up and single-nucleus atlas.
# Each panel has a *_data rule that writes its source data to results/figures/Figure1/ and a plot
# rule that draws the panel from that CSV only.


# Fig 1b: modalities (snRNA-seq, snATAC-seq, Xenium) available per patient, grouped by disease,
# with biopsy age and follow-up in 5-year bins below
rule Fig1b_modalities_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/Figure1/Fig1b_modalities.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1b_modalities_data.R"


rule Fig1b_modalities:
    input:
        csv=rules.Fig1b_modalities_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1b_modalities.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1b_modalities.R"


# Fig 1c: follow-up after biopsy (years) per disease group, boxplot with jittered samples
rule Fig1c_followup_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/Figure1/Fig1c_followup.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure1/fig1c_followup_data.R"


rule Fig1c_followup:
    input:
        csv=rules.Fig1c_followup_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1c_followup.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure1/fig1c_followup.R"


# Fig 1d: endpoints reached (yes / no / NA) per disease group. The panel in the manuscript is a
# hand-styled version of this table; the source data is the same.
rule Fig1d_endpoints_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/Figure1/Fig1d_endpoints.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1d_endpoints_data.R"


rule Fig1d_endpoints:
    input:
        csv=rules.Fig1d_endpoints_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1d_endpoints.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1d_endpoints.R"


# Fig 1e: eGFR at biopsy versus eGFR slope, coloured by disease; triangles mark kidney
# replacement therapy within 4 years
rule Fig1e_egfr_vs_slope_data:
    input:
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/figures/Figure1/Fig1e_egfr_vs_slope.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure1/fig1e_egfr_vs_slope_data.R"


rule Fig1e_egfr_vs_slope:
    input:
        csv=rules.Fig1e_egfr_vs_slope_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1e_egfr_vs_slope.pdf"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/Figure1/fig1e_egfr_vs_slope.R"


# Fig 1f: snRNA-seq UMAP of the high-quality subset, coloured by level2 and labelled by level1
# and level2 (dPT shown as aPT2)
rule Fig1f_rna_umap_data:
    input:
        umap="results/seurat/subset_high_quality/umap_embeddings.csv",
        metadata="results/seurat/subset_high_quality/metadata.csv",
        annotation_csv="config/RNA_level1_annotations.csv"
    output:
        csv="results/figures/Figure1/Fig1f_rna_umap.csv"
    params:
        cluster_column="SCT_snn_res.0.6"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1f_rna_umap_data.R"


rule Fig1f_rna_umap:
    input:
        csv=rules.Fig1f_rna_umap_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1f_rna_umap.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1f_rna_umap.R"


# Fig 1g: snATAC-seq UMAP of all nuclei (including pt_C5), coloured and labelled by the level1
# labels shared with snRNA-seq
rule Fig1g_atac_umap_data:
    input:
        coords=ancient("results/ATAC/archr/coordinates.csv"),
        annotations="data/ATAC/cell_clusters.csv",
        annotation_csv="config/ATAC_level1_annotations.csv"
    output:
        csv="results/figures/Figure1/Fig1g_atac_umap.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1g_atac_umap_data.R"


rule Fig1g_atac_umap:
    input:
        csv=rules.Fig1g_atac_umap_data.output.csv
    output:
        plot="plots/figures/Figure1/Fig1g_atac_umap.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/figures/Figure1/fig1g_atac_umap.R"


rule all:
    input:
        rules.Fig1b_modalities.output.plot,
        rules.Fig1c_followup.output.plot,
        rules.Fig1d_endpoints.output.plot,
        rules.Fig1e_egfr_vs_slope.output.plot,
        rules.Fig1f_rna_umap.output.plot,
        rules.Fig1g_atac_umap.output.plot
