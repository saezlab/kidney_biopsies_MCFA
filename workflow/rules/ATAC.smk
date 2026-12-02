# The ArchR project data/ATAC/proj_peaks2_clean, the peak and gene score matrices (data/ATAC/) and the other
# exports (results/ATAC/archr/) are created in ArchR.smk and read here with ancient().
# Cluster per nucleus: data/ATAC/cell_clusters.csv, the 63,386 nuclei of the clean project. The ArchR project
# was annotated from a version that also listed 505 nuclei of samples K116, K118 and K122, which the clean
# project leaves out (archived in data/archive/2026-12-02/ATAC/). Level 1 labels are joined from
# config/ATAC_level1_annotations.csv.

MARKER_ULM_INPUTS = {
    "level1": "results/seurat/subset_high_quality/markers/findallmarkers_level1.csv",
    "level2": "results/seurat/subset_high_quality/markers/findallmarkers_level2.csv",
}

MARKER_ULM_LEVELS = "|".join(MARKER_ULM_INPUTS.keys())


rule atac_marker_ulm:
    """Score ATAC gene scores against RNA marker signatures with ULM."""
    input:
        h5ad=ancient("data/ATAC/gene_score_matrix.h5ad"),
        markers_csv=lambda wildcards: MARKER_ULM_INPUTS[wildcards.level]
    output:
        scores="results/ATAC/{level}_marker_ulm_scores.csv",
        pvals="results/ATAC/{level}_marker_ulm_pvals.csv"
    wildcard_constraints:
        level=MARKER_ULM_LEVELS
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ATAC/marker_ulm.py"


rule pt_cluster_qc_metrics:
    """Per-nucleus ArchR QC metrics of the snATAC-seq PT clusters, from the gene score h5ad /obs (Supp Fig 25c)."""
    input:
        h5ad=ancient("data/ATAC/gene_score_matrix.h5ad"),
        annotations="data/ATAC/cell_clusters.csv"
    output:
        csv="results/ATAC/pt_cluster_qc_cell_metrics.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ATAC/pt_cluster_qc_metrics.py"


rule motif_enrichment:
    """Compute level1 ATAC marker motif enrichment from an ArchR project (cohort nuclei only)."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean"),
        annotation_csv="config/ATAC_level1_annotations.csv"
    output:
        rds="results/ATAC/enrich_motifs.rds",
        marker_peaks="results/ATAC/level1_marker_peaks.rds"
    params:
        cluster_column="cluster",
        level1_column="level1",
        group_by="level1_config"
    threads: 24
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/motif_enrichment.R"


# PT (pt_C3) versus aPT (pt_C6) differential accessibility: limma-voom on donor x state pseudobulks.
rule export_peak_annotation:
    """Export the ArchR peak set and its annotation, keyed by chr_start_end peak ID."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean")
    output:
        csv="results/ATAC/peak_annotation.csv.gz"
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/export_peak_annotation.R"


rule export_motif_matches:
    """Export the ArchR Motif match matrix of the peak set, keyed by peak ranges."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean")
    output:
        rds="results/ATAC/motif_matches.rds"
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/export_motif_matches.R"


rule pt_apt_pseudobulk:
    """Sum PT and aPT peak counts per donor and state, over peaks detected in >= 1% of PT/aPT nuclei, without
    the control_AKI samples."""
    input:
        h5ad=ancient("data/ATAC/peak_mat2.h5ad"),
        metadata=ancient("results/metadata/sample_metadata_public.csv")
    output:
        counts="results/ATAC/PT_aPT_pseudobulk/counts.csv.gz",
        samples="results/ATAC/PT_aPT_pseudobulk/samples.csv",
        detection="results/ATAC/PT_aPT_pseudobulk/peak_detection.csv.gz"
    params:
        states={"pt_C3": "PT", "pt_C6": "aPT"},
        min_cells=20,
        min_detection=0.01,
        exclude_diseases=["control_AKI"]
    resources:
        mem_mb=64000
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/ATAC/pt_apt_pseudobulk.py"


rule pt_apt_pseudobulk_da:
    """Test aPT versus PT accessibility within donors with limma-voom (~ donor + state)."""
    input:
        counts="results/ATAC/PT_aPT_pseudobulk/counts.csv.gz",
        samples="results/ATAC/PT_aPT_pseudobulk/samples.csv",
        annotation="results/ATAC/peak_annotation.csv.gz",
        limma_script="workflow/scripts/ATAC/pseudobulk_limma.R"
    output:
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    params:
        fdr_max=0.05,
        log2fc_min=0.5
    resources:
        mem_mb=16000
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/ATAC/pt_apt_pseudobulk_da.R"


rule pt_apt_da_motif_enrichment:
    """Motif enrichment in aPT-open and PT-open DA peaks against all tested peaks."""
    input:
        motif_matches="results/ATAC/motif_matches.rds",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        alignment_script="workflow/scripts/ATAC/align_peak_rows.R"
    output:
        apt_rds="results/ATAC/PT_aPT_pseudobulk_DA_aPT_open_motif_enrichment.rds",
        pt_rds="results/ATAC/PT_aPT_pseudobulk_DA_PT_open_motif_enrichment.rds"
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/pt_apt_da_motif_enrichment.R"


rule export_da_motif_enrichment:
    """Motif enrichment in aPT-open and PT-open DA peaks as one table (Supplementary Data 4)."""
    input:
        apt_rds=rules.pt_apt_da_motif_enrichment.output.apt_rds,
        pt_rds=rules.pt_apt_da_motif_enrichment.output.pt_rds
    output:
        csv="results/ATAC/PT_aPT_pseudobulk_DA_motif_enrichment.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/ATAC/export_da_motif_enrichment.R"


# Peak-to-gene definition: the nearest gene of ArchR promoter peaks
DA_LINK_DEFINITIONS = ["promoter"]
GENE_RANKINGS = {
    "factor1": "results/MCFA/loadings~hvg~5.csv",
    "de": "results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz",
}


rule da_linked_gene_sets:
    """Genes linked to aPT-open / PT-open DA peaks by ArchR promoter assignment."""
    input:
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    output:
        gene_sets="results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv"
    resources:
        mem_mb=16000
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/ATAC/da_linked_gene_sets.py"


rule da_linked_gene_gsea:
    """Preranked GSEA of the DA-linked gene sets along PT Factor 1 loadings or the DE t-statistic."""
    input:
        gene_sets="results/ATAC/PT_aPT_DA_linked_genes/gene_sets.csv",
        scores=lambda wildcards: GENE_RANKINGS[wildcards.ranking]
    output:
        csv="results/ATAC/PT_aPT_DA_linked_genes/gsea_{ranking}.csv",
        plots=expand("plots/ATAC/PT_aPT_DA_linked_genes/gsea_{{ranking}}_{definition}.pdf",
                     definition=DA_LINK_DEFINITIONS)
    wildcard_constraints:
        ranking="|".join(GENE_RANKINGS)
    params:
        n_perm=100000,
        seed=42
    resources:
        mem_mb=16000
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/ATAC/da_linked_gene_gsea.py"




rule da_linked_peak_motif_enrichment:
    """Motif enrichment in DA promoter peaks linked to a DE gene of the same direction, against linkable peaks."""
    input:
        motif_matches="results/ATAC/motif_matches.rds",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        de_csv="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz",
        alignment_script="workflow/scripts/ATAC/align_peak_rows.R"
    output:
        apt_rds="results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_aPT_open.rds",
        pt_rds="results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_PT_open.rds",
        csv="results/ATAC/PT_aPT_DA_linked_genes/motifs_promoter_peaks.csv"
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/da_linked_peak_motif_enrichment.R"


rule da_de_peak_gene_table:
    """DA promoter peaks linked to DE genes, with statistics, PT Factor 1 loadings and motifs; NF-kB candidates."""
    input:
        motif_matches="results/ATAC/motif_matches.rds",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        de_csv="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz",
        loadings="results/MCFA/loadings~hvg~5.csv",
        alignment_script="workflow/scripts/ATAC/align_peak_rows.R"
    output:
        csv="results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz",
        candidates="results/ATAC/PT_aPT_DA_linked_genes/nfkb_candidates.csv",
        promoter_share="results/ATAC/PT_aPT_DA_linked_genes/promoter_peak_de_share.csv"
    params:
        log2fc_min=1,
        fdr_max=0.05,
        n_top=25
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/da_de_peak_gene_table.R"


rule da_nfkb_motif_peak_types:
    """Promoter, exonic, intronic and distal shares of DA peaks with and without an NF-kB family motif."""
    input:
        motif_matches="results/ATAC/motif_matches.rds",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        alignment_script="workflow/scripts/ATAC/align_peak_rows.R"
    output:
        csv="results/ATAC/PT_aPT_DA_nfkb_motif_peak_types.csv",
        peaks="results/ATAC/PT_aPT_DA_nfkb_motif_peaks.csv"
    resources:
        mem_mb=32000
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ATAC/da_nfkb_motif_peak_types.R"


rule da_nfkb_motif_summary:
    """Shares of NF-kB-motif DA peaks per direction and peak type, and NF-kB aPT-open peaks linked to aPT-up genes."""
    input:
        peak_types=rules.da_nfkb_motif_peak_types.output.csv,
        peak_gene_table="results/ATAC/PT_aPT_DA_linked_genes/peak_gene_table.csv.gz"
    output:
        summary="results/ATAC/PT_aPT_DA_nfkb_motif_summary.csv",
        linked="results/ATAC/PT_aPT_DA_nfkb_linked_counts.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/ATAC/da_nfkb_motif_summary.R"


rule da_peak_genomic_context:
    """ArchR peak type (promoter, exonic, intronic, distal) of PT-open and aPT-open DA peaks vs tested peaks."""
    input:
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    output:
        csv="results/ATAC/PT_aPT_DA_genomic_context.csv",
        plot="plots/ATAC/PT_aPT_DA_genomic_context.pdf"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/ATAC/da_peak_genomic_context.R"


