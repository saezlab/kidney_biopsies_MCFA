# GLUE co-embedding of snRNA-seq and snATAC-seq, trained in two variants: all samples and nuclei
# (ED Fig 1, Supp Fig 25), and without the control_AKI samples (both modalities) and ATAC pt_C5 (ED Fig 3).
# ATAC inputs are the exports of data/ATAC/proj_peaks2_clean (ArchR.smk).
GLUE_VARIANTS = {
    "all": {"exclude_atac_clusters": [], "exclude_diseases": []},
    "no_control_AKI_no_pt_C5": {"exclude_atac_clusters": ["pt_C5"], "exclude_diseases": ["control_AKI"]},
}

wildcard_constraints:
    variant="|".join(GLUE_VARIANTS)


rule download_gencode:
    output:
        gtf="results/reference/gencode.v38.primary_assembly.annotation.gtf.gz"
    params:
        url=(
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
            "release_38/gencode.v38.primary_assembly.annotation.gtf.gz"
        )
    script:
        "../scripts/glue/download_gencode.py"


#snakemake --cores 8 glue_all --software-deployment-method conda apptainer --rerun-triggers mtime --resources gpu=1
rule run_glue:
    input:
        rna_h5ad="results/seurat/subset_high_quality/adata_20260717.h5ad",
        atac_h5ad=ancient("data/ATAC/peak_mat2.h5ad"),
        atac_lsi_csv=ancient("results/ATAC/archr/harmony_lsi.csv"),
        gtf="results/reference/gencode.v38.primary_assembly.annotation.gtf.gz",
        # ancient: a metadata rebuild should not trigger GPU retraining
        metadata=ancient("results/metadata/sample_metadata_public.csv")
    output:
        csv="results/glue/{variant}/coembedding.csv",
        model_dir=directory("results/glue/{variant}/model")
    params:
        cuda_device=config["glue"]["cuda_device"],
        exclude_atac_clusters=lambda wildcards: GLUE_VARIANTS[wildcards.variant]["exclude_atac_clusters"],
        exclude_diseases=lambda wildcards: GLUE_VARIANTS[wildcards.variant]["exclude_diseases"]
    resources:
        gpu=1
    conda:
        "../envs/glue.yaml"
    script:
        "../scripts/glue/run_glue.py"


rule compute_coembedding_umap:
    input:
        csv="results/glue/{variant}/coembedding.csv"
    output:
        coords="results/glue/{variant}/coembedding_umap.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/compute_coembedding_umap.py"


rule annotate_coembedding:
    """RNA level2 and ATAC cluster labels of the co-embedded cells."""
    input:
        coords="results/glue/{variant}/coembedding_umap.csv",
        rna_annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        atac_annotations=ancient("data/ATAC/cell_clusters.csv")
    output:
        csv="results/glue/{variant}/coembedding_annotations.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/annotate_coembedding.py"


rule compute_atac_cluster_rna_knn_composition:
    """Measure RNA level2 kNN composition around ATAC clusters in 30D GLUE space."""
    input:
        coembedding="results/glue/{variant}/coembedding.csv",
        annotations="results/glue/{variant}/coembedding_annotations.csv"
    output:
        composition="results/glue/{variant}/atac_cluster_rna_level2_knn_composition.csv",
        enrichment="results/glue/{variant}/atac_cluster_rna_level2_knn_enrichment.csv",
        summary="results/glue/{variant}/atac_cluster_rna_level2_knn_summary.csv",
        heatmaps="plots/glue/{variant}/atac_cluster_rna_level2_knn_heatmaps.pdf"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/compute_atac_cluster_rna_knn_composition.py"


rule compute_dpt_rna_atac_knn_composition:
    """Summarize ATAC nearest neighbors of RNA dPT cells in 30D GLUE space."""
    input:
        coembedding="results/glue/{variant}/coembedding.csv",
        rna_annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        atac_annotations=ancient("data/ATAC/cell_clusters.csv"),
        atac_level1_annotations="config/ATAC_level1_annotations.csv"
    output:
        composition="results/glue/{variant}/dpt_rna_atac_knn_composition.csv",
        summary="results/glue/{variant}/dpt_rna_atac_knn_summary.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/compute_dpt_rna_atac_knn_composition.py"


rule compute_rna_atac_knn_composition:
    """Measure ATAC cluster kNN composition around RNA level2 labels in 30D GLUE space."""
    input:
        coembedding="results/glue/{variant}/coembedding.csv",
        annotations="results/glue/{variant}/coembedding_annotations.csv"
    output:
        composition="results/glue/{variant}/rna_level2_atac_cluster_knn_composition.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/compute_rna_atac_knn_composition.py"


rule glue_for_pseudotime:
    """Export PT cells and annotations from the GLUE latent embedding."""
    input:
        csv="results/glue/{variant}/coembedding.csv",
        rna_annotations="results/seurat/subset_high_quality/metadata_annotations.csv",
        atac_annotations=ancient("data/ATAC/cell_clusters.csv"),
        rna_level1_annotations="config/RNA_level1_annotations.csv",
        atac_level1_annotations="config/ATAC_level1_annotations.csv"
    output:
        csv="results/glue/{variant}/glue_for_pseudotime.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/glue/glue_for_pseudotime.py"


