# Creation of the snATAC-seq ArchR project data/ATAC/proj_peaks2_clean and its exports: the peak and gene
# score matrices (data/ATAC/peak_mat2.h5ad, data/ATAC/gene_score_matrix.h5ad) and the UMAP coordinates and
# Harmony LSI (results/ATAC/archr/).
# Ported from https://github.com/saezlab/kidney_biopsies_ArchR (commit 8374b03) and
# reduced to the steps that the published objects depend on.
#
# The raw fragment files cannot be shared, so the rules up to clean_project document how the project
# was made; they are not expected to be run. The project is published without ArrowFiles/ and
# GroupCoverages/ (which hold the fragments) and downstream rules read it with ancient(). When the outputs
# exist, Snakemake does not schedule these rules, even though their raw inputs are missing.
# export_coordinates and retrieve_harmony_lsi load the project with scripts/ArchR/load_project.R, which
# does not need the arrow files; the peak and gene score matrices do need them, so they are published in
# data/ATAC/ with the project.
#
# proj_unfiltered and proj_2 were originally built with the conda environment in
# workflow/envs/ArchR/ (R 4.1.2, ArchR dev branch, built with a post-deploy script);
# the later steps used the ArchR 1.0.3 container in config["containers"]["archr"].
#
# Rules on proj_2 modify the project in place and write a flag file, because
# Snakemake cannot use the same path as input and output.

import glob
import re

# Find sample IDs for which we have ATAC data
SAMPLES = glob.glob("data/Samples/*/ATAC/fragments.tsv.gz")
IDS = [re.search(r"(?<=Samples/).*?(?=/ATAC)", k).group(0) for k in SAMPLES]


rule create_archr_project:
    """Create arrow files and the unfiltered ArchR project from fragment files."""
    input:
        files=expand("data/Samples/{id}/ATAC/fragments.tsv.gz", id=IDS)
    output:
        output_dir=directory("results/ATAC/archr/proj_unfiltered"),
        qc_dir=directory("results/ATAC/archr/QualityControl")
    params:
        arrow_files_dir="results/ATAC/archr/ArrowFiles"
    threads: 24
    resources:
        mem_mb=50000,
        runtime=300
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_createArchRproject.R"


rule doublet_filtering:
    """Score and filter doublets (LSIMethod 2), giving proj_2."""
    input:
        project_path="results/ATAC/archr/proj_unfiltered"
    output:
        output_dir=directory("results/ATAC/archr/proj_2"),
        qc_dir=directory("results/ATAC/archr/QualityControl_2"),
        flag_file="results/ATAC/archr/flags/doubletFiltering_2.txt"
    params:
        lsi_method=2,
        proj_qc_dir="results/ATAC/archr/QualityControl"
    threads: 24
    resources:
        mem_mb=50000,
        runtime=300
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_doubletFiltering.R"


rule dimensionality_reduction:
    """Iterative LSI, Harmony by sample, clustering and UMAP on proj_2 (in place)."""
    input:
        project_path=ancient("results/ATAC/archr/proj_2"),
        flag_file="results/ATAC/archr/flags/doubletFiltering_2.txt"
    output:
        clusters_csv="results/ATAC/archr/clusters.csv",
        flag_file="results/ATAC/archr/flags/dimensionalityReduction.txt"
    threads: 24
    resources:
        mem_mb=50000,
        runtime=120
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_dimensionalityReduction.R"


rule add_annotations:
    """Add the per-nucleus subclusters (cluster) to proj_2 (in place)."""
    input:
        project_path=ancient("results/ATAC/archr/proj_2"),
        flag_file="results/ATAC/archr/flags/dimensionalityReduction.txt",
        # The ATAC subclustering that defined these clusters is not part of the public code
        csv=ancient("data/ATAC/cell_clusters.csv")
    output:
        flag_file="results/ATAC/archr/flags/addAnnotations.txt"
    params:
        columns=["cluster"]
    threads: 24
    resources:
        mem_mb=30000,
        runtime=120
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_addAnnotations.R"


rule generate_peaks:
    """Keep annotated clusters, call reproducible peaks per cluster, add the peak matrix and motif annotations."""
    input:
        project_path=ancient("results/ATAC/archr/proj_2"),
        flag_file="results/ATAC/archr/flags/addAnnotations.txt",
        # Only the set of clusters is used; later edits of level1 names must not re-call peaks
        annotation_csv=ancient("config/ATAC_level1_annotations.csv")
    output:
        output_dir=directory("data/ATAC/proj_peaks2")
    params:
        name_clusters="cluster"
    threads: 24
    resources:
        mem_mb=90000,
        runtime=240
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_generatePeaks.R"


rule clean_project:
    """Copy of proj_peaks2 without nuclei from samples outside the final metadata (BKVAN, KIN)."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2"),
        metadata=ancient("results/metadata/sample_metadata_public.csv")
    output:
        output_dir=directory("data/ATAC/proj_peaks2_clean")
    params:
        # Redundant columns added by hand or by label transfer; original ArchR QC columns are kept
        drop_columns=["diseaseNames", "FragmentSizeDistribution", "TSSbyUniqueFragments",
                      "DoubletProjection", "median_fragmentsQC",
                      "level1", "clean_label", "cluster_label", "label_transfer",
                      "predictedCell_Un", "predictedGroup_Un", "predictedScore_Un",
                      "celltypexsample", "cell"],
        group_by="cluster"
    threads: 24
    resources:
        mem_mb=90000,
        runtime=480
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_cleanProject.R"


rule export_coordinates:
    """Export the UMAP coordinates of the clean project."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean")
    output:
        csv="results/ATAC/archr/coordinates.csv"
    resources:
        mem_mb=30000,
        runtime=30
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_exportCoordinates.R"


rule retrieve_harmony_lsi:
    """Export the HarmonyLeiden reduced dimensions of the clean project."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean")
    output:
        csv="results/ATAC/archr/harmony_lsi.csv"
    threads: 24
    resources:
        mem_mb=50000,
        runtime=60
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_retrieveHarmonyLSI.R"


rule extract_gene_score_matrix:
    """Export the gene score matrix of the clean project to h5."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean"),
        support_functions="workflow/scripts/ArchR/archr_support_functions.R"
    output:
        h5=temp("results/ATAC/archr/gene_score_matrix.h5")
    threads: 24
    resources:
        mem_mb=50000,
        runtime=120
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_extractGeneScoreMatrix.R"


rule gene_score_matrix_to_h5ad:
    """Convert the gene score matrix to h5ad, adding the UMAP coordinates."""
    input:
        h5="results/ATAC/archr/gene_score_matrix.h5",
        coords="results/ATAC/archr/coordinates.csv"
    output:
        h5ad="data/ATAC/gene_score_matrix.h5ad"
    params:
        group="GeneScores"
    threads: 24
    resources:
        mem_mb=50000,
        runtime=120
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ArchR/archr_h5_to_h5ad.py"


rule retrieve_peak_matrix:
    """Export the peak matrix of the clean project to h5."""
    input:
        project_path=ancient("data/ATAC/proj_peaks2_clean")
    output:
        h5="results/ATAC/archr/peak_mat2.h5"
    threads: 24
    resources:
        mem_mb=90000,
        runtime=120
    container:
        config["containers"]["archr"]
    script:
        "../scripts/ArchR/archr_retrievePeakMatrix.R"


rule peak_matrix_to_h5ad:
    """Convert the peak matrix to h5ad with raw counts in layers['counts']."""
    input:
        h5="results/ATAC/archr/peak_mat2.h5"
    output:
        h5ad="data/ATAC/peak_mat2.h5ad"
    threads: 8
    resources:
        mem_mb=10000,
        runtime=60
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ArchR/archr_peak_to_h5ad.py"
