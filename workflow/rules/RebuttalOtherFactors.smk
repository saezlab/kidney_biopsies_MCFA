# RebuttalOtherFactors: interpretation of Factors 2-5 (R4-01, R2-07/08) on one A4 page.
# Panel PDFs and their scripts share a lettered name (scripts/figures/rebuttal/RebuttalOtherFactors/);
# assemble keys stay descriptive.
FACTOR3_VIEWS = ["Immune", "EC", "POD", "Stromal"]


# Mean SoupX soup profile (fraction of ambient counts per gene) over the MCFA samples.
rule soup_profile:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        soup_profile_dir="data/RNA/soupProfile"
    output:
        csv="results/rebuttal/other_factors/soup_profile.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/soup_profile.R"


# Standard snRNA-seq QC per sample over the nuclei passing QC
rule nuclei_qc:
    input:
        metadata="results/seurat/subset_high_quality/metadata.csv",
        csv="results/MCFA/factors_obs~hvg~5.csv"
    output:
        csv="results/rebuttal/other_factors/nuclei_qc_by_sample.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/nuclei_qc.R"


# Factor scores versus per-sample QC metrics (Pearson, BH within the QC metrics):
# SoupX rho and nuclei-level QC for the figure
rule qc_associations:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        qc=["results/rebuttal/soupx_rho_by_sample.csv", rules.nuclei_qc.output.csv]
    output:
        csv="results/rebuttal/other_factors/qc_pearson_correlations.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/qc_associations.R"


# GO cellular component "nuclear speck" genes (MSigDB via decoupler/OmniPath)
rule go_nuclear_speck:
    output:
        csv="results/rebuttal/other_factors/go_nuclear_speck.csv"
    params:
        geneset="GOCC_NUCLEAR_SPECK"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/rebuttal/msigdb_geneset.py"


# GENCODE v32, the annotation of the Cell Ranger GRCh38-2020-A reference (same gene names as the counts)
rule download_gencode_v32:
    output:
        gtf="results/reference/gencode.v32.primary_assembly.annotation.gtf.gz"
    params:
        url=(
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
            "release_32/gencode.v32.primary_assembly.annotation.gtf.gz"
        )
    script:
        "../scripts/glue/download_gencode.py"


# Gene class per loading gene: ribosomal protein, antisense lncRNA (GENCODE), GO nuclear speck
rule gene_classes:
    input:
        gtf=rules.download_gencode_v32.output.gtf,
        loadings="results/MCFA/loadings~hvg~5.csv",
        gene_set=rules.go_nuclear_speck.output.csv
    output:
        csv="results/rebuttal/other_factors/gene_classes.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/rebuttal/gene_classes.R"


# a-h are Supplementary Fig 4a-h (SupplementaryFigure4.smk), used by path in assemble


rule assemble:
    input:
        score_distributions="plots/figures/SupplementaryFigure4/SuppFig4a_factor_scores.pdf",
        associations="plots/figures/SupplementaryFigure4/SuppFig4b_associations.pdf",
        robustness="plots/figures/SupplementaryFigure4/SuppFig4c_factor_robustness.pdf",
        factor2_r2="plots/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.pdf",
        factor3_soup="plots/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.pdf",
        factor4_umi="plots/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.pdf",
        factor4_loadings="plots/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.pdf",
        factor5_toploadings="plots/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.pdf"
    output:
        plot="plots/figures/RebuttalOtherFactors/RebuttalOtherFactors.pdf"
    params:
        rows=[["score_distributions", "associations"], ["robustness"], ["factor2_r2", "factor3_soup"],
              ["factor4_umi", "factor4_loadings", "factor5_toploadings"]],
        letters={"score_distributions": "a", "associations": "b", "robustness": "c", "factor2_r2": "d",
                 "factor3_soup": "e", "factor4_umi": "f", "factor4_loadings": "g", "factor5_toploadings": "h"}
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot


# Binned alternative, from published data only: panel b replaced by its binned version (Supp Fig 4b binned)
use rule assemble as assemble_binned with:
    input:
        score_distributions="plots/figures/SupplementaryFigure4/SuppFig4a_factor_scores.pdf",
        associations="plots/figures/SupplementaryFigure4/SuppFig4b_associations_binned.pdf",
        robustness="plots/figures/SupplementaryFigure4/SuppFig4c_factor_robustness.pdf",
        factor2_r2="plots/figures/SupplementaryFigure4/SuppFig4d_factor2_r2.pdf",
        factor3_soup="plots/figures/SupplementaryFigure4/SuppFig4e_factor3_soup.pdf",
        factor4_umi="plots/figures/SupplementaryFigure4/SuppFig4f_factor4_umi.pdf",
        factor4_loadings="plots/figures/SupplementaryFigure4/SuppFig4g_factor4_loadings.pdf",
        factor5_toploadings="plots/figures/SupplementaryFigure4/SuppFig4h_factor5_loadings.pdf"
    output:
        plot="plots/figures/RebuttalOtherFactors/RebuttalOtherFactors_binned.pdf"


rule binned:
    input:
        rules.assemble_binned.output.plot
