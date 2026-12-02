# Fine-mapped eGFR GWAS variants (Sergio; CARMA set and GTEx kidney eQTLs received 22 Oct 2026) in PT/aPT
# chromatin (R1-09). Sergio's files use hg38 coordinates and no ArchR peak IDs, so overlaps use genomic coordinates.

rule gwas_variant_da_overlap:
    """Classify all fine-mapped eGFR variants by the PT/aPT pseudobulk DA call of the ArchR peak they fall in; peak-level enrichment vs ns peaks."""
    input:
        variants="data/GWAS/carma_variants_canonical_1bp_hg38.tsv",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz",
        annotation="results/ATAC/peak_annotation.csv.gz"
    output:
        csv="results/GWAS/egfr_variants_PT_aPT_DA.csv",
        summary="results/GWAS/egfr_variants_PT_aPT_DA_summary.csv",
        enrichment="results/GWAS/egfr_variants_PT_aPT_DA_enrichment.csv",
        adjusted="results/GWAS/egfr_variants_PT_aPT_DA_enrichment_adjusted.csv"
    params:
        pip_min=0.1
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/GWAS/variant_da_peak_overlap.R"


rule gwas_eqtl_da_enrichment:
    """Peak-level enrichment of GTEx kidney eQTL variants (all significant, or lead) in aPT-open / PT-open vs ns peaks (R1-10)."""
    input:
        eqtl="data/GWAS/gtex_kidney_eqtl_pairs_clean.tsv.gz",
        csv="results/ATAC/PT_aPT_pseudobulk_DA.csv.gz"
    output:
        enrichment="results/GWAS/eqtl_PT_aPT_DA_enrichment.csv",
        adjusted="results/GWAS/eqtl_PT_aPT_DA_enrichment_adjusted.csv"
    params:
        ma_samples_min=2
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/GWAS/eqtl_da_peak_enrichment.R"


rule gwas_variant_target_genes:
    """Putative target genes of fine-mapped variants in tested PT/aPT peaks: ArchR promoter links and GTEx kidney eQTLs, with DE and Factor 1."""
    input:
        variants="results/GWAS/egfr_variants_PT_aPT_DA.csv",
        eqtl="data/GWAS/gtex_kidney_eqtl_pairs_clean.tsv.gz",
        de_csv="results/seurat/subset_high_quality/PT_aPT_pseudobulk_DE.csv.gz",
        loadings="results/MCFA/loadings~hvg~5.csv"
    output:
        csv="results/GWAS/egfr_variant_target_genes.csv",
        summary="results/GWAS/egfr_variant_target_genes_summary.csv"
    params:
        pip_min=0.1,
        ma_samples_min=2
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/GWAS/variant_target_genes.R"


rule all:
    input:
        rules.gwas_variant_da_overlap.output,
        rules.gwas_variant_target_genes.output,
        rules.gwas_eqtl_da_enrichment.output
