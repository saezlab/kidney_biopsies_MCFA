rule summarize_expression:
    input:
        rds="results/seurat/subset_high_quality/sct_harmony.rds",
        metadata="results/seurat/subset_high_quality/metadata.csv",
        annotations="config/RNA_level1_annotations.csv",
        markers="results/seurat/subset_high_quality/markers/findallmarkers_level2.csv"
    output:
        csv="results/rebuttal/expression.csv",
        markers_csv="results/rebuttal/dpt_markers.csv"
    resources:
        mem_mb=200000
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/rebuttal/summarize_expression.R"


# Exact biopsy age in years (not published): samples and correlations of Supplementary Fig 3d; cannot be rebuilt
# from the published files
rule summarize_metadata:
    input:
        metadata="results/seurat/subset_high_quality/metadata.csv",
        annotations="config/RNA_level1_annotations.csv",
        sample_metadata="results/metadata/sample_metadata_exact_ages.csv",
        soupx_rho="results/rebuttal/soupx_rho_by_sample.csv"
    output:
        samples="results/rebuttal/samples.csv",
        correlations="results/rebuttal/correlations.csv"
    params:
        biopsy_age="years"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/rebuttal/summarize_metadata.R"


# Published metadata only, biopsy age in 5-year bins: QC per cell type (Supplementary Fig 3c), dPT summary, and the
# binned samples and correlations of the binned Supplementary Fig 3d
use rule summarize_metadata as summarize_metadata_binned with:
    input:
        metadata="results/seurat/subset_high_quality/metadata.csv",
        annotations="config/RNA_level1_annotations.csv",
        sample_metadata="results/metadata/sample_metadata_public.csv",
        soupx_rho="results/rebuttal/soupx_rho_by_sample.csv"
    output:
        qc="results/rebuttal/qc.csv",
        samples="results/rebuttal/samples_binned.csv",
        correlations="results/rebuttal/correlations_binned.csv",
        summary="results/rebuttal/dpt_summary.csv"
    params:
        biopsy_age="bin"


# R2-10 / R4-03: factor scores versus SoupX ambient RNA contamination fraction
rule factor_soupx_rho:
    input:
        csv="results/MCFA/factors_obs~hvg~5.csv",
        rho=expand("data/RNA/SoupX/{sample}/rho.txt", sample=config["rna_pass_qc"])
    output:
        csv="results/rebuttal/factor_soupx_rho.csv",
        samples="results/rebuttal/soupx_rho_by_sample.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/factor_soupx_rho.R"


# R4-01: variance explained and associations per factor
rule factor_overview:
    input:
        r2="results/MCFA/r2_total~hvg~5.csv",
        pearson="results/MCFA/metadata_pearson_correlations.csv",
        anova="results/MCFA/metadata_anova.csv",
        clr="results/MCFA/clr_pearson_correlations.csv"
    output:
        csv="results/rebuttal/factor_overview.csv"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/factor_overview.R"


# R2-09: per-disease five-factor refits (one disease plus the controls) on their own HVGs (hvgsub), compared with
# the all-sample model on the union of HVGs. The base is the union all-sample model with its factors renamed after
# the original model (union_factor_mapping, RebuttalDiseaseRefits.smk); the refits' genes are all in that model
rule compare_disease_refit_union:
    input:
        base_scores="results/rebuttal/disease_refits_union/full_model/scores.csv",
        base_loadings="results/rebuttal/disease_refits_union/full_model/loadings.csv",
        factors_obs="results/MCFA/factors_obs~hvgsub~5~exclude-{refit}.csv",
        loadings="results/MCFA/loadings~hvgsub~5~exclude-{refit}.csv",
        r2="results/MCFA/r2_total~hvgsub~5~exclude-{refit}.csv"
    output:
        factors="results/rebuttal/disease_refits_union/{refit}_factors.csv",
        loading_correlations="results/rebuttal/disease_refits_union/{refit}_loading_correlations.csv"
    wildcard_constraints:
        refit="(FSGS|IgAN|MN|DN|TIN)_control"
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/rebuttal/compare_disease_refit.R"


# R4-01: the refit without K68 (the sample that drives Factor 2), compared with full-model Factor 1
use rule compare_disease_refit_union as compare_sensitivity_refit with:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        factors_obs="results/MCFA/factors_obs~hvg~5~exclude-{exclude}.csv",
        loadings="results/MCFA/loadings~hvg~5~exclude-{exclude}.csv",
        r2="results/MCFA/r2_total~hvg~5~exclude-{exclude}.csv"
    output:
        factors="results/rebuttal/sensitivity_refits/{exclude}_factors.csv",
        loading_correlations="results/rebuttal/sensitivity_refits/{exclude}_loading_correlations.csv"
    wildcard_constraints:
        exclude="K68"
