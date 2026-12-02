# Associations between biopsy age (results/metadata/sample_metadata_exact_ages.csv's
# biopsy_age_years, relative to 31 Dec 2021) and snRNA-seq quality metrics and
# MCFA factor scores (Spearman), used by Supplementary Figs 2c and 6.
#


rule summarize_rna_qc_by_biopsy_age:
    input:
        metadata="results/seurat/subset_high_quality/metadata.csv",
        patient_metadata="results/metadata/sample_metadata_exact_ages.csv"
    output:
        summary="results/biopsy_age/rna_qc_by_sample.csv",
        stats="results/biopsy_age/rna_qc_kruskal.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/summarize_rna_qc_by_biopsy_age.R"


rule join_factor_scores_with_biopsy_age:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        patient_metadata="results/metadata/sample_metadata_exact_ages.csv"
    output:
        csv="results/biopsy_age/factors_obs_with_age_bin.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/join_factor_scores_with_biopsy_age.R"


rule test_rna_qc_biopsy_age_years_correlation:
    input:
        summary="results/biopsy_age/rna_qc_by_sample.csv"
    output:
        stats="results/biopsy_age/rna_qc_spearman.csv"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/test_rna_qc_biopsy_age_years_correlation.R"


rule test_factor_biopsy_age_years_correlation:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin.csv"
    output:
        stats="results/biopsy_age/factor_age_spearman.csv"
    params:
        exclude_conditions=[]
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/test_factor_biopsy_age_years_correlation.R"


# Controls all date from 2000, so they alone can drive a factor-age association.
rule test_factor_biopsy_age_years_correlation_disease_only:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin.csv"
    output:
        stats="results/biopsy_age/factor_age_spearman_disease_only.csv"
    params:
        exclude_conditions=["control", "control_AKI"]
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/test_factor_biopsy_age_years_correlation.R"


# MOFA sensitivity: does the eGFR-linked Factor1 program persist when a
# biopsy-age subset is excluded and MOFA is refit from scratch?
# results/MCFA/model~hvg~5~exclude-{exclude}.h5ad etc. are new, separately
# named outputs built by the existing generic run_mofa_sensitivity /
# factors_obs_sensitivity rules in MCFA.smk, one per
# config["mofa_sensitivity_exclusions"] key below; the base (non-exclude)
# MCFA outputs are never touched by this file.
# Keys name the biopsy ages excluded; controls are classified by age like all
# other samples (K93 from 2012, the others from 2000):
#   ge15 - excludes biopsies >= 15 years (keeps 37)
#   ge10 - excludes biopsies >= 10 years (keeps 22)
#   lt10 - excludes biopsies < 10 years (keeps 41, including 8 controls)
MOFA_SENSITIVITY_DESCRIPTIONS = {
    "ge15": "restricted to biopsies <15 years old",
    "ge10": "restricted to biopsies <10 years old",
    "lt10": "restricted to biopsies ≥10 years old",
}


rule compare_mofa_sensitivity:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        exclude_factors_obs="results/MCFA/factors_obs~hvg~5~exclude-{exclude}.csv",
        exclude_loadings="results/MCFA/loadings~hvg~5~exclude-{exclude}.csv"
    output:
        check="results/biopsy_age/mofa_sensitivity_{exclude}_factor1_check.csv",
        loading_correlations="results/biopsy_age/mofa_sensitivity_{exclude}_loading_correlations.csv",
        score_pairs="results/biopsy_age/mofa_sensitivity_{exclude}_score_pairs.csv"
    wildcard_constraints:
        exclude="|".join(MOFA_SENSITIVITY_DESCRIPTIONS.keys())
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/compare_mofa_sensitivity.R"


rule test_refit_factor1_biopsy_age_correlation:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin.csv",
        score_pairs="results/biopsy_age/mofa_sensitivity_{exclude}_score_pairs.csv"
    output:
        stats="results/biopsy_age/mofa_sensitivity_{exclude}_factor1_age_spearman.csv"
    wildcard_constraints:
        exclude="|".join(MOFA_SENSITIVITY_DESCRIPTIONS.keys())
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/test_refit_factor1_biopsy_age_correlation.R"


# Binned alternatives from published data only: biopsy age in 5-year bins (public sample metadata), tested on the bin
# rank (Spearman, ties among samples in the same bin). They replace the exact-age versions above, which need the
# exact biopsy age (not published), in a run from the published files.
use rule summarize_rna_qc_by_biopsy_age as summarize_rna_qc_by_biopsy_age_binned with:
    input:
        metadata="results/seurat/subset_high_quality/metadata.csv",
        patient_metadata="results/metadata/sample_metadata_public.csv"
    output:
        summary="results/biopsy_age/rna_qc_by_sample_binned.csv",
        stats="results/biopsy_age/rna_qc_kruskal_binned.csv"
    params:
        biopsy_age="bin"


use rule join_factor_scores_with_biopsy_age as join_factor_scores_with_biopsy_age_binned with:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        patient_metadata="results/metadata/sample_metadata_public.csv"
    output:
        csv="results/biopsy_age/factors_obs_with_age_bin_binned.csv"
    params:
        biopsy_age="bin"


use rule test_rna_qc_biopsy_age_years_correlation as test_rna_qc_biopsy_age_bin_correlation with:
    input:
        summary="results/biopsy_age/rna_qc_by_sample_binned.csv"
    output:
        stats="results/biopsy_age/rna_qc_spearman_binned.csv"
    params:
        age_column="biopsy_age_bin_rank"


use rule test_factor_biopsy_age_years_correlation as test_factor_biopsy_age_bin_correlation with:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin_binned.csv"
    output:
        stats="results/biopsy_age/factor_age_spearman_binned.csv"
    params:
        exclude_conditions=[],
        age_column="biopsy_age_bin_rank"


use rule test_factor_biopsy_age_years_correlation as test_factor_biopsy_age_bin_correlation_disease_only with:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin_binned.csv"
    output:
        stats="results/biopsy_age/factor_age_spearman_disease_only_binned.csv"
    params:
        exclude_conditions=["control", "control_AKI"],
        age_column="biopsy_age_bin_rank"


use rule test_refit_factor1_biopsy_age_correlation as test_refit_factor1_biopsy_age_bin_correlation with:
    input:
        csv="results/biopsy_age/factors_obs_with_age_bin_binned.csv",
        score_pairs="results/biopsy_age/mofa_sensitivity_{exclude}_score_pairs.csv"
    output:
        stats="results/biopsy_age/mofa_sensitivity_{exclude}_factor1_age_spearman_binned.csv"
    params:
        age_column="biopsy_age_bin_rank"
