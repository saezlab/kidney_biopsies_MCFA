rule create_mdata: # Done
    input:
        h5ad_input = ancient(config['input']),
        metadata_csv = ancient('results/metadata/sample_metadata_public.csv')
    output:
        h5ad_output = 'results/MCFA/adata.h5ad',
        h5mu_output = 'results/MCFA/adata.h5mu'
    resources:
        mem_mb=100000
    params:
        sample_key = config["sample_key"],
        condition_key = config["condition_key"],
        min_cells = config["min_cells"],
        groupby = config["groupby"],
        sample_subset = config["rna_pass_qc"],
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/create_mdata.py'

# Sensitivity analysis (R3-05): the MCFA input without aPT2 nuclei (level2 label dPT), so the PT view is
# pseudobulked from PT and aPT nuclei only. Both single-cell copies are temporary; only the MuData is kept.
rule drop_apt2_nuclei:
    input:
        h5ad = ancient(config['input'])
    output:
        h5ad = temp('results/MCFA/input~noaPT2.h5ad')
    resources:
        mem_mb=100000
    params:
        drop_level2 = ["dPT"]
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/drop_level2_nuclei.py'

use rule create_mdata as create_mdata_no_apt2 with:
    input:
        h5ad_input = 'results/MCFA/input~noaPT2.h5ad',
        metadata_csv = ancient('results/metadata/sample_metadata_public.csv')
    output:
        h5ad_output = temp('results/MCFA/adata~noaPT2.h5ad'),
        h5mu_output = 'results/MCFA/adata~noaPT2.h5mu'
    params:
        sample_key = config["sample_key"],
        condition_key = config["condition_key"],
        min_cells = config["min_cells"],
        groupby = config["groupby"],
        sample_subset = config["rna_pass_qc"]


rule run_liana:
    input:
        h5ad_input = 'results/MCFA/adata.h5ad'
    output:
        h5ad_output = 'results/MCFA/adata_LIANA.h5ad'
    resources:
        mem_mb=100000
    params:
        sample_key = config["sample_key"],
        groupby = config["groupby"]
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/run_liana.py'

rule create_liana_mdata:
    input:
        h5ad_input = 'results/MCFA/adata_LIANA.h5ad'
    output:
        h5mu_output = 'results/MCFA/adata_LIANA.h5mu'
    resources:
        mem_mb=100000
    params:
        sample_key = config["sample_key"]
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/create_liana_mdata.py'

rule combine_liana_mdata:
    input:
        h5mu_input = 'results/MCFA/adata.h5mu',
        h5mu_liana = 'results/MCFA/adata_LIANA.h5mu'
    output:
        h5mu_output = 'results/MCFA/adata_liana_hvg.h5mu'
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/combine_liana_mdata.py'
        
# The MuData is ancient: the main model (hvg, 5 factors) is published with it and is not remade when the MuData has
# a newer modification time (for example after extracting the deposit). After rebuilding the MuData, force the
# models with -R MCFA_run_mofa.
rule run_mofa: # Done
    input:
        h5mu_input = ancient('results/MCFA/adata.h5mu')
    output:
        model_output = 'results/MCFA/model~{hvg}~{nfactors}.h5ad',
        scores_output = 'results/MCFA/scores~{hvg}~{nfactors}.csv',
        scores_wide_output = 'results/MCFA/widescores~{hvg}~{nfactors}.csv',
        loadings_output = 'results/MCFA/loadings~{hvg}~{nfactors}.csv'
    wildcard_constraints:
        hvg = 'all|hvg',
        nfactors = r'\d+'
    params:
        nfactors = lambda wildcards: wildcards.nfactors,
        hvg = lambda wildcards: wildcards.hvg,
        sample_key = config["sample_key"]
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/run_mofa.py'

# Refit with the settings of the base model (HVGs, 5 factors), R2 and factor/metadata table
use rule run_mofa as run_mofa_no_apt2 with:
    input:
        h5mu_input = 'results/MCFA/adata~noaPT2.h5mu'
    output:
        model_output = 'results/MCFA/model~hvg~5~noaPT2.h5ad',
        scores_output = 'results/MCFA/scores~hvg~5~noaPT2.csv',
        scores_wide_output = 'results/MCFA/widescores~hvg~5~noaPT2.csv',
        loadings_output = 'results/MCFA/loadings~hvg~5~noaPT2.csv'
    params:
        nfactors = 5,
        hvg = 'hvg',
        sample_key = config["sample_key"]

rule run_mofa_liana:
    input:
        h5mu_input = 'results/MCFA/adata_liana_hvg.h5mu'
    output:
        model_output = 'results/MCFA/model~liana_hvg~5.h5ad',
        scores_output = 'results/MCFA/scores~liana_hvg~5.csv',
        scores_wide_output = 'results/MCFA/widescores~liana_hvg~5.csv',
        loadings_output = 'results/MCFA/loadings~liana_hvg~5.csv'
    params:
        nfactors = 5,
        hvg = 'all',
        sample_key = config["sample_key"]
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/run_mofa.py'

# R2-09: union per view of the HVGs selected on all samples and on each per-disease refit
# (one disease plus the controls); the shared feature set of the hvg = union fits
rule hvg_union:
    input:
        h5mu = 'results/MCFA/adata.h5mu'
    output:
        csv = 'results/MCFA/hvg_union.csv'
    params:
        exclusions = {k: config["mofa_sensitivity_exclusions"][k]
                      for k in ["none", "MN_control", "IgAN_control", "FSGS_control", "DN_control", "TIN_control"]}
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/hvg_union.py'

rule run_mofa_sensitivity:
    input:
        h5mu_input = 'results/MCFA/adata.h5mu',
        hvg_union = lambda wildcards: 'results/MCFA/hvg_union.csv' if wildcards.hvg == 'union' else []
    output:
        model_output = 'results/MCFA/model~{hvg}~{nfactors}~exclude-{exclude}.h5ad',
        scores_output = 'results/MCFA/scores~{hvg}~{nfactors}~exclude-{exclude}.csv',
        scores_wide_output = 'results/MCFA/widescores~{hvg}~{nfactors}~exclude-{exclude}.csv',
        loadings_output = 'results/MCFA/loadings~{hvg}~{nfactors}~exclude-{exclude}.csv'
    wildcard_constraints:
        hvg = 'all|hvg|hvgsub|union',
        nfactors = r'\d+',
        exclude = '|'.join(config["mofa_sensitivity_exclusions"].keys())
    params:
        nfactors = lambda wildcards: wildcards.nfactors,
        hvg = lambda wildcards: wildcards.hvg,
        exclude_samples = lambda wildcards: config["mofa_sensitivity_exclusions"][wildcards.exclude]
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/run_mofa_sensitivity.py'

rule calculate_r2: # Done, updated 21.02.24
    input:
        model_input = 'results/MCFA/model~{hvg}~{nfactors}.h5ad'
    output:
        variance_explained_by_sample_output = 'results/MCFA/r2_by_sample~{hvg}~{nfactors}.csv',
        variance_explained_total_output = 'results/MCFA/r2_total~{hvg}~{nfactors}.csv'
    wildcard_constraints:
        hvg = 'all|hvg',
        nfactors = r'\d+'
    params:
        condition_key = config["condition_key"]
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/calculate_r2.py'

use rule calculate_r2 as calculate_r2_no_apt2 with:
    input:
        model_input = 'results/MCFA/model~hvg~5~noaPT2.h5ad'
    output:
        variance_explained_by_sample_output = 'results/MCFA/r2_by_sample~hvg~5~noaPT2.csv',
        variance_explained_total_output = 'results/MCFA/r2_total~hvg~5~noaPT2.csv'

rule calculate_r2_sensitivity:
    input:
        model_input = 'results/MCFA/model~{hvg}~{nfactors}~exclude-{exclude}.h5ad'
    output:
        variance_explained_by_sample_output = 'results/MCFA/r2_by_sample~{hvg}~{nfactors}~exclude-{exclude}.csv',
        variance_explained_total_output = 'results/MCFA/r2_total~{hvg}~{nfactors}~exclude-{exclude}.csv'
    wildcard_constraints:
        hvg = 'all|hvg|hvgsub|union',
        nfactors = r'\d+',
        exclude = '|'.join(config["mofa_sensitivity_exclusions"].keys())
    params:
        condition_key = config["condition_key"]
    container:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/calculate_r2.py'

rule extract_mofa_centering_means:
    input:
        model = 'results/MCFA/model~hvg~5.h5ad'
    output:
        csv = 'results/MCFA/centering_means~hvg~5.csv'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/extract_mofa_centering_means.py'

rule combine_scores:
    input:
        expand('results/MCFA/scores~{{hvg}}~{nfactors}.csv', nfactors=config["nfactors_list"])
    output:
        'results/MCFA/robustness_scores~{hvg}.csv'
    wildcard_constraints:
        hvg = 'all|hvg'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/combine.py'

rule combine_loadings:
    input:
        expand('results/MCFA/loadings~{{hvg}}~{nfactors}.csv', nfactors=config["nfactors_list"])
    output:
        'results/MCFA/robustness_loadings~{hvg}.csv'
    wildcard_constraints:
        hvg = 'all|hvg'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/combine.py'

rule combine_r2_by_sample:
    input:
        expand('results/MCFA/r2_by_sample~{{hvg}}~{nfactors}.csv', nfactors=config["nfactors_list"])
    output:
        'results/MCFA/robustness_r2_by_sample~{hvg}.csv'
    wildcard_constraints:
        hvg = 'all|hvg'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/combine.py'

rule combine_r2_total:
    input:
        expand('results/MCFA/r2_total~{{hvg}}~{nfactors}.csv', nfactors=config["nfactors_list"])
    output:
        'results/MCFA/robustness_r2_total~{hvg}.csv'
    wildcard_constraints:
        hvg = 'all|hvg'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/combine.py'


rule factor_robustness:
    """Compute factor similarity (product of score and loading correlations)."""
    input:
        scores='results/MCFA/robustness_scores~hvg.csv',
        loadings='results/MCFA/robustness_loadings~hvg.csv'
    output:
        factor_robustness='results/MCFA/factor_robustness.csv'
    singularity:
        config["containers"]["seurat"]
    script:
        '../scripts/MCFA/factor_robustness.R'

rule factors_obs:
    input:
        scores_wide = 'results/MCFA/widescores~hvg~5.csv',
        metadata_csv = 'results/metadata/sample_metadata_public.csv',
        clr = 'results/composition/clr~level2~atlas.csv'
    output:
        factors_obs_csv = 'results/MCFA/factors_obs~hvg~5.csv'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/factors_obs.py'

rule factors_obs_liana:
    input:
        scores_wide = 'results/MCFA/widescores~liana_hvg~5.csv',
        metadata_csv = 'results/metadata/sample_metadata_public.csv',
        clr = 'results/composition/clr~level2~atlas.csv'
    output:
        factors_obs_csv = 'results/MCFA/factors_obs~liana_hvg~5.csv'
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/factors_obs.py'

use rule factors_obs as factors_obs_no_apt2 with:
    input:
        scores_wide = 'results/MCFA/widescores~hvg~5~noaPT2.csv',
        metadata_csv = 'results/metadata/sample_metadata_public.csv',
        clr = 'results/composition/clr~level2~atlas.csv'
    output:
        factors_obs_csv = 'results/MCFA/factors_obs~hvg~5~noaPT2.csv'

rule factors_obs_sensitivity:
    input:
        scores_wide = 'results/MCFA/widescores~{hvg}~5~exclude-{exclude}.csv',
        metadata_csv = 'results/metadata/sample_metadata_public.csv',
        clr = 'results/composition/clr~level2~atlas.csv'
    output:
        factors_obs_csv = 'results/MCFA/factors_obs~{hvg}~5~exclude-{exclude}.csv'
    wildcard_constraints:
        hvg = 'hvg|hvgsub|union',
        exclude = '|'.join(config["mofa_sensitivity_exclusions"].keys())
    singularity:
        config["containers"]["scanpy"]
    script:
        '../scripts/MCFA/factors_obs.py'

rule download_decoupler_prior_knowledge:
    output:
        collectri="results/prior_knowledge/collectri.csv",
        progeny="results/prior_knowledge/progeny.csv",
        hallmark="results/prior_knowledge/hallmark.csv"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/MCFA/download_prior_knowledge.py"


rule collectri:
    input:
        loadings = 'results/MCFA/loadings~hvg~5.csv',
        prior = ancient('results/prior_knowledge/collectri.csv')
    output:
        acts = 'results/MCFA/acts_collectri.csv'
    params:
        factor = "Factor1"
    container:
        config["containers"]["decouplerv2"]
    script:
        '../scripts/MCFA/collectri.py'

rule progeny:
    input:
        loadings = 'results/MCFA/loadings~hvg~5.csv',
        prior = ancient('results/prior_knowledge/progeny.csv')
    output:
        acts = 'results/MCFA/acts_progeny.csv'
    params:
        factor = "Factor1"
    container:
        config["containers"]["decouplerv2"]
    script:
        '../scripts/MCFA/progeny.py'


# Figure 5a: preranked Hallmark GSEA on all Factor 1 loadings per view (replaces top-200 ORA)
rule factor_hallmark_gsea:
    input:
        loadings = 'results/MCFA/loadings~hvg~5.csv',
        prior = ancient('results/prior_knowledge/hallmark.csv')
    output:
        csv = 'results/MCFA/hallmark_gsea_Factor1.csv'
    params:
        factor = "Factor1"
    container:
        config["containers"]["decouplerv2"]
    script:
        '../scripts/MCFA/factor_hallmark_gsea.py'

rule metadata_associations:
    input:
        factors_obs = 'results/MCFA/factors_obs~hvg~5.csv',
        # exact age at biopsy (not published): this version cannot be rebuilt from the published files
        ages = 'results/metadata/sample_metadata_exact_ages.csv'
    output:
        metadata_pearson_correlations = 'results/MCFA/metadata_pearson_correlations.csv',
        metadata_anova = 'results/MCFA/metadata_anova.csv',
        clr_pearson_correlations = 'results/MCFA/clr_pearson_correlations.csv'
    singularity:
        config["containers"]["seurat"]
    script:
        '../scripts/MCFA/metadata_associations.R'


# Binned alternative from published data only: age as the rank of the Supplementary Data 1 age group (<40, 40-59,
# >=60) instead of the exact age, tested the same way (Pearson, same FDR family).
rule metadata_associations_binned:
    input:
        factors_obs = 'results/MCFA/factors_obs~hvg~5.csv'
    output:
        metadata_pearson_correlations = 'results/MCFA/metadata_pearson_correlations_binned.csv',
        metadata_anova = 'results/MCFA/metadata_anova_binned.csv',
        clr_pearson_correlations = 'results/MCFA/clr_pearson_correlations_binned.csv'
    params:
        age = 'group'
    singularity:
        config["containers"]["seurat"]
    script:
        '../scripts/MCFA/metadata_associations.R'


