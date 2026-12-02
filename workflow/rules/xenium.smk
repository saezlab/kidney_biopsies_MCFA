# Xenium cell-type (MCFA view) pseudobulks per TMA core: QC, Factor 1 panel coverage, projection
# of the paper model's Factor 1, and tests of whether Factor 1 genes masked as ambient-prone in the
# snRNA-seq views are expressed in those cell types (Xenium has no droplet ambient RNA).

# Inputs in data/xenium/ (from Leon, 26-27 Oct 2026; public sample IDs and metadata reduced on 2 Dec 2026 by
# workflow/scripts/deposit/clean_xenium_pseudobulks.py): pseudobulk_mcfa_view_unfiltered.h5ad (whole-cell
# pseudobulks per core and MCFA view), pseudobulk_nuclear_mcfa_view_unfiltered.h5ad (the same cells, transcripts
# overlapping the nucleus only) and xenium_panel_genes.csv (panel genes).


# Pseudobulks with >= 10 cells and >= 1,000 transcripts in views with >= 20 cores; log1p(CP10k)
rule xenium_qc:
    input:
        h5ad="data/xenium/pseudobulk_mcfa_view_unfiltered.h5ad"
    output:
        summary="results/xenium/qc_summary.csv",
        detection="results/xenium/gene_detection.csv",
        lognorm="results/xenium/pseudobulk_lognorm.csv",
        obs="results/xenium/pseudobulk_obs.csv"
    params:
        min_cells=10,
        min_counts=1000,
        min_cores=20
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/xenium/pseudobulk_qc.py"


# Nuclear-only log1p(CP10k) of the pseudobulks that pass the whole-cell QC
rule xenium_nuclear_lognorm:
    input:
        h5ad="data/xenium/pseudobulk_nuclear_mcfa_view_unfiltered.h5ad",
        obs=rules.xenium_qc.output.obs
    output:
        lognorm="results/xenium/pseudobulk_nuclear_lognorm.csv"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/xenium/nuclear_lognorm.py"


# Paper-model Factor 1 genes on the panel per view, and the masked top genes that can be tested
rule xenium_panel_coverage:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        panel="data/xenium/xenium_panel_genes.csv",
        mask="results/ambient/mask.csv"
    output:
        coverage="results/xenium/panel_coverage.csv",
        test_genes="results/xenium/test_genes.csv"
    params:
        top_n=50
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/xenium/panel_coverage.py"


# Factor 1 scores per core (per view and overall, plus leave-gene-out overall scores), as for RelA KO,
# on the nuclear-only pseudobulks (the compartment snRNA-seq measures)
rule xenium_factor1_scores_nuclear:
    input:
        lognorm=rules.xenium_nuclear_lognorm.output.lognorm,
        obs=rules.xenium_qc.output.obs,
        loadings="results/MCFA/loadings~hvg~5.csv",
        test_genes=rules.xenium_panel_coverage.output.test_genes,
        snrna_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        metadata="results/metadata/sample_metadata_public.csv"
    output:
        scores="results/xenium/factor1_scores_nuclear.csv",
        validation="results/xenium/factor1_validation_nuclear.csv"
    params:
        tmin=5
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/xenium/project_factor1.py"
