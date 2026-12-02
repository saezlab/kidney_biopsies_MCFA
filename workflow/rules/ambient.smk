# Ambient RNA filter after SoupX: for each cell-type pseudobulk, the fraction of each gene's
# uncorrected counts that SoupX's model attributes to ambient RNA (per-sample SoupX rho and soup
# profile), and a mask of MCFA genes whose fraction is >= 0.25. Then MCFA on SoupX-corrected and
# uncorrected counts, each with and without the mask.
import csv

SAMPLES = [str(sample) for sample in config["rna_pass_qc"]]
# Cell Ranger matrices (filtered, and raw with all barcodes) and SoupX soup profiles per sample are inputs
# in data/RNA/CellRanger/{sample}/ and data/RNA/soupProfile/{sample}.tsv.


# Uncorrected counterpart of the object that MCFA pseudobulks: same nuclei, labels, metadata and
# genes, with the Cell Ranger counts before SoupX
rule build_adata_uncorrected:
    input:
        h5ad="results/MCFA/adata.h5ad",
        matrices=expand("data/RNA/CellRanger/{sample}/matrix.mtx.gz", sample=SAMPLES),
        barcodes=expand("data/RNA/CellRanger/{sample}/barcodes.tsv.gz", sample=SAMPLES),
        features=expand("data/RNA/CellRanger/{sample}/features.tsv.gz", sample=SAMPLES)
    output:
        h5ad="results/ambient/adata_uncorrected.h5ad"
    params:
        sample_key=config["sample_key"]
    resources:
        mem_mb=100000
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/build_adata_uncorrected.py"


# MCFA views from the uncorrected counts with the reference structure: same samples and filtered
# genes per view, normalize_total and log1p, reference HVG flags. Checks that the same steps on
# the SoupX counts reproduce the reference MuData.
rule build_mdata_uncorrected:
    input:
        h5ad=rules.build_adata_uncorrected.output.h5ad,
        soupx_h5ad="results/MCFA/adata.h5ad",
        h5mu="results/MCFA/adata.h5mu"
    output:
        h5mu="results/ambient/adata_uncorrected.h5mu",
        csv="results/ambient/adata_uncorrected_kept_counts.csv"
    params:
        sample_key=config["sample_key"],
        groupby=config["groupby"]
    resources:
        mem_mb=100000
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/build_mdata_uncorrected.py"


# Uncorrected counts summed per sample and level-1 cell type
rule uncorrected_pseudobulk:
    input:
        h5ad=rules.build_adata_uncorrected.output.h5ad
    output:
        counts="results/ambient/pseudobulk_uncorrected.csv.gz",
        umis="results/ambient/pseudobulk_uncorrected_umis.csv"
    params:
        groupby=config["groupby"],
        sample_key=config["sample_key"]
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/uncorrected_pseudobulk.py"


# Fraction of each gene's uncorrected counts per cell type that is expected to be ambient:
# sum over samples of rho * soup * cell-type UMIs, divided by the summed observed counts
rule ambient_share:
    input:
        counts=rules.uncorrected_pseudobulk.output.counts,
        umis=rules.uncorrected_pseudobulk.output.umis,
        soup=expand("data/RNA/soupProfile/{sample}.tsv", sample=SAMPLES),
        rho=expand("data/RNA/SoupX/{sample}/rho.txt", sample=SAMPLES)
    output:
        csv="results/ambient/ambient_share.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/ambient_share.py"


# MCFA genes (HVGs per view) with ambient share >= 0.25 are masked, except markers of the view's
# own cell type
rule ambient_mask:
    input:
        loadings="results/MCFA/loadings~hvg~5.csv",
        markers="results/seurat/subset_high_quality/markers/findallmarkers_level1.csv",
        ambient_share=rules.ambient_share.output.csv
    output:
        csv="results/ambient/mask.csv"
    params:
        min_log2fc=1,
        max_ambient_share=0.25
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/ambient_mask.py"


# 2 x 2 MCFA: SoupX-corrected or uncorrected counts, with or without the ambient mask. Same
# samples, genes, HVGs and MOFA settings as the paper model (soupx~unmasked reproduces it).
COUNTS = ["soupx", "uncorrected"]
MASKS = ["unmasked", "masked"]
MCFA_INPUT = {"soupx": "results/MCFA/adata.h5mu", "uncorrected": "results/ambient/adata_uncorrected.h5mu"}

rule run_mofa_ambient:
    input:
        h5mu=lambda wildcards: MCFA_INPUT[wildcards.counts],
        mask=rules.ambient_mask.output.csv
    output:
        model_output="results/ambient/mcfa/model~{counts}~{mask}.h5ad",
        scores_output="results/ambient/mcfa/scores~{counts}~{mask}.csv",
        scores_wide_output="results/ambient/mcfa/widescores~{counts}~{mask}.csv",
        loadings_output="results/ambient/mcfa/loadings~{counts}~{mask}.csv"
    wildcard_constraints:
        counts="|".join(COUNTS),
        mask="|".join(MASKS)
    params:
        nfactors=5,
        apply_mask=lambda wildcards: wildcards.mask == "masked"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/ambient/run_mofa.py"


# Per-gene mean of the normalised data in each view (MOFA intercepts), the dot size in loading dotplots
rule centering_means_ambient:
    input:
        model=rules.run_mofa_ambient.output.model_output
    output:
        csv="results/ambient/mcfa/centering_means~{counts}~{mask}.csv"
    wildcard_constraints:
        counts="|".join(COUNTS),
        mask="|".join(MASKS)
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/MCFA/extract_mofa_centering_means.py"


rule factors_obs_ambient:
    input:
        scores_wide=rules.run_mofa_ambient.output.scores_wide_output,
        metadata_csv="results/metadata/sample_metadata_public.csv",
        clr="results/composition/clr~level2~atlas.csv"
    output:
        factors_obs_csv="results/ambient/mcfa/factors_obs~{counts}~{mask}.csv"
    wildcard_constraints:
        counts="|".join(COUNTS),
        mask="|".join(MASKS)
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/MCFA/factors_obs.py"


# Match and orient each model's Factor 1 to the paper model (by |eGFR rho|, then score r); loading
# r per view on the genes in both models
rule compare_factor1_ambient:
    input:
        base_scores="results/MCFA/scores~hvg~5.csv",
        base_loadings="results/MCFA/loadings~hvg~5.csv",
        base_factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        exclude_factors_obs=rules.factors_obs_ambient.output.factors_obs_csv,
        exclude_loadings=rules.run_mofa_ambient.output.loadings_output
    output:
        check="results/ambient/compare/factor1_check~{counts}~{mask}.csv",
        loading_correlations="results/ambient/compare/loading_correlations~{counts}~{mask}.csv",
        score_pairs="results/ambient/compare/score_pairs~{counts}~{mask}.csv"
    wildcard_constraints:
        counts="|".join(COUNTS),
        mask="|".join(MASKS)
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/biopsy_age/compare_mofa_sensitivity.R"
