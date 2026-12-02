# RebuttalAmbient (R2-10): is the multicellular coordination of Factor 1 driven by ambient RNA?
# Three figures, each in its own folder with panel files named by their letter in that figure:
# RebuttalAmbient1 (SoupX-corrected model), RebuttalAmbient2 (strict ambient mask and the Xenium ITGB6
# case study) and RebuttalAmbient3 (Factor 1 in Xenium, no droplet ambient RNA). The models and
# comparisons come from ambient.smk and xenium.smk; earlier drafts are in plots/figures/RebuttalAmbient/archive.

VIEWS = ["PT", "DCT", "PEC", "TAL", "CNT_PC", "IC", "Stromal", "EC", "Immune", "POD"]
CORRECTION_MODELS = ["uncorrected~unmasked", "soupx~unmasked"]
MASK_MODELS = ["soupx~unmasked", "soupx~masked"]


# RebuttalAmbient1 b: Factor 1 vs eGFR; c, d: similarity of Factor 1 loadings between views on uncorrected vs
# SoupX-corrected counts. a (Factor 1 vs SoupX contamination fraction) is Supplementary Fig 7a
rule plot_correction:
    input:
        factors_obs="results/MCFA/factors_obs~hvg~5.csv",
        checks=expand("results/ambient/compare/factor1_check~{model}.csv", model=CORRECTION_MODELS),
        loadings=expand("results/ambient/mcfa/loadings~{model}.csv", model=CORRECTION_MODELS)
    output:
        b="plots/figures/RebuttalAmbient1/b_factor1_egfr.pdf",
        c="plots/figures/RebuttalAmbient1/c_view_loading_r.pdf",
        d="plots/figures/RebuttalAmbient1/d_view_jaccard.pdf",
        csv="results/ambient/compare/view_similarity.csv"
    params:
        models=CORRECTION_MODELS,
        views=VIEWS,
        top_n=50
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/ambient_correction_panels.R"


# RebuttalAmbient1 e: Figure 3a, built in Figure3.smk (Fig3a_loadings); used here by path


# RebuttalAmbient2 a-e are Supplementary Fig 7b-f (SupplementaryFigure7.smk), used here by path


# Xenium, all on nuclear transcripts with Factor 1 projected on the nuclear pseudobulks. Case study ITGB6
# (induced with Factor 1) against podocyte genes (misassignment background that does not change with
# Factor 1) in TAL (kept), DCT (removed although expressed) and Stromal (removed).
# RebuttalAmbient2 f: log1p expression of ITGB6 and the podocyte genes; g: ITGB6 vs the overall Factor 1
# score without ITGB6. RebuttalAmbient3 a-c (overall score vs snRNA-seq Factor 1 and eGFR, per-view scores between
# views) are Supplementary Fig 27a-c (SupplementaryFigure27.smk)
rule plot_xenium:
    input:
        nuclear_lognorm="results/xenium/pseudobulk_nuclear_lognorm.csv",
        obs="results/xenium/pseudobulk_obs.csv",
        mask="results/ambient/mask.csv",
        scores="results/xenium/factor1_scores_nuclear.csv",
        factors_obs="results/MCFA/factors_obs~hvg~5.csv"
    output:
        f="plots/figures/RebuttalAmbient2/f_xenium_case_boxplots.pdf",
        g="plots/figures/RebuttalAmbient2/g_xenium_itgb6.pdf",
        csv="results/rebuttal/ambient/itgb6_case_study.csv"
    params:
        reference_genes=["DDN", "TPPP3"],
        reference_label="Podocyte markers",
        a_gene="ITGB6",
        a_views=["TAL", "DCT", "Stromal"]
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/ambient_xenium_panels.R"


# RebuttalAmbient1, SoupX-corrected model: a, b, Factor 1 vs contamination fraction and eGFR; c, d, loading
# similarity between views, uncorrected vs SoupX; e, Figure 3a
rule assemble1:
    input:
        a="plots/figures/SupplementaryFigure7/SuppFig7a_factor1_soupx.pdf",
        b=rules.plot_correction.output.b,
        c=rules.plot_correction.output.c,
        d=rules.plot_correction.output.d,
        e="plots/figures/Figure3/Fig3a_loadings.pdf"
    output:
        plot="plots/figures/RebuttalAmbient1/RebuttalAmbient1.pdf"
    params:
        rows=[["a", "b", "c", "d"], ["e"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


# RebuttalAmbient2, masked model: a, genes removed per view; b, c, masked Factor 1 vs SoupX Factor 1 and
# eGFR; d, top Factor 1 loadings of the masked model; e, masked vs SoupX loadings; f, Xenium case-study
# boxplots (ITGB6, podocyte genes); g, ITGB6 vs the Factor 1 score without ITGB6
rule assemble2:
    input:
        a="plots/figures/SupplementaryFigure7/SuppFig7b_mask_genes.pdf",
        b="plots/figures/SupplementaryFigure7/SuppFig7c_masked_score.pdf",
        c="plots/figures/SupplementaryFigure7/SuppFig7d_masked_egfr.pdf",
        d="plots/figures/SupplementaryFigure7/SuppFig7e_masked_top_loadings.pdf",
        e="plots/figures/SupplementaryFigure7/SuppFig7f_masked_loadings.pdf",
        f=rules.plot_xenium.output.f,
        g=rules.plot_xenium.output.g
    output:
        plot="plots/figures/RebuttalAmbient2/RebuttalAmbient2.pdf"
    params:
        rows=[["a", "b", "c"], ["d"], ["e"], ["f", "g"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


# RebuttalAmbient3, Factor 1 in Xenium: a, b, Xenium score vs snRNA-seq Factor 1 and eGFR; c, Xenium
# per-view scores between views
rule assemble3:
    input:
        a="plots/figures/SupplementaryFigure27/SuppFig27a_xenium_snrna.pdf",
        b="plots/figures/SupplementaryFigure27/SuppFig27b_xenium_egfr.pdf",
        c="plots/figures/SupplementaryFigure27/SuppFig27c_xenium_view_scores.pdf"
    output:
        plot="plots/figures/RebuttalAmbient3/RebuttalAmbient3.pdf"
    params:
        rows=[["a", "b", "c"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble1.output.plot,
        rules.assemble2.output.plot,
        rules.assemble3.output.plot
