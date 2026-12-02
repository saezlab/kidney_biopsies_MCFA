# RebuttalPTKPMP (R3-05): the PT states of the KPMP snRNA-seq atlas v2 (data/external/KPMP/snRNA.h5ad, copied from
# SDS KPMP_UMCWG/results/preprocessing/KPMPv2/snRNA.h5ad) next to ours.
#   a-c  nucleus QC per KPMP v2 group (UMIs, genes, % mitochondrial counts)
#   d    marker-list overlap of our PT states with the KPMP v2 PT states (log2 odds ratio)
#   e-g  KPMP aPT, frPT and dPT as % of PT-lineage nuclei per donor against binned eGFR
# The v1.5 version is archived in workflow/rules/archive/RebuttalPTKPMP_v15_20261110.smk.


rule summarize:
    input:
        h5ad="data/external/KPMP/snRNA.h5ad"
    output:
        qc="results/rebuttal/kpmp_v2/qc.csv",
        donors="results/rebuttal/kpmp_v2/donors.csv",
        egfr_states="results/rebuttal/kpmp_v2/egfr_states.csv"
    resources:
        mem_mb=64000
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/rebuttal/kpmp_pt_states.py"


rule marker_overlap:
    input:
        ours_markers="results/seurat/subset_high_quality/markers/findallmarkers_level2.csv",
        kpmp_markers="data/external/KPMP_snRNA_celltype_2_markers.csv",
        features_tsv="data/RNA/features.tsv.gz",
        h5ad="data/external/KPMP/snRNA.h5ad"
    output:
        csv="results/rebuttal/kpmp_v2/marker_overlap.csv"
    container:
        config["containers"]["decouplerv2"]
    script:
        "../scripts/rebuttal/kpmp_marker_overlap.py"


# a-c: one QC metric per panel, PT-lineage states shaded
rule plot_qc_umis:
    input:
        qc=rules.summarize.output.qc
    output:
        plot="plots/figures/RebuttalPTKPMP/a_umis.pdf"
    params:
        metric="nCount_RNA",
        y_label="UMIs per nucleus",
        log_axis=True,
        width=8.3,
        height=4.6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalPTKPMP/qc_metric.R"


use rule plot_qc_umis as plot_qc_genes with:
    output:
        plot="plots/figures/RebuttalPTKPMP/b_genes.pdf"
    params:
        metric="nFeature_RNA",
        y_label="Genes per nucleus",
        log_axis=True,
        width=8.3,
        height=4.6


use rule plot_qc_umis as plot_qc_mito with:
    output:
        plot="plots/figures/RebuttalPTKPMP/c_mito.pdf"
    params:
        metric="percent.mt",
        y_label="Mitochondrial counts (%)",
        log_axis=False,
        width=8.3,
        height=4.6


rule plot_marker_overlap:
    input:
        overlap=rules.marker_overlap.output.csv
    output:
        plot="plots/figures/RebuttalPTKPMP/d_marker_overlap.pdf"
    params:
        width=8.3,
        height=4.6
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalPTKPMP/marker_overlap.R"


# e-g
rule plot_egfr:
    input:
        donors=rules.summarize.output.donors,
        states=rules.summarize.output.egfr_states
    output:
        plot="plots/figures/RebuttalPTKPMP/egfr_{state}.pdf"
    wildcard_constraints:
        state="aPT|frPT|dPT"
    params:
        state=lambda wc: wc.state,
        width=5.6,
        height=5.8
    container:
        config["containers"]["rplot"]
    script:
        "../scripts/figures/rebuttal/RebuttalPTKPMP/egfr_state.R"


rule assemble:
    input:
        a=rules.plot_qc_umis.output.plot,
        b=rules.plot_qc_genes.output.plot,
        c=rules.plot_qc_mito.output.plot,
        d=rules.plot_marker_overlap.output.plot,
        e="plots/figures/RebuttalPTKPMP/egfr_aPT.pdf",
        f="plots/figures/RebuttalPTKPMP/egfr_frPT.pdf",
        g="plots/figures/RebuttalPTKPMP/egfr_dPT.pdf"
    output:
        plot="plots/figures/RebuttalPTKPMP/RebuttalPTKPMP.pdf"
    params:
        rows=[["a", "b"], ["c", "d"], ["e", "f", "g"]]
    conda:
        "../envs/pdf_assembly.yaml"
    script:
        "../scripts/figures/assemble_figure.py"


rule all:
    input:
        rules.assemble.output.plot
