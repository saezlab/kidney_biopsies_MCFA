rule clean_sample_metadata:
    input:
        xlsx="data/metadata/Sample_clinical_Data_Metadata.xlsx"
    output:
        csv="results/metadata/sample_metadata_final.csv"
    params:
        sheet="Samples"
    container:
        config["containers"]["seurat"]
    script:
        "../scripts/metadata/clean_sample_metadata.R"


# The workbook (and sample_metadata_final.csv made from it) holds dates and internal sample and patient IDs and
# cannot be published; the published sample metadata is Supplementary Data 1 (SD1). split_private_metadata writes
# what the workflow needs beyond SD1: the companion table (published) and the exact ages (not published, read
# only by the exact-age figure versions). Every other rule reads sample_metadata_public.csv.
rule split_private_metadata:
    input:
        metadata="results/metadata/sample_metadata_final.csv",
        sd1="data/metadata/Supplementary Data 1.csv"
    output:
        companion="results/metadata/sample_metadata_companion.csv",
        ages="results/metadata/sample_ages_private.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/metadata/split_private_metadata.py"


rule public_sample_metadata:
    input:
        sd1="data/metadata/Supplementary Data 1.csv",
        companion="results/metadata/sample_metadata_companion.csv"
    output:
        csv="results/metadata/sample_metadata_public.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/metadata/public_sample_metadata.py"


rule exact_age_metadata:
    input:
        public="results/metadata/sample_metadata_public.csv",
        ages="results/metadata/sample_ages_private.csv"
    output:
        csv="results/metadata/sample_metadata_exact_ages.csv"
    container:
        config["containers"]["scanpy"]
    script:
        "../scripts/metadata/exact_age_metadata.py"
