# kidney_biopsies_MCFA

Snakemake workflow for the analysis of a human kidney biopsy cohort with single-nucleus RNA-seq,
single-nucleus ATAC-seq, Xenium spatial transcriptomics and clinical follow-up. It covers:

- snRNA-seq processing (SoupX-corrected counts, doublet removal, SCTransform/Harmony clustering, cell type
  annotation) in Seurat, and multicellular factor analysis (MCFA, with MOFA) of cell-type pseudobulks;
- snATAC-seq processing in ArchR, built from the fragment files, and differential accessibility between
  proximal tubule (PT) and adaptive PT (aPT) nuclei, with motif enrichment and peak-to-gene links;
- integration of snRNA-seq and snATAC-seq with GLUE;
- projection of Factor 1 onto Xenium nuclear pseudobulks, ambient RNA sensitivity analyses, biopsy-age
  and per-disease refits;
- a RelA knockout bulk RNA-seq experiment, and the overlap of kidney function GWAS variants and kidney eQTLs
  with the differentially accessible peaks.

Every figure panel of the manuscript built in this repository, and the source data behind it, is a target
of the workflow.

## Figures

Each panel has a `*_data` rule that writes its source data as CSV and a plot rule that draws the panel
from that CSV only. Panels are written to `plots/figures/<Figure>/`, source data to
`results/figures/<Figure>/`. Build one figure with its target, for example `Figure1_all`.

| Figure | Content | Rule file | Target |
|---|---|---|---|
| Figure 1 | Cohort, clinical follow-up, snRNA-seq and snATAC-seq atlas | `workflow/rules/Figure1.smk` | `Figure1_all` |
| Figure 2 | Multicellular factors, clinical associations, PT/aPT axis | `workflow/rules/Figure2.smk` | `Figure2_all` |
| Figure 3 | Factor 1 loadings across cell types | `workflow/rules/Figure3.smk` | `Figure3_all` |
| Figure 5 | Pathways and TFs of Factor 1, RelA knockout | `workflow/rules/Figure5.smk` | `Figure5_all` |
| Extended Data Fig. 1 | Cohort, cell type annotation and RNA-ATAC integration | `workflow/rules/ExtendedDataFigure1.smk` | `ExtendedDataFigure1_all` |
| Extended Data Fig. 2 | Choice and properties of the 5-factor model, composition | `workflow/rules/ExtendedDataFigure2.smk` | `ExtendedDataFigure2_all` |
| Extended Data Fig. 3 | PT and aPT in snRNA-seq and snATAC-seq, differential accessibility and expression | `workflow/rules/ExtendedDataFigure3.smk` | `ExtendedDataFigure3_all` |
| Extended Data Fig. 6 | RelA knockout response (panels f, g) | `workflow/rules/ExtendedDataFigure6.smk` | `ExtendedDataFigure6_all` |
| Supplementary Fig. 2 | Library quality versus biopsy age (panel c) | `workflow/rules/SupplementaryFigure2.smk` | `SupplementaryFigure2_all` |
| Supplementary Fig. 3 | Proximal tubule states in snRNA-seq | `workflow/rules/SupplementaryFigure3.smk` | `SupplementaryFigure3_all` |
| Supplementary Fig. 4 | Interpretation of Factors 2-5 | `workflow/rules/SupplementaryFigure4.smk` | `SupplementaryFigure4_all` |
| Supplementary Fig. 5 | Factor 1 in the refit without controls | `workflow/rules/SupplementaryFigure5.smk` | `SupplementaryFigure5_all` |
| Supplementary Fig. 6 | Biopsy age | `workflow/rules/SupplementaryFigure6.smk` | `SupplementaryFigure6_all` |
| Supplementary Fig. 7 | Ambient RNA | `workflow/rules/SupplementaryFigure7.smk` | `SupplementaryFigure7_all` |
| Supplementary Fig. 25 | snATAC-seq PT clusters and their correspondence to the snRNA-seq PT states | `workflow/rules/SupplementaryFigure25.smk` | `SupplementaryFigure25_all` |
| Supplementary Fig. 26 | Factor 1 in per-disease refits | `workflow/rules/SupplementaryFigure26.smk` | `SupplementaryFigure26_all` |
| Supplementary Fig. 27 | Factor 1 in Xenium | `workflow/rules/SupplementaryFigure27.smk` | `SupplementaryFigure27_all` |
| Supplementary Data | Marker genes and factor associations (`results/SupplementaryData/`) | `workflow/rules/SupplementaryData.smk` | `SupplementaryData_all` |

Extended Data Fig. 6 and Supplementary Fig. 2 contain further panels that are not built here.

### Revision figures

The `workflow/rules/Rebuttal*.smk` modules build the figures supplied with the response to the reviewers. Each
assembles manuscript panels (and a few panels of its own) into one page,
`plots/figures/Rebuttal<Name>/Rebuttal<Name>.pdf`, with the `workflow/envs/pdf_assembly.yaml` conda
environment.

## Running the workflow

There are two entry points.

**From the deposited files (recommended).** The deposit holds the snRNA-seq object, the ArchR project
without its fragments, the snATAC-seq peak matrix, the main MCFA model with its input, the small raw inputs, and
the processed tables of the steps that need data that cannot be shared (fragments, the Seurat object, the
uncorrected Cell Ranger matrices) or a GPU (GLUE). `config/deposit.tsv` lists every deposited file with a
description. Extract the deposit into the repository folder, download the public files marked `external` in
`config/deposit.tsv`, and run:

```bash
snakemake --profile profiles/reviewer from_published -n
snakemake --profile profiles/reviewer from_published
```

The first command is a dry run. The profile (`profiles/reviewer/config.yaml`) restricts the run to the rules
needed to rebuild the figures from the deposited files (about 290 jobs; no GPU; the largest steps declare
100 GB of memory). The main MCFA model (`results/MCFA/model~hvg~5.h5ad`, with its scores and loadings) is
deposited and is not refitted; all other MCFA models are fitted from the deposited MCFA input
(`results/MCFA/adata.h5mu`). To refit the main model as well, add `--forcerun MCFA_run_mofa`.

`profiles/reviewer/config.yaml` is written by `python workflow/scripts/deposit/check_deposit.py` (run from the
repository root in the Snakemake environment) from `config/deposit.tsv`. The script also checks the deposit: in a
copy of the repository holding only the deposited files, a dry run must find every input and must not remake a
deposited file, with the files' modification times as deposited and in reverse order.

**From the raw data.** The targets `all` (every figure and Supplementary Data table) and `other` (analyses
quoted in the manuscript or the response to the reviewers that no figure uses) run the full workflow:

```bash
snakemake --cores 8 all --software-deployment-method conda apptainer --rerun-triggers mtime -n
snakemake --cores 8 all --software-deployment-method conda apptainer --rerun-triggers mtime
```

A single figure is built with its target from the table above, for example `Figure1_all`. Some steps need
large resources (the ArchR project, the Seurat object and the MCFA input each take tens of GB; GLUE runs on
a GPU).

### Not reproducible from the published files

Extended Data Fig. 3i, j (genome browser tracks of RHEX and VCAM1) are drawn from the fragment counts in
the ArchR arrow files, which cannot be published. `from_published` leaves out these two panels and the
rebuttal figure that contains them (`RebuttalNFkB`). Panels that use the exact age at biopsy or the exact
biopsy age are also left out; `from_published` builds their versions with age groups instead (see
`NOT_REPRODUCIBLE` in `workflow/Snakefile`).

## Data

`data/` holds the inputs of the workflow; the workflow never writes to it.

| Folder | Content |
|---|---|
| `data/RNA/SoupX/<sample>/` | SoupX-corrected count matrices and contamination fraction (`rho.txt`) per sample |
| `data/RNA/CellRanger/<sample>/` | Cell Ranger count matrices: filtered (nuclei) and `raw_feature_bc_matrix/` (all barcodes) |
| `data/RNA/soupProfile/` | SoupX soup profile per sample |
| `data/RNA/features.tsv.gz` | Cell Ranger gene list (the same reference for every sample) |
| `data/ATAC/` | ArchR project `proj_peaks2_clean` (published without `ArrowFiles/` and `GroupCoverages/`), its peak and gene score matrices, and the ATAC cluster of every nucleus (`cell_clusters.csv`) |
| `data/metadata/` | Clinical and sample metadata |
| `data/RelA_KO/` | RelA knockout bulk RNA-seq (DESeq2 results, TMM-normalised counts) |
| `data/GWAS/` | Fine-mapped kidney function GWAS variants and GTEx kidney eQTLs |
| `data/xenium/` | Xenium pseudobulks per core and cell type (whole-cell and nuclear; public sample IDs of Supplementary Data 1, disease and eGFR joined from the public sample metadata) and panel genes |
| `data/external/` | Public reference atlases (KPMP snRNA-seq) |

`ArchR.smk` documents how the ArchR project was built from the fragment files
`data/Samples/<sample>/ATAC/fragments.tsv.gz`. The fragments cannot be shared, so these rules are kept for
provenance and are not expected to be run. The project is published without the arrow files and group
coverages, which hold the fragments; `workflow/scripts/ArchR/load_project.R` loads it without them for the
UMAP coordinates, Harmony LSI, peak annotation and motif matches. The peak and gene score matrices need
the arrow files. The peak matrix (`data/ATAC/peak_mat2.h5ad`) is deposited; the gene score matrix
(`data/ATAC/gene_score_matrix.h5ad`) is not, because only steps whose outputs are deposited read it. The
level 1 motif enrichment also needs the arrow files and is deposited as a processed table; the browser tracks
of Extended Data Fig. 3i, j cannot be rebuilt.
CollecTRI, PROGENy and Hallmark gene sets (`results/prior_knowledge/`) and the GENCODE annotations
(`results/reference/`) are downloaded by the workflow.

The deposited files (`config/deposit.tsv`) will be made available on Zenodo; this README will be updated
with the link. *[TODO: Zenodo link]*

## Workflow layout

- `workflow/Snakefile`: includes the rule modules and defines the targets `all`, `other` and
  `from_published`.
- `workflow/rules/`: one module per analysis and one per figure.

  | Module | Content |
  |---|---|
  | `seurat.smk` | snRNA-seq: SoupX matrices to Seurat, doublets, SCTransform/Harmony clustering, markers, pseudobulk DE |
  | `metadata.smk` | Final sample metadata |
  | `composition.smk` | Cell type composition (CLR) |
  | `MCFA.smk` | MuData creation, MOFA models and sensitivity refits, R², factor scores, associations, enrichments |
  | `ArchR.smk` | ArchR project from fragment files |
  | `ATAC.smk` | PT/aPT pseudobulk differential accessibility, motif enrichment, peak-to-gene links |
  | `glue.smk` | GLUE integration of snRNA-seq and snATAC-seq |
  | `ambient.smk` | Ambient RNA share, feature mask and MCFA on uncorrected/corrected counts |
  | `xenium.smk` | Factor 1 projected on Xenium nuclear pseudobulks |
  | `biopsy_age.smk` | Biopsy age: QC, factor correlations, refits |
  | `rebuttal.smk` | Analyses added during revision (PT states, refit comparisons) |
  | `RelA_KO.smk` | RelA knockout enrichments |
  | `GWAS.smk` | GWAS variant and eQTL overlap with differentially accessible peaks |

- `workflow/scripts/<module>/`: R and Python scripts of the analysis rules; `workflow/scripts/figures/` holds
  the figure scripts, one folder per figure.
- `config/config.yaml`: samples, sensitivity exclusions and container images; `config/` also holds the
  hand-curated cell type annotation tables and the lists described under *Running the workflow*.
- `docker/`: build files of the `rplot` and ArchR container images.
- `results/` and `plots/`: outputs of the workflow (not version controlled).

## Requirements

- Snakemake 9: `conda env create -f environment.yml` creates the environment
  `kidney-biopsies-mcfa-snakemake9`.
- Apptainer: the rules run in containers pulled from Docker Hub, listed under `containers` in
  `config/config.yaml`.
- Conda: GLUE (GPU, `workflow/envs/glue.yaml`) and the assembly of the revision figures
  (`workflow/envs/pdf_assembly.yaml`) run in conda environments.

## Acknowledgements
The authors acknowledge support by the state of Baden-Württemberg through bwHPC and the German Research Foundation (DFG) through grant INST 35/1597-1 FUGG, as well as the data storage service SDS@hd supported by the Ministry of Science, Research and the Arts Baden-Württemberg (MWK) and the German Research Foundation (DFG) through grant INST 35/1503-1 FUGG. Charlotte Boys gratefully acknowledges DFG funding through the Clinical Research Unit 5011 InteraKD (Project ID: 445703531).

## License

This project is distributed under the GNU General Public License v3.0. See `LICENSE` for full details.
