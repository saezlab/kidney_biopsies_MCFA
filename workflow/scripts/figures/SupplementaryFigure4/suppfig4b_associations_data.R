# Source data for Supplementary Fig 4b: associations of the five MCFA factors with continuous metadata (Pearson),
# categorical metadata (ANOVA F), level-2 composition (CLR, Pearson; the MCFA association tables, as Fig 2d) and
# nuclei-level QC (Pearson, BH within the QC metrics; RebuttalOtherFactors qc_associations), stacked with a block
# column. Metadata holds the row label drawn (dPT named aPT2), metadata_key the original variable, row_order the
# position from the top within the block; significant = BH-adjusted P < 0.05 (asterisk). Rows and labels as in the
# former RebuttalOtherFactors/b_associations.R; the eGFR slope row is eGFR_slope_plot, as in Fig 2d.
if (exists("snakemake")) {
  corr_path <- snakemake@input[["pearson"]]
  anova_path <- snakemake@input[["anova"]]
  clr_path <- snakemake@input[["clr"]]
  qc_path <- snakemake@input[["qc"]]
  csv_out <- snakemake@output[["csv"]]
} else {
  corr_path <- "results/MCFA/metadata_pearson_correlations.csv"
  anova_path <- "results/MCFA/metadata_anova.csv"
  clr_path <- "results/MCFA/clr_pearson_correlations.csv"
  qc_path <- "results/rebuttal/other_factors/qc_pearson_correlations.csv"
  csv_out <- "results/figures/SupplementaryFigure4/SuppFig4b_associations.csv"
}
suppressPackageStartupMessages(library(dplyr))

continuous_labels <- c(age_at_biopsy = "Age", age_group_rank = "Age group", egfr_at_biopsy_final = "Baseline eGFR", IFTA = "IFTA",
                       prop_gs = "Glomerulosclerosis", proteinuria_at_biopsy_final_gg = "PCR",
                       eGFR_slope_plot = "eGFR slope")
categorical_labels <- c(sex_clinical = "Sex", DN = "DN", FSGS = "FSGS", IgAN = "IgAN", MN = "MN", TIN = "TIN",
                        control = "Control", control_AKI = "Control (AKI)", dialysis = "Dialysis",
                        transplant = "Transplant", ace_inhibition = "ACE inhibition",
                        angiotensin_ii_inhibition = "Angiotensin II inhibition",
                        corticosteroids_clinical = "Corticosteroids", statin = "Statin",
                        disease_progression = "Disease progression")
# Nuclei-level QC (nuclei passing QC) and SoupX rho
qc_labels <- c(soupx_rho = "SoupX rho",
               n_nuclei = "Nuclei", median_umi_per_nucleus = "UMIs/nucleus",
               median_genes_per_nucleus = "Genes/nucleus", mean_pct_mt = "% mitochondrial",
               median_doublet_score = "Doublet score")

prepare <- function(df, labels = NULL) {
  df <- df %>% mutate(Factor = sub("Factor", "", Factor), significant = Adjusted_P_value < 0.05)
  if (is.null(labels)) {
    df %>% mutate(metadata_key = Metadata, Metadata = sub("_clr$", "", Metadata),
                  Metadata = sub("^dPT$", "aPT2", Metadata), Metadata = gsub("_", "-", Metadata),
                  Metadata = factor(Metadata, levels = rev(sort(unique(Metadata)))))
  } else {
    labels <- labels[names(labels) %in% df$Metadata]
    df %>% filter(Metadata %in% names(labels)) %>%
      mutate(metadata_key = Metadata, Metadata = factor(labels[Metadata], levels = rev(labels)))
  }
}
corr <- prepare(read.csv(corr_path), continuous_labels)
anova <- prepare(read.csv(anova_path), categorical_labels)
clr <- prepare(read.csv(clr_path))
qc <- prepare(read.csv(qc_path), qc_labels)

stack <- function(df, block) {
  df %>% mutate(block = block, row_order = nlevels(Metadata) - as.integer(Metadata) + 1L,
                Metadata = as.character(Metadata)) %>%
    select(block, Factor, Metadata, metadata_key, row_order, any_of(c("Correlation", "F_statistic")),
           P_value, Adjusted_P_value, significant)
}
readr::write_csv(bind_rows(stack(corr, "continuous"), stack(anova, "categorical"), stack(clr, "composition"),
                           stack(qc, "qc")), csv_out)
