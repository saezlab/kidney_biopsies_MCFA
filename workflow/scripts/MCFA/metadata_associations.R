library(dplyr)
library(tidyr)

if (exists("snakemake")){
  factors_obs_path <- snakemake@input$factors_obs
  ages_path <- snakemake@input$ages
  # "exact": exact age at biopsy (not published); "group": rank of the Supplementary Data 1 age group (published)
  age <- if (is.null(snakemake@params$age)) "exact" else snakemake@params$age
  metadata_pearson_correlations <- snakemake@output$metadata_pearson_correlations
  metadata_anova <- snakemake@output$metadata_anova
  clr_pearson_correlations <- snakemake@output$clr_pearson_correlations
} else {
  factors_obs_path <- "results/MCFA/factors_obs~all~5.csv"
  ages_path <- "results/metadata/sample_metadata_exact_ages.csv"
  age <- "exact"
  metadata_pearson_correlations <- "results/MCFA/metadata_pearson_correlations.csv"
  metadata_anova <- "results/MCFA/metadata_anova.csv"
  clr_pearson_correlations <- "results/MCFA/clr_pearson_correlations.csv"
}
stopifnot("params age must be 'exact' or 'group'" = age %in% c("exact", "group"))
df <- read.csv(factors_obs_path)
if (age == "exact") {
  # Exact age at biopsy is not in the published metadata; it is joined from the private table by sample
  ages <- read.csv(ages_path)[, c("sample", "age_at_biopsy")]
  stopifnot("factor table already has age_at_biopsy" = !"age_at_biopsy" %in% names(df),
            "duplicated samples in the age table" = !anyDuplicated(ages$sample),
            "samples without an age row" = all(df$Sample %in% ages$sample))
  df$age_at_biopsy <- ages$age_at_biopsy[match(df$Sample, ages$sample)]
} else {
  # Ordered age group of Supplementary Data 1 as its rank (0, 1, 2), tested like the exact age (Pearson, same FDR family)
  age_levels <- c("<40", "40-59", ">=60")
  stopifnot("factor table has no age_group" = "age_group" %in% names(df),
            "unknown age group" = all(is.na(df$age_group) | df$age_group %in% age_levels))
  df$age_group_rank <- match(df$age_group, age_levels) - 1
}

# Make empty strings explicitly NAs, and one-hot encode "disease" (Group) column
df <- df %>%
  mutate(across(where(is.character), ~na_if(.x, ""))) %>%
  mutate(disease_progression = na_if(disease_progression, "not classifiable")) %>%
  mutate(value = TRUE)  %>% spread(disease, value,  fill = FALSE )

# Define which columns are factor scores and which are metadata
factor_columns <- c("Factor1", "Factor2", "Factor3", "Factor4","Factor5")
metadata_columns <- c("control", "control_AKI", "DN", "FSGS", "TIN", "IgAN", "MN",
                      if (age == "exact") "age_at_biopsy" else "age_group_rank", "sex_clinical", "IFTA", "prop_gs",
                      "ace_inhibition", "angiotensin_ii_inhibition",
                      "statin", "corticosteroids_clinical",  "dialysis",
                      "transplant", "egfr_at_biopsy_final", "proteinuria_at_biopsy_final_gg",
                      "eGFR_slope_plot", "disease_progression")

# Separate continuous and categorical metadata
continuous_metadata <- metadata_columns[sapply(df[metadata_columns], is.numeric)]
categorical_metadata <- metadata_columns[sapply(df[metadata_columns], is.factor) | sapply(df[metadata_columns], is.character) | sapply(df[metadata_columns], is.logical)]
clr_metadata <- colnames(df)[stringr::str_detect(colnames(df), "_clr")]

# Pearson correlation for continuous metadata
corr_results <- data.frame(Factor=character(), Metadata=character(), Correlation=numeric(), P_value=numeric())

for (factor in factor_columns) {
  for (meta in continuous_metadata) {
    test <- cor.test(df[[factor]], df[[meta]], use="complete.obs", method="pearson")
    corr_results <- rbind(corr_results, data.frame(Factor=factor, Metadata=meta, Correlation=test$estimate, P_value=test$p.value))
  }
}
# Apply FDR correction for Pearson correlation p-values
corr_results$Adjusted_P_value <- p.adjust(corr_results$P_value, method="fdr")
corr_results$annotation <- ifelse(corr_results$Adjusted_P_value < 0.05, "∗", "")

# Pearson correlation for continuous metadata - CLR
clr_results <- data.frame(Factor=character(), Metadata=character(), Correlation=numeric(), P_value=numeric())

for (factor in factor_columns) {
  for (meta in clr_metadata) {
    test <- cor.test(df[[factor]], df[[meta]], use="complete.obs", method="pearson")
    clr_results <- rbind(clr_results, data.frame(Factor=factor, Metadata=meta, Correlation=test$estimate, P_value=test$p.value))
  }
}
# Apply FDR correction for Pearson correlation p-values
clr_results$Adjusted_P_value <- p.adjust(clr_results$P_value, method="fdr")
clr_results$annotation <- ifelse(clr_results$Adjusted_P_value < 0.05, "∗", "")

# ANOVA test for categorical metadata
anova_results <- data.frame(Factor=character(), Metadata=character(), F_statistic=numeric(), P_value=numeric(), Degrees_freedom=numeric())

for (factor in factor_columns) {
  for (meta in categorical_metadata) {
    print(meta)
    print(factor)
    model <- aov(df[[factor]] ~ as.factor(df[[meta]]), data=df, na.action = na.exclude)
    test <- summary(model)
    p_value <- test[[1]][["Pr(>F)"]][1]
    f_statistic <- test[[1]][["F value"]][1]
    degrees_freedom <- test[[1]][['Df']][1]
    anova_results <- rbind(anova_results, data.frame(Factor=factor, Metadata=meta, F_statistic=f_statistic, P_value=p_value, Degrees_freedom = degrees_freedom))
  }
}
# Apply FDR correction for ANOVA p-values
anova_results$Adjusted_P_value <- p.adjust(anova_results$P_value, method="fdr")
anova_results$annotation <- ifelse(anova_results$Adjusted_P_value < 0.05, "∗", "")

write.csv(corr_results, metadata_pearson_correlations)
write.csv(anova_results, metadata_anova)
write.csv(clr_results, clr_pearson_correlations)
