library(dplyr)
library(ComplexHeatmap)
library(grid)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure1/Fig1b_modalities.csv"
  plot_path <- "plots/figures/Figure1/Fig1b_modalities.pdf"
}

disease_labels <- c("DN", "FSGS", "IgAN", "MN", "TIN", "AKI (control)", "control", "pre-KTX control")
disease_colors <- setNames(c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
                             "#FFD92F", "#E5C494", "#B3B3B3"), disease_labels)
bin_levels <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29")

# One column per patient, already in plotted order (fig1b_modalities_data.R); cell value =
# number of samples of that patient with the modality
df <- read.csv(csv_path, check.names = FALSE) %>%
  dplyr::mutate(disease = factor(disease, levels = disease_labels),
                biopsy_age_bin = factor(biopsy_age_bin, levels = bin_levels),
                followup_bin = factor(followup_bin, levels = bin_levels))

mat <- t(as.matrix(df[, c("rna", "atac", "xenium")]))
rownames(mat) <- c("RNA", "ATAC", "Xenium")
colnames(mat) <- df$patient_ID
message("Patients plotted: ", ncol(mat))
print(table(df$disease))

# A4 width with 2 cm margins; all text at 8 pt
text_gp <- gpar(fontsize = 8)
title_gp <- gpar(fontsize = 8, fontface = "bold")
sample_cols <- c(`0` = "#f0f0f0", `1` = "#1b9e77", `2` = "#01665e")

ha <- HeatmapAnnotation(Condition = df$disease, col = list(Condition = disease_colors),
                        annotation_name_gp = text_gp, annotation_name_side = "right",
                        show_legend = FALSE, simple_anno_size = unit(2.5, "mm"))

# Rows below the heatmap: biopsy age (to sequencing year) and follow-up, in 5-year
# bins with one shared colour scale
year_cols <- setNames(RColorBrewer::brewer.pal(length(bin_levels), "YlOrBr"), bin_levels)
message("Biopsy age NA: ", sum(is.na(df$biopsy_age_bin)), "; follow-up available: ", sum(!is.na(df$followup_bin)))
bottom_ha <- HeatmapAnnotation(`Biopsy age` = df$biopsy_age_bin, `Follow-up` = df$followup_bin,
                               col = list(`Biopsy age` = year_cols, `Follow-up` = year_cols),
                               na_col = "white", gp = gpar(col = "white", lwd = 0.3),
                               annotation_name_gp = text_gp, annotation_name_side = "right",
                               show_legend = FALSE, simple_anno_size = unit(3, "mm"))

ht <- Heatmap(mat, name = "Samples", col = sample_cols,
              cluster_rows = FALSE, cluster_columns = FALSE, top_annotation = ha,
              bottom_annotation = bottom_ha,
              column_split = df$disease, rect_gp = gpar(col = "white", lwd = 0.3),
              row_title = NULL, row_names_gp = text_gp, show_column_names = FALSE,
              column_title = as.character(table(df$disease)), column_title_gp = text_gp,
              column_title_side = "bottom", show_heatmap_legend = FALSE,
              height = unit(12, "mm"))

# Legends on rows below the heatmap; the colour bar is already labelled "Condition"
condition_legend <- Legend(labels = levels(df$disease), legend_gp = gpar(fill = disease_colors),
                           nrow = 1, labels_gp = text_gp, grid_height = unit(3, "mm"),
                           grid_width = unit(3, "mm"))
samples_legend <- Legend(title = "Samples", labels = names(sample_cols),
                         legend_gp = gpar(fill = sample_cols), nrow = 1,
                         title_position = "leftcenter", title_gp = title_gp, labels_gp = text_gp,
                         grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
years_legend <- Legend(title = "Years", labels = c(bin_levels, "No data"),
                       legend_gp = gpar(fill = c(year_cols, "white")), border = "grey70",
                       nrow = 1, title_position = "leftcenter", title_gp = title_gp,
                       labels_gp = text_gp, grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
legends <- packLegend(condition_legend, samples_legend, years_legend, direction = "horizontal",
                      column_gap = unit(5, "mm"), max_width = unit(17, "cm"))

pdf(plot_path, width = 17 / 2.54, height = 4.3 / 2.54)
draw(ht, heatmap_legend_list = list(legends), heatmap_legend_side = "bottom",
     padding = unit(c(1, 1, 1, 1), "mm"))
dev.off()
