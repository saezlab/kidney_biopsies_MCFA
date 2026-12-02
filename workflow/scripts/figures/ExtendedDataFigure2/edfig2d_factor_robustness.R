# Extended Data Fig 2d (26 Sep 2026 layout): factor robustness heatmap, drawn from
# edfig2d_factor_robustness_data.R. The 28 Oct 7 pt version is Supplementary Fig 4c.
# Factor robustness: similarity of each factor of the 5-factor model to the
# factors of models fitted with 3 to 30 factors.
# Factor 30 of the 30-factor model has a score of 0 in every sample (the
# model switched it off), so its correlations and similarity are NA and its
# column is left blank.
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/ExtendedDataFigure2/EDFig2d_factor_robustness.csv"
  plot_path <- "plots/figures/ExtendedDataFigure2/EDFig2d_factor_robustness.pdf"
}

# Similarity matrix (factors x comparison-model factors) from edfig2d_factor_robustness_data.R
long <- read.csv(csv_path)
cols <- unique(long[, c("column_order", "comparison_model_n_factors", "comparison_factor")])
cols <- cols[order(cols$column_order), ]
factors <- unique(long$factor)
mat_subset <- matrix(NA_real_, length(factors), nrow(cols),
                     dimnames = list(sub("Factor", "Factor ", factors), sub("Factor", "", cols$comparison_factor)))
mat_subset[cbind(match(long$factor, factors), match(long$column_order, cols$column_order))] <- long$similarity
model_size <- cols$comparison_model_n_factors

# A factor is considered reproduced when the similarity is >= 0.9^2
add_stars <- function(j, i, x, y, w, h, fill) {
  grid.rect(x, y, w, h, gp = gpar(fill = fill, col = fill))
  if (!is.na(mat_subset[i, j]) && abs(mat_subset[i, j]) >= 0.9^2) {
    grid.text("*", x, y, vjust = 0.75, gp = gpar(fontsize = 6))
  }
}

col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("blue", "#EEEEEE", "red"))

ht <- Heatmap(mat_subset,
              rect_gp = gpar(type = "none"),
              cell_fun = add_stars,
              col = col_fun,
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              column_split = factor(model_size, levels = sort(unique(model_size))),
              column_title_gp = gpar(fontsize = 5),
              show_column_names = FALSE,
              column_gap = unit(0.5, "mm"),
              row_names_gp = gpar(fontsize = 5),
              row_names_side = "left",
              show_heatmap_legend = FALSE,
              bottom_annotation = NULL)

# Colour bar and asterisk key side by side to fit the reduced height
legends <- packLegend(
  Legend(col_fun = col_fun, title = "Similarity", at = c(-1, 0, 1),
         title_gp = gpar(fontsize = 5), labels_gp = gpar(fontsize = 5),
         legend_height = unit(0.6, "cm"), grid_width = unit(0.2, "cm")),
  Legend(labels = "similarity \u2265 0.81", type = "points", pch = "*", title = "",
         labels_gp = gpar(fontsize = 5, fontfamily = "DejaVu Sans")),
  direction = "horizontal"
)

# One third of the former height (5 cm)
cairo_pdf(plot_path, width = 18 / 2.54, height = 5 / 3 / 2.54)
draw(ht, column_title = "Number of factors in comparison model",
     column_title_gp = gpar(fontsize = 6),
     heatmap_legend_list = list(legends),
     padding = unit(c(1, 1, 1, 1), "mm"))
invisible(dev.off())
