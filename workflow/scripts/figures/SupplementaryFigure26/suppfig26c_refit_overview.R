if (exists("snakemake")) {
  csv_in <- snakemake@input[["csv"]]
  plot_out <- snakemake@output[["plot"]]
  layout_out <- snakemake@output[["layout"]]
} else {
  csv_in <- "results/figures/SupplementaryFigure26/SuppFig26c_refit_overview.csv"
  plot_out <- "plots/figures/SupplementaryFigure26/SuppFig26c_refit_overview.pdf"
  layout_out <- "results/rebuttal/disease_refits_union/c_heatmap_body.csv"
}

# Supplementary Fig 26c (formerly RebuttalDiseaseRefits c), drawn from suppfig26c_refit_overview_data.R: the five refits on one disease plus the controls, laid out as the
# Extended Figure 2 refit overview (ext2_refit_overview_heatmap.R), one row per refit and one
# column per view, transposed: one row per view and one column per refit. Heatmap: Pearson r
# of the matched factor's loadings with base-model Factor 1. Bars: base Factor 1 R² per view.
# Views in descending base Factor 1 R². Matched factors come from compare_disease_refit.
# The position of the heatmap body on the page is written out so that panel d can be aligned
# with it.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ComplexHeatmap)
  library(circlize)
})

# Values in the cells are 6 pt; all other text is 7 pt
cell_height <- unit(4.5, "mm")
cell_width <- unit(6, "mm")
font <- gpar(fontsize = 7)
cell_font_size <- 6

# Loading r per view and refit with the full-model Factor 1 R2 (suppfig26c_refit_overview_data.R)
src <- read_csv(csv_in, show_col_types = FALSE)
r2 <- src %>% distinct(row_order, View = view, R2 = full_model_factor1_r2) %>% arrange(row_order)
views <- r2$View
labels <- src %>% distinct(column_order, refit) %>% arrange(column_order) %>% pull(refit)
loading_mat <- matrix(NA_real_, length(views), length(labels), dimnames = list(views, labels))
loading_mat[cbind(src$row_order, src$column_order)] <- src$loading_r

r_col <- colorRamp2(c(0, 1), c("white", "#b2182b"))
# Values printed in each cell; white text on dark fills
value_cells <- function(mat, fmt, dark) {
  function(j, i, x, y, w, h, fill) {
    v <- mat[i, j]
    grid.text(sprintf(fmt, v), x, y, gp = gpar(fontsize = cell_font_size, col = if (dark(v)) "white" else "black"))
  }
}

r2_bars <- rowAnnotation(
  r2 = anno_barplot(r2$R2, gp = gpar(fill = "grey60", col = NA), border = FALSE,
                    axis_param = list(side = "bottom", at = c(0, 10, 20), labels_rot = 0, gp = font),
                    width = unit(12, "mm")),
  show_annotation_name = FALSE
)
h_loadings <- Heatmap(loading_mat, col = r_col, name = "loadings", cluster_rows = FALSE, cluster_columns = FALSE,
                      rect_gp = gpar(col = "white"), row_names_side = "left", row_names_gp = font,
                      column_names_gp = font, column_names_rot = 90, column_title = "Loading r with\nfull-model Factor 1",
                      column_title_gp = font, right_annotation = r2_bars,
                      cell_fun = value_cells(loading_mat, "%.2f", function(v) v > 0.7),
                      width = ncol(loading_mat) * cell_width, height = nrow(loading_mat) * cell_height,
                      heatmap_legend_param = list(title = NULL, at = c(0, 0.5, 1), direction = "horizontal",
                                                  labels_gp = font, legend_width = unit(15, "mm"),
                                                  grid_height = unit(2.5, "mm")))

page_height_cm <- 7.4
cairo_pdf(plot_out, width = 6.1 / 2.54, height = page_height_cm / 2.54, family = "Arial")
draw(h_loadings, heatmap_legend_side = "bottom", padding = unit(c(1, 1, 1, 1), "mm"))
# Axis title of the R² bars, under their axis
decorate_annotation("r2", {
  grid.text("Full-model\nFactor 1 R² (%)", x = unit(0.5, "npc"), y = unit(0, "npc") - unit(4.5, "mm"),
            just = c("centre", "top"), gp = font)
})
# Heatmap body: distance of its top from the top of the page, and its height (mm)
decorate_heatmap_body("loadings", {
  bottom_left <- deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
  top_right <- deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
  heatmap_body <<- data.frame(top_mm = page_height_cm * 10 - top_right$y * 25.4, height_mm = (top_right$y - bottom_left$y) * 25.4)
})
invisible(dev.off())
stopifnot(abs(heatmap_body$height_mm - nrow(loading_mat) * convertHeight(cell_height, "mm", valueOnly = TRUE)) < 0.01)
write.csv(heatmap_body, layout_out, row.names = FALSE)
print(heatmap_body)
