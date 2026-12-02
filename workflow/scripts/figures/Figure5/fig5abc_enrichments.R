# Fig 5a-c: Factor 1 enrichment heatmaps (views as rows; Hallmark NES, PROGENy and CollecTRI
# activities as columns; * = adjusted P < 0.05; grey = not tested), drawn from the source data written
# by fig5abc_enrichments_data.R.
if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  png_path <- snakemake@output[["png"]]
  view_order <- unlist(snakemake@params[["views"]])
} else {
  csv_path <- "results/figures/Figure5/Fig5abc_enrichments.csv"
  pdf_path <- "plots/figures/Figure5/Fig5abc_enrichments.pdf"
  png_path <- "plots/figures/Figure5/Fig5abc_enrichments.png"
  view_order <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(grid)
  library(readr)
  library(stringr)
  library(tidyr)
})

# Figure geometry (absolute units; see Nature figure guidelines).
# The figure is a single horizontal strip: views are rows, gene sets / pathways / TFs are columns.
# Column labels are at 45 degrees; adjacent labels are tile_mm * sin(45) apart, so tile_mm = 2.95 gives
# ~2.1 mm between 7 pt labels.
font_family <- "Arial"
font_size <- 7          # pt, every text element
tile_mm <- 2.95         # side length of one (square) heatmap tile
label_angle <- 45       # degrees, column labels
colourbar_mm <- 20      # length of each colour bar
gap_mm <- 0.5           # minimum horizontal gap between panels (each panel also has a 1 mm margin)
page_width_cm <- 17     # full A4 width minus 2 cm margins
max_height_mm <- 89.1   # 30% of the A4 height (297 mm)
star_size <- font_size / ggplot2::.pt

heatmap_theme <- ggplot2::theme_classic() +
  ggplot2::theme(
    text = ggplot2::element_text(family = font_family, size = font_size),
    axis.text = ggplot2::element_text(size = font_size, colour = "black"),
    axis.text.x = ggplot2::element_text(angle = label_angle, hjust = 1, vjust = 1),
    axis.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = font_size),
    legend.title = ggplot2::element_text(size = font_size, margin = ggplot2::margin(r = 2, unit = "mm")),
    plot.title = ggplot2::element_text(size = font_size, hjust = 0, margin = ggplot2::margin(b = 1, unit = "mm")),
    plot.title.position = "panel",
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(1, "mm"),
    plot.margin = ggplot2::margin(1, 1, 1, 1, unit = "mm")
  )

# Tiles of features not tested in a view (NA score) are drawn in this colour
untested_fill <- "grey80"

# Signed heatmap with views as rows (first view on top) and the features as columns
signed_heatmap <- function(tbl, x, fill, sig, title, fill_title, show_views) {
  max_abs <- max(abs(tbl[[fill]]), na.rm = TRUE)
  tbl$view <- factor(tbl$view, levels = rev(view_order))
  p <- ggplot2::ggplot(tbl, ggplot2::aes(x = .data[[x]], y = .data$view, fill = .data[[fill]])) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(ggplot2::aes(label = .data[[sig]]), colour = "white", size = star_size, family = font_family) +
    ggplot2::scale_fill_gradient2(
      low = "blue", mid = "white", high = "red", midpoint = 0,
      limits = c(-max_abs, max_abs), na.value = untested_fill
    ) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(title = title, fill = fill_title) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(
      theme = ggplot2::theme(
        legend.title.position = "left",
        legend.key.width = grid::unit(colourbar_mm, "mm"),
        legend.key.height = grid::unit(2, "mm")
      )
    )) +
    heatmap_theme
  if (!show_views) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  }
  p
}

# One row per tile (fig5abc_enrichments_data.R); columns keep their plotted order (column_order)
source_tbl <- readr::read_csv(csv_path, show_col_types = FALSE) %>%
  dplyr::mutate(significance = dplyr::coalesce(.data$significance, ""))
# Rows in the order tidyr::complete() gave them in the data script (view, then feature name for a and
# column order for b, c): tiles are drawn in row order and their anti-aliased edges overlap
panel_tbl <- function(panel_id, column) {
  tbl <- dplyr::filter(source_tbl, .data$panel == panel_id)
  levels <- tbl %>% dplyr::distinct(.data$column_order, .data$label) %>% dplyr::arrange(.data$column_order)
  tbl <- if (panel_id == "a") {
    dplyr::arrange(tbl, .data$view_order, .data$feature)
  } else {
    dplyr::arrange(tbl, .data$view_order, .data$column_order)
  }
  tbl %>% dplyr::transmute(
    view = factor(.data$view, levels = .env$view_order),
    !!column := factor(.data$label, levels = levels$label),
    score = .data$score,
    sig = .data$significance
  )
}
hallmark_plot_tbl <- dplyr::rename(panel_tbl("a", "Label"), NES = "score")
progeny_plot_tbl <- dplyr::rename(panel_tbl("b", "Pathway"), act = "score")
collectri_plot_tbl <- dplyr::rename(panel_tbl("c", "TF"), act = "score")

p_hallmark <- signed_heatmap(hallmark_plot_tbl, "Label", "NES", "sig", "Hallmark gene sets (GSEA)", "NES", show_views = TRUE)
p_progeny <- signed_heatmap(progeny_plot_tbl, "Pathway", "act", "sig", "PROGENy pathways", "Activity", show_views = FALSE)
p_collectri <- signed_heatmap(collectri_plot_tbl, "TF", "act", "sig", "CollecTRI TFs", "Activity", show_views = FALSE)

# Fix every panel body to whole tiles, then measure each panel's absolute size
# Build one panel without its legend and fix its body to whole tiles; the legend is returned
# separately so all legends can be drawn on one shared row below the panels.
# pad_left: widen the gtable on the left when the first rotated column labels reach past its left
# edge (only needed for the leftmost panel; the others may extend under their neighbour, whose
# labels run parallel to theirs).
fixed_gtable <- function(p, n_rows, labels, pad_left = FALSE) {
  n_cols <- length(labels)
  g_full <- ggplot2::ggplotGrob(p)
  legend_idx <- which(g_full$layout$name == "guide-box-bottom")
  legend <- g_full$grobs[[legend_idx]]
  g <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "none"))
  panel <- g$layout[g$layout$name == "panel", ]
  g$widths[panel$l] <- grid::unit(n_cols * tile_mm, "mm")
  g$heights[panel$t] <- grid::unit(n_rows * tile_mm, "mm")
  # Collapse the flexible null units left by ggplot so the gtable has a fixed size
  g$widths[grid::unitType(g$widths) == "null"] <- grid::unit(0, "mm")
  g$heights[grid::unitType(g$heights) == "null"] <- grid::unit(0, "mm")
  if (pad_left) {
    gp <- grid::gpar(fontfamily = font_family, fontsize = font_size)
    label_w <- vapply(labels, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "mm", valueOnly = TRUE), numeric(1))
    label_h <- grid::convertHeight(grid::grobHeight(grid::textGrob("Xg", gp = gp)), "mm", valueOnly = TRUE)
    # Horizontal reach of each rotated label to the left of its tick, minus the tick's offset in the body
    reach_mm <- label_w * cos(label_angle * pi / 180) + label_h * sin(label_angle * pi / 180) - (seq_len(n_cols) - 0.5) * tile_mm
    left_of_body_mm <- grid::convertWidth(sum(g$widths[seq_len(panel$l - 1L)]), "mm", valueOnly = TRUE)
    extra_mm <- max(reach_mm) - left_of_body_mm
    if (extra_mm > 0) g$widths[1] <- g$widths[1] + grid::unit(extra_mm, "mm")
  }
  panel <- g$layout[g$layout$name == "panel", ]
  list(
    g = g,
    legend = legend,
    width = grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE),
    height = grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE),
    body_left = grid::convertWidth(sum(g$widths[seq_len(panel$l - 1L)]), "mm", valueOnly = TRUE),
    body_top = grid::convertHeight(sum(g$heights[seq_len(panel$t - 1L)]), "mm", valueOnly = TRUE),
    body_width = n_cols * tile_mm,
    legend_width = grid::convertWidth(sum(legend$widths), "mm", valueOnly = TRUE),
    legend_height = grid::convertHeight(sum(legend$heights), "mm", valueOnly = TRUE)
  )
}

# Build and measure the gtables on a cairo device with Arial, so text widths match the final output
measure_file <- tempfile(fileext = ".pdf")
grDevices::cairo_pdf(measure_file, width = page_width_cm / 2.54, height = 25.7 / 2.54, family = font_family)
n_views <- length(view_order)
panels <- list(
  fixed_gtable(p_hallmark, n_views, levels(hallmark_plot_tbl$Label), pad_left = TRUE),
  fixed_gtable(p_progeny, n_views, levels(progeny_plot_tbl$Pathway)),
  fixed_gtable(p_collectri, n_views, levels(collectri_plot_tbl$TF))
)
invisible(grDevices::dev.off())
unlink(measure_file)
geom <- function(name) vapply(panels, function(x) x[[name]], numeric(1))
if (diff(range(geom("body_top"))) > 0.01) {
  stop("Panel bodies do not start at the same height: ", paste(round(geom("body_top"), 2), collapse = ", "), call. = FALSE)
}

legend_gap_mm <- 1.5    # space between the deepest column labels and the legend row
total_width_mm <- sum(geom("width")) + gap_mm * (length(panels) - 1L)
legend_top_mm <- max(geom("height")) + legend_gap_mm
page_height_mm <- legend_top_mm + max(geom("legend_height")) + 1
message(sprintf(
  "Panel sizes without legends (mm, w x h): %s; legends start %.1f mm from the top; total width %.1f mm, page %.1f x %.1f cm",
  paste(sprintf("%.1f x %.1f", geom("width"), geom("height")), collapse = "; "),
  legend_top_mm, total_width_mm, page_width_cm, page_height_mm / 10
))
if (total_width_mm > page_width_cm * 10) {
  stop(sprintf("Panels need %.1f mm, more than the %.0f mm page width.", total_width_mm, page_width_cm * 10), call. = FALSE)
}
if (page_height_mm > max_height_mm) {
  stop(sprintf("Figure needs %.1f mm height, more than the %.1f mm budget.", page_height_mm, max_height_mm), call. = FALSE)
}

# Spread the slack evenly into the gaps so the figure spans the full page width
gap_used_mm <- gap_mm + (page_width_cm * 10 - total_width_mm) / (length(panels) - 1L)
panel_x_mm <- cumsum(c(0, head(geom("width"), -1L) + gap_used_mm))

# Each legend is centred under its heatmap body, kept inside the page, and must not overlap the next legend
legend_x_mm <- panel_x_mm + geom("body_left") + geom("body_width") / 2 - geom("legend_width") / 2
legend_x_mm <- pmin(pmax(legend_x_mm, 0), page_width_cm * 10 - geom("legend_width"))
legend_right_mm <- legend_x_mm + geom("legend_width")
if (any(head(legend_right_mm, -1L) > tail(legend_x_mm, -1L))) {
  stop("Legends overlap on the shared legend row.", call. = FALSE)
}

draw_figure <- function() {
  grid::grid.newpage()
  for (i in seq_along(panels)) {
    grid::pushViewport(grid::viewport(
      x = grid::unit(panel_x_mm[i], "mm"), y = grid::unit(1, "npc"),
      width = grid::unit(panels[[i]]$width, "mm"), height = grid::unit(panels[[i]]$height, "mm"),
      just = c("left", "top")
    ))
    grid::grid.draw(panels[[i]]$g)
    grid::popViewport()
    grid::pushViewport(grid::viewport(
      x = grid::unit(legend_x_mm[i], "mm"), y = grid::unit(1, "npc") - grid::unit(legend_top_mm, "mm"),
      width = grid::unit(panels[[i]]$legend_width, "mm"), height = grid::unit(panels[[i]]$legend_height, "mm"),
      just = c("left", "top")
    ))
    grid::grid.draw(panels[[i]]$legend)
    grid::popViewport()
  }
}

if (!exists("snakemake")) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
}

grDevices::cairo_pdf(pdf_path, width = page_width_cm / 2.54, height = page_height_mm / 25.4, family = font_family)
draw_figure()
invisible(grDevices::dev.off())

grDevices::png(png_path, width = page_width_cm / 2.54, height = page_height_mm / 25.4, units = "in", res = 300, type = "cairo", family = font_family)
draw_figure()
invisible(grDevices::dev.off())
