if (exists("snakemake")) {
  loadings_path <- snakemake@input[["loadings"]]
  centering_means_path <- snakemake@input[["centering_means"]]
  # The data rule (no pdf output) selects the genes and writes the plotted table as csv; the plot rule
  # draws from that csv
  csv_in <- snakemake@input[["csv"]]
  csv_path <- snakemake@output[["csv"]]
  pdf_path <- snakemake@output[["pdf"]]
  factor_name <- snakemake@params[["factor"]]
  top_n_by_view <- unlist(snakemake@params[["top_n_by_view"]])
  centering_group <- snakemake@params[["centering_group"]]
  view_order <- unlist(snakemake@params[["views"]])
  panel_groups <- snakemake@params[["panel_groups"]]
  rel_widths <- unlist(snakemake@params[["rel_widths"]])
  width_cm <- snakemake@params[["width"]]
  height_cm <- snakemake@params[["height"]]
  font_size <- snakemake@params[["font_size"]]
} else {
  loadings_path <- "results/MCFA/loadings~hvg~5.csv"
  centering_means_path <- "results/MCFA/centering_means~hvg~5.csv"
  csv_in <- NULL
  csv_path <- "results/figures/Figure3/Fig3a_loadings.csv"
  pdf_path <- NULL
  factor_name <- "Factor1"
  top_n_by_view <- c(PT = 20L, DCT = 10L, PEC = 10L, TAL = 10L, CNT_PC = 10L, Stromal = 10L)
  centering_group <- "group1"
  view_order <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
  panel_groups <- list("PT", c("DCT", "PEC"), c("TAL", "CNT_PC"), "Stromal")
  rel_widths <- c(1.16, 1, 1, 0.88)
  width_cm <- 17
  height_cm <- 7.5
  font_size <- 7
}
# Each panel group is one column
panel_groups <- lapply(panel_groups, unlist)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

strip_view_prefix <- function(variable) {
  sub("^[^:]+:", "", as.character(variable))
}

read_table_with_optional_index <- function(path) {
  tbl <- read.csv(path, check.names = FALSE)
  if (names(tbl)[1] %in% c("", "X")) {
    tbl <- tbl[, -1, drop = FALSE]
  }
  tbl
}

if (is.null(csv_in)) {
  loadings <- read_table_with_optional_index(loadings_path)
  centering_means <- read_table_with_optional_index(centering_means_path)

  factor_loadings <- loadings %>%
    dplyr::filter(.data$Factor == factor_name, .data$view %in% view_order) %>%
    dplyr::mutate(
      view = factor(.data$view, levels = view_order),
      gene = as.character(.data$variable)
    )

  selected_genes <- factor_loadings %>%
    dplyr::mutate(abs_loading = abs(.data$Loading)) %>%
    dplyr::group_by(.data$view) %>%
    dplyr::group_modify(~ dplyr::slice_max(
      .x,
      order_by = .x$abs_loading,
      n = top_n_by_view[[as.character(.y$view)]],
      with_ties = FALSE
    )) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(.data$view, dplyr::desc(.data$Loading), .data$gene) %>%
    dplyr::mutate(
      source_view = as.character(.data$view),
      gene_id = paste(.data$source_view, .data$gene, sep = ":"),
      source_loading = .data$Loading
    ) %>%
    dplyr::select(dplyr::all_of(c("source_view", "gene", "gene_id", "source_loading")))

  centering_means <- centering_means %>%
    dplyr::filter(.data$group == centering_group, .data$view %in% view_order) %>%
    dplyr::mutate(gene = strip_view_prefix(.data$variable)) %>%
    dplyr::select(dplyr::all_of(c("view", "gene", "centering_mean")))

  plot_data <- selected_genes %>%
    dplyr::left_join(
      factor_loadings %>%
        dplyr::select(dplyr::all_of(c("view", "gene", "Loading"))),
      by = "gene",
      relationship = "many-to-many"
    ) %>%
    dplyr::left_join(
      centering_means,
      by = c("view", "gene")
    ) %>%
    dplyr::mutate(
      source_view = factor(.data$source_view, levels = view_order),
      view = factor(.data$view, levels = view_order),
      gene_id = factor(.data$gene_id, levels = rev(unique(selected_genes$gene_id)))
    )
  readr::write_csv(
    dplyr::select(plot_data, dplyr::all_of(c("source_view", "gene", "gene_id", "source_loading",
                                              "view", "Loading", "centering_mean"))),
    csv_path
  )
} else {
  # Plotted table as written above: one row per selected gene and view, in plotted gene order
  plot_data <- read.csv(csv_in, check.names = FALSE)
  selected_genes <- dplyr::distinct(plot_data, .data$source_view, .data$gene, .data$gene_id, .data$source_loading)
  plot_data <- plot_data %>%
    dplyr::mutate(
      source_view = factor(.data$source_view, levels = view_order),
      view = factor(.data$view, levels = view_order),
      gene_id = factor(.data$gene_id, levels = rev(unique(selected_genes$gene_id)))
    )
}
if (is.null(pdf_path)) quit(save = "no")

max_abs_loading <- max(abs(plot_data$Loading), na.rm = TRUE)
gene_labels <- stats::setNames(selected_genes$gene, selected_genes$gene_id)

make_panel <- function(panel_views) {
  ggplot2::ggplot(
    # Keep every view on the x axis, also where none of the column's genes has a loading (e.g. masked genes)
    droplevels(dplyr::filter(plot_data, .data$source_view %in% panel_views)) %>%
      dplyr::mutate(view = factor(as.character(.data$view), levels = view_order)),
    ggplot2::aes(x = .data$view, y = .data$gene_id)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$centering_mean, color = .data$Loading),
      alpha = 0.9
    ) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$source_view),
      scales = "free_y",
      space = "free_y"
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_discrete(labels = gene_labels) +
    ggplot2::scale_color_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-max_abs_loading, max_abs_loading),
      name = "Loading"
    ) +
    ggplot2::scale_size_continuous(
      range = c(0.5, 3),
      limits = range(plot_data$centering_mean),
      name = "Mean log1p"
    ) +
    ggplot2::guides(
      size = ggplot2::guide_legend(order = 1),
      color = ggplot2::guide_colourbar(
        order = 2,
        barheight = grid::unit(14, "mm"),
        barwidth = grid::unit(3, "mm")
      )
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = font_size) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "Arial"),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = font_size),
      axis.text.y = ggplot2::element_text(size = font_size),
      panel.spacing.y = grid::unit(2, "mm"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = font_size, colour = "grey50", margin = ggplot2::margin(0, 0, 0, 1)),
      plot.margin = ggplot2::margin(2, 1, 2, 1),
      legend.text = ggplot2::element_text(size = font_size),
      legend.key.size = grid::unit(3, "mm")
    )
}

# Fix the physical height of every facet panel so rows have the same pitch in
# all columns; a trailing null-height row pushes the plot to the top of its cell.
row_pitch_mm <- 3
fix_panel_heights <- function(p, panel_views) {
  g <- ggplot2::ggplotGrob(p)
  panel_rows <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)]))
  n_rows <- vapply(
    panel_views,
    function(v) sum(selected_genes$source_view == v),
    numeric(1)
  )
  g$heights[panel_rows] <- grid::unit(n_rows * row_pitch_mm, "mm")
  gtable::gtable_add_rows(g, grid::unit(1, "null"))
}

panels <- lapply(panel_groups, make_panel)
n_panels <- length(panels)
dot_legend <- cowplot::get_legend(
  panels[[n_panels]] + ggplot2::theme(legend.box = "horizontal")
)
no_legend <- ggplot2::theme(legend.position = "none")
panels[[1]] <- panels[[1]] +
  ggplot2::theme(plot.margin = ggplot2::margin(2, 1, 2, 4, unit = "mm"))
columns <- lapply(seq_len(n_panels), function(i) {
  fix_panel_heights(panels[[i]] + no_legend, panel_groups[[i]])
})
# The legend sits under the last column
columns[[n_panels]] <- cowplot::plot_grid(
  columns[[n_panels]],
  dot_legend,
  ncol = 1,
  rel_heights = c(0.6, 0.4)
)

p_dot <- cowplot::plot_grid(
  plotlist = columns,
  nrow = 1,
  rel_widths = rel_widths
)

ggplot2::ggsave(
  filename = pdf_path,
  plot = p_dot,
  width = width_cm,
  height = height_cm,
  units = "cm",
  device = grDevices::cairo_pdf,
  family = "Arial"
)
