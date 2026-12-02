# Source data for Fig 5a-c: Factor 1 enrichments per view, one row per plotted tile:
#   a - MSigDB Hallmark, preranked GSEA (NES); sets with FDR < 0.05 in >= 1 view
#   b - PROGENy pathways, ULM activity; pathways with padj < 0.05 in >= 1 view
#   c - CollecTRI TFs, ULM activity; TFs with FDR < 0.05 and >= 20 targets among the view genes in >= 1 view
# Tiles not tested in a view have no score (drawn grey).
if (exists("snakemake")) {
  collectri_path <- snakemake@input[["collectri"]]
  progeny_path <- snakemake@input[["progeny"]]
  hallmark_path <- snakemake@input[["hallmark"]]
  loadings_path <- snakemake@input[["loadings"]]
  collectri_net_path <- snakemake@input[["collectri_net"]]
  csv_path <- snakemake@output[["csv"]]
  factor_name <- snakemake@params[["factor"]]
  view_order <- unlist(snakemake@params[["views"]])
} else {
  collectri_path <- "results/MCFA/acts_collectri.csv"
  progeny_path <- "results/MCFA/acts_progeny.csv"
  hallmark_path <- "results/MCFA/hallmark_gsea_Factor1.csv"
  loadings_path <- "results/MCFA/loadings~hvg~5.csv"
  collectri_net_path <- "results/prior_knowledge/collectri.csv"
  csv_path <- "results/figures/Figure5/Fig5abc_enrichments.csv"
  factor_name <- "Factor1"
  view_order <- c("PT", "DCT", "PEC", "TAL", "CNT_PC", "Stromal")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(readr)
  library(stringr)
  library(tidyr)
})

# Short column labels for Hallmark sets; the full MSigDB names are written next to them in the
# source-data CSV (and belong in the figure legend).
hallmark_labels <- c(
  ADIPOGENESIS = "Adipogenesis", ALLOGRAFT_REJECTION = "Allograft rej.",
  ANDROGEN_RESPONSE = "Androgen resp.", ANGIOGENESIS = "Angiogenesis",
  APICAL_JUNCTION = "Apical junction", APICAL_SURFACE = "Apical surface",
  APOPTOSIS = "Apoptosis", BILE_ACID_METABOLISM = "Bile acid met.",
  CHOLESTEROL_HOMEOSTASIS = "Cholesterol", COAGULATION = "Coagulation",
  COMPLEMENT = "Complement", DNA_REPAIR = "DNA repair", E2F_TARGETS = "E2F targets",
  EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT", ESTROGEN_RESPONSE_EARLY = "Estrogen early",
  ESTROGEN_RESPONSE_LATE = "Estrogen late", FATTY_ACID_METABOLISM = "Fatty acid met.",
  G2M_CHECKPOINT = "G2M checkpoint", GLYCOLYSIS = "Glycolysis",
  HEDGEHOG_SIGNALING = "Hedgehog", HEME_METABOLISM = "Heme met.", HYPOXIA = "Hypoxia",
  IL2_STAT5_SIGNALING = "IL2/STAT5", IL6_JAK_STAT3_SIGNALING = "IL6/JAK/STAT3",
  INFLAMMATORY_RESPONSE = "Inflammatory", INTERFERON_ALPHA_RESPONSE = "IFN-alpha resp.",
  INTERFERON_GAMMA_RESPONSE = "IFN-gamma resp.", KRAS_SIGNALING_DN = "KRAS down",
  KRAS_SIGNALING_UP = "KRAS up", MITOTIC_SPINDLE = "Mitotic spindle",
  MTORC1_SIGNALING = "mTORC1", MYC_TARGETS_V1 = "MYC targets v1",
  MYC_TARGETS_V2 = "MYC targets v2", MYOGENESIS = "Myogenesis", NOTCH_SIGNALING = "NOTCH",
  OXIDATIVE_PHOSPHORYLATION = "OxPhos", P53_PATHWAY = "p53 pathway",
  PANCREAS_BETA_CELLS = "Pancreas beta", PEROXISOME = "Peroxisome",
  PI3K_AKT_MTOR_SIGNALING = "PI3K/AKT/mTOR", PROTEIN_SECRETION = "Protein secretion",
  REACTIVE_OXYGEN_SPECIES_PATHWAY = "ROS pathway", SPERMATOGENESIS = "Spermatogenesis",
  TGF_BETA_SIGNALING = "TGF-beta", TNFA_SIGNALING_VIA_NFKB = "TNFA via NFKB",
  UNFOLDED_PROTEIN_RESPONSE = "UPR", UV_RESPONSE_DN = "UV resp. down",
  UV_RESPONSE_UP = "UV resp. up", WNT_BETA_CATENIN_SIGNALING = "WNT/beta-catenin",
  XENOBIOTIC_METABOLISM = "Xenobiotic met."
)

read_csv_drop_index <- function(path) {
  tbl <- readr::read_csv(path, show_col_types = FALSE)
  if (names(tbl)[1] %in% c("", "X", "...1")) {
    tbl <- tbl[, -1, drop = FALSE]
  }
  names(tbl) <- make.names(names(tbl), unique = TRUE)
  tbl
}

collectri <- read_csv_drop_index(collectri_path)
progeny <- read_csv_drop_index(progeny_path)
hallmark <- read_csv_drop_index(hallmark_path)

collectri <- collectri %>%
  dplyr::filter(.data$Factor == factor_name, .data$view %in% view_order) %>%
  dplyr::mutate(view = factor(.data$view, levels = view_order))
progeny <- progeny %>%
  dplyr::filter(.data$Factor == factor_name, .data$view %in% view_order) %>%
  dplyr::mutate(view = factor(.data$view, levels = view_order))
hallmark <- hallmark %>%
  dplyr::filter(.data$Factor == factor_name, .data$view %in% view_order) %>%
  dplyr::mutate(
    Term = stringr::str_remove(.data$Term, "^HALLMARK_"),
    view = factor(.data$view, levels = view_order)
  )

# Add a row for every view x feature combination; combinations without a score (feature not tested
# in that view, e.g. too few targets among the view's genes) keep NA and are drawn in grey
complete_tiles <- function(tbl, ...) {
  tbl %>%
    tidyr::complete(view, ...) %>%
    dplyr::mutate(sig = dplyr::coalesce(.data$sig, ""))
}

# a: Hallmark GSEA, every set with FDR < 0.05 in at least one plotted view, ordered by mean NES (highest left)
hallmark_sets <- hallmark %>%
  dplyr::group_by(.data$Term) %>%
  dplyr::summarise(any_sig = any(.data$FDR.p.value < 0.05), mean_nes = mean(.data$NES), .groups = "drop") %>%
  dplyr::filter(.data$any_sig) %>%
  dplyr::arrange(dplyr::desc(.data$mean_nes))
hallmark_plot_tbl <- hallmark %>%
  dplyr::filter(.data$Term %in% hallmark_sets$Term) %>%
  dplyr::mutate(
    Label = factor(unname(hallmark_labels[.data$Term]), levels = unname(hallmark_labels[hallmark_sets$Term])),
    sig = ifelse(.data$FDR.p.value < 0.05, "*", "")
  ) %>%
  complete_tiles(tidyr::nesting(Term, Label))

# b: PROGENy pathway activities (ULM on weighted footprints), only pathways with padj < 0.05 in at
# least one plotted view, ordered by activity (highest left)
progeny_sig <- progeny %>%
  dplyr::group_by(.data$Pathway) %>%
  dplyr::summarise(any_sig = any(.data$padj < 0.05), .groups = "drop") %>%
  dplyr::filter(.data$any_sig) %>%
  dplyr::pull(.data$Pathway)
message(sprintf(
  "PROGENy: %d of %d pathways significant in >= 1 plotted view (kept: %s)",
  length(progeny_sig), dplyr::n_distinct(progeny$Pathway), paste(progeny_sig, collapse = ", ")
))
progeny_plot_tbl <- progeny %>%
  dplyr::filter(.data$Pathway %in% progeny_sig) %>%
  dplyr::arrange(dplyr::desc(.data$act)) %>%
  dplyr::mutate(
    Pathway = forcats::fct_inorder(.data$Pathway),
    sig = ifelse(.data$padj < 0.05, "*", "")
  ) %>%
  complete_tiles(Pathway)

# c: CollecTRI TF activities. Shown are TFs with FDR < 0.05 in at least one view in which at least
# min_tf_targets of their targets are among the genes of that view (ULM t-values from very small
# target sets are unstable), ordered by activity (highest left)
min_tf_targets <- 20L
collectri_net <- read_csv_drop_index(collectri_net_path)
view_genes <- read_csv_drop_index(loadings_path)
view_genes <- view_genes %>%
  dplyr::filter(.data$Factor == factor_name, .data$view %in% view_order) %>%
  dplyr::distinct(.data$view, .data$variable)
tf_targets_in_view <- view_genes %>%
  dplyr::inner_join(
    dplyr::distinct(collectri_net, TF = .data$source, variable = .data$target),
    by = "variable", relationship = "many-to-many"
  ) %>%
  dplyr::count(.data$view, .data$TF, name = "n_targets") %>%
  dplyr::mutate(view = factor(.data$view, levels = view_order))
collectri <- collectri %>% dplyr::left_join(tf_targets_in_view, by = c("view", "TF"))
select_tfs <- collectri %>%
  dplyr::filter(.data$padj < 0.05, .data$n_targets >= min_tf_targets) %>%
  dplyr::distinct(.data$TF) %>%
  dplyr::pull(.data$TF)
message(sprintf(
  "CollecTRI: %d TFs with FDR < 0.05 and >= %d targets in >= 1 plotted view (of %d with FDR < 0.05 in any view): %s",
  length(select_tfs), min_tf_targets, dplyr::n_distinct(collectri$TF[collectri$padj < 0.05]), paste(select_tfs, collapse = ", ")
))
collectri_plot_tbl <- collectri %>%
  dplyr::filter(.data$TF %in% select_tfs) %>%
  dplyr::arrange(dplyr::desc(.data$act)) %>%
  dplyr::mutate(
    TF = forcats::fct_inorder(.data$TF),
    sig = ifelse(.data$padj < 0.05, "*", "")
  ) %>%
  complete_tiles(TF)

# Source data: every plotted tile, with the original feature name, the plotted label, the score,
# the adjusted p-value and the significance mark drawn on the tile
source_tbl <- dplyr::bind_rows(
  hallmark_plot_tbl %>% dplyr::transmute(
    panel = "a", resource = "MSigDB Hallmark", method = "preranked GSEA",
    feature = paste0("HALLMARK_", .data$Term), label = as.character(.data$Label),
    column_order = as.integer(.data$Label), view = as.character(.data$view),
    score_type = "NES", score = .data$NES, adj_p_value = .data$FDR.p.value, significance = .data$sig
  ),
  progeny_plot_tbl %>% dplyr::transmute(
    panel = "b", resource = "PROGENy", method = "ULM",
    feature = as.character(.data$Pathway), label = as.character(.data$Pathway),
    column_order = as.integer(.data$Pathway), view = as.character(.data$view),
    score_type = "activity", score = .data$act, adj_p_value = .data$padj, significance = .data$sig
  ),
  collectri_plot_tbl %>% dplyr::transmute(
    panel = "c", resource = "CollecTRI", method = "ULM",
    feature = as.character(.data$TF), label = as.character(.data$TF),
    column_order = as.integer(.data$TF), view = as.character(.data$view),
    score_type = "activity", score = .data$act, adj_p_value = .data$padj, significance = .data$sig,
    n_targets_in_view = .data$n_targets
  )
) %>%
  dplyr::mutate(factor = factor_name, view_order = match(.data$view, view_order), tested = !is.na(.data$score)) %>%
  dplyr::relocate("factor", .after = "method") %>%
  dplyr::arrange(.data$panel, .data$column_order, .data$view_order)
message(sprintf(
  "Source data: %d rows (a: %d, b: %d, c: %d), %d not tested (grey), %d marked significant",
  nrow(source_tbl), sum(source_tbl$panel == "a"), sum(source_tbl$panel == "b"),
  sum(source_tbl$panel == "c"), sum(!source_tbl$tested), sum(source_tbl$significance == "*")
))
readr::write_csv(source_tbl, csv_path)
