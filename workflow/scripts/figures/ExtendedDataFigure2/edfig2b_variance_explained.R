# Extended Data Fig 2b: variance explained per view by each factor; views ordered by the variance
# explained by the factor of interest. Drawn from edfig2b_variance_explained_data.R.
library(ggplot2)
library(magrittr)
library(dplyr)

if (exists("snakemake")) {
  r2_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
  factor <- snakemake@params[["factor"]]
} else {
  r2_path <- "results/figures/ExtendedDataFigure2/EDFig2b_variance_explained.csv"
  plot_path <- "plots/figures/ExtendedDataFigure2/EDFig2b_variance_explained.pdf"
  factor <- "Factor1"
}

r2 <- read.csv(r2_path)

view_order <- r2 %>%
  dplyr::filter(Factor == factor) %>%
  dplyr::arrange(R2) %>%
  dplyr::pull(View)

p <- r2 %>%
  dplyr::mutate(View = factor(View, levels = view_order),
                Factor = sub("Factor", "", Factor)) %>%
  ggplot(aes(x = Factor, y = View, fill = R2)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", R2)), size = 2.4) +
  scale_fill_viridis_c(option = "plasma", limits = c(0, max(r2$R2)), name = "Variance\nexplained (%)") +
  labs(x = "Factor", y = "View") +
  theme_classic(base_size = 9)

ggsave(plot_path, p, width = 9, height = 7, units = "cm", useDingbats = FALSE)
