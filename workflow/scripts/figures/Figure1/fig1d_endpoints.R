library(dplyr)
library(grid)

if (exists("snakemake")) {
  csv_path <- snakemake@input[["csv"]]
  plot_path <- snakemake@output[["plot"]]
} else {
  csv_path <- "results/figures/Figure1/Fig1d_endpoints.csv"
  plot_path <- "plots/figures/Figure1/Fig1d_endpoints.pdf"
}

disease_levels <- c("DN", "FSGS", "IgAN", "MN", "TIN")
endpoints <- c(endpoint_krt = "Dialysis/\ntransplant",
               endpoint_crea_doubling = "Creatinine\ndoubling",
               endpoint_egfr40_decline = "eGFR\n40% drop",
               proteinuria_increase = "Proteinuria\nincrease",
               endpoint_composite = "Any\nendpoint")

# Counts per disease x endpoint x status (fig1d_endpoints_data.R); status "NA" is a category
# (blank or not evaluable), so it must not be read as missing
cells <- read.csv(csv_path, na.strings = character(0), stringsAsFactors = FALSE)
patients <- dplyr::distinct(cells, disease, n = n_patients)
row_names <- c(disease_levels, "All")

# Black-and-white table drawn in grid, in cm: half of the usable A4 width (8.5 cm), 8 pt text.
# Each endpoint has three sub-columns: yes / no / NA.
width_cm <- 8.5
label_w <- 1.0
header_h <- 0.8
sub_h <- 0.4
row_h <- 0.7
pad <- 0.1
n_ep <- length(endpoints)
sub_w <- (width_cm - label_w - 2 * pad) / (3 * n_ep)
height_cm <- 2 * pad + header_h + sub_h + length(row_names) * row_h

text_gp <- function(face = "plain") gpar(fontsize = 8, lineheight = 0.9, fontface = face)
x_sub <- function(j, k) unit(pad + label_w + ((j - 1) * 3 + k - 0.5) * sub_w, "cm")
x_ep <- function(j) x_sub(j, 2)
y_row <- function(i) unit(height_cm - pad - header_h - sub_h - (i - 0.5) * row_h, "cm")
rule <- function(y_cm, lwd, x0 = pad, x1 = width_cm - pad) {
  grid.segments(unit(x0, "cm"), unit(y_cm, "cm"), unit(x1, "cm"), unit(y_cm, "cm"), gp = gpar(lwd = lwd))
}

pdf(plot_path, width = width_cm / 2.54, height = height_cm / 2.54)
grid.newpage()
top <- height_cm - pad
sub_top <- top - header_h
body_top <- sub_top - sub_h
rule(top, 1.2)
for (j in seq_len(n_ep)) {
  grid.text(endpoints[[j]], x = x_ep(j), y = unit(top - header_h / 2 + 0.03, "cm"), gp = text_gp("bold"))
  # thin rule under each endpoint name, then Yes / No / NA
  rule(sub_top, 0.4, x0 = pad + label_w + (j - 1) * 3 * sub_w + 0.04, x1 = pad + label_w + j * 3 * sub_w - 0.04)
  for (k in 1:3) {
    grid.text(c("Yes", "No", "NA")[k], x = x_sub(j, k), y = unit(sub_top - sub_h / 2, "cm"), gp = text_gp())
  }
}
rule(body_top, 0.8)
for (i in seq_along(row_names)) {
  n_i <- patients$n[patients$disease == row_names[i]]
  grid.text(c(row_names[i], sprintf("n=%d", n_i)), x = unit(pad + 0.05, "cm"),
            y = unit(c(0.15, -0.15), "cm") + y_row(i), just = "left",
            gp = gpar(fontsize = 8, fontface = c("bold", "plain")))
  for (j in seq_len(n_ep)) {
    for (k in 1:3) {
      value <- cells$n[cells$disease == row_names[i] & cells$endpoint == names(endpoints)[j] &
                         cells$status == c("yes", "no", "NA")[k]]
      grid.text(as.character(value), x = x_sub(j, k), y = y_row(i), gp = text_gp())
    }
  }
}
rule(body_top - length(disease_levels) * row_h, 0.4)
rule(pad, 1.2)
# thin vertical rules separate the endpoint groups
for (j in seq_len(n_ep - 1)) {
  x <- pad + label_w + j * 3 * sub_w
  grid.segments(unit(x, "cm"), unit(sub_top - 0.05, "cm"), unit(x, "cm"), unit(pad + 0.05, "cm"),
                gp = gpar(lwd = 0.4, col = "grey40"))
}
dev.off()
