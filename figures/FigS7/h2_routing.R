# Figure S7. Routes from H2 to the two intracellular electron carriers of the seven Synergistota MAGs:
# [NiFe] group 3d (H2 to NAD(P)H and ferredoxin) and group 4d (Mbh) on one cell envelope.
# Drawn in millimetres (160 x 90 mm, 1 unit = 1 mm). Run from the repository root.

library(ggplot2)
library(ragg)

col_fd    <- "#4e79a7"
col_fd_d  <- "#2f5d8a"
col_fd_l  <- "#dce6f1"
col_nad   <- "#c08a5b"
col_nad_d <- "#8c5f36"
col_nad_l <- "#f4e7d9"
col_ion   <- "#8a8a8a"
col_mem   <- "#e9e4db"
col_txt   <- "#2b2b2b"
col_grey  <- "#9a9a9a"

theme_set(
  theme_void(base_family = "Inter") +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(),
          plot.caption = element_blank(), legend.position = "none",
          plot.margin = margin(0, 0, 0, 0))
)

s8 <- 3.163; s7 <- 3.163
ar <- arrow(length = unit(1.5, "mm"), type = "closed")
MX <- 170
M  <- function(x) MX - x

box <- function(x0, x1, y0, y1, border, fill = "white", lty = "solid", lw = 0.5)
  annotate("rect", xmin = M(x1), xmax = M(x0), ymin = y0, ymax = y1,
           fill = fill, colour = border, linetype = lty, linewidth = lw)

lab <- function(x, y, t, size = s8, col = col_txt, hjust = 0.5, fontface = "plain", parse = FALSE)
  annotate("text", x = M(x), y = y, label = t, size = size, colour = col, parse = parse,
           hjust = 1 - hjust, family = "Inter", fontface = fontface, lineheight = 0.95)

arr <- function(x0, y0, x1, y1, col, lw = 0.5, lty = "solid")
  annotate("segment", x = M(x0), y = y0, xend = M(x1), yend = y1,
           colour = col, linewidth = lw, linetype = lty, arrow = ar)

H2 <- "H[2]"

p <- ggplot() +

  box(8, 162, 96, 104, border = NA, fill = col_mem) +
  annotate("text", x = 8, y = 91, label = "cytoplasm", size = s7, colour = col_grey,
           hjust = 0, family = "Inter") +

  box(12, 56, 93, 107, border = col_fd, lw = 0.6) +
  box(44, 56, 93, 107, border = NA, fill = "#ededea") +
  annotate("segment", x = M(44), y = 93, xend = M(44), yend = 107,
           colour = col_fd, linewidth = 0.3) +
  lab(28, 100, "Mbh-type [NiFe]\nhydrogenase (4d)", s8, col_fd_d) +
  lab(50, 100, "Mrp", s7, col_ion) +
  arr(21, 115, 21, 108, col_fd, 0.6, lty = "22") +
  lab(21, 118, H2, s8, col_fd_d, parse = TRUE) +
  lab(38, 112.5, "uptake direction\nhypothesised", s7, col_grey) +
  arr(58, 109, 58, 91, col_ion, 0.4) +
  lab(58, 87.6, "Na^'+'*' or H'^'+'*' inward,'", s7, col_ion, parse = TRUE) +
  lab(58, 84.2, "'one ion per H'[2]", s7, col_ion, parse = TRUE) +

  box(60, 88, 93, 107, border = col_grey, lw = 0.5) +
  lab(74, 100, "hppA\nmembrane\npyrophosphatase", s7, col_txt) +
  arr(92, 89, 92, 111, col_ion, 0.5) +

  arr(120, 115, 120, 89, col_nad, 0.6) +
  lab(120, 118, H2, s8, col_nad_d, parse = TRUE) +
  box(100, 140, 76, 88, border = col_nad, lw = 0.6) +
  lab(120, 82, "[NiFe] hydrogenase (3d)\nHydABCSL", s8, col_nad_d) +

  arr(30, 92, 30, 81, col_fd, 0.6) +
  box(14, 58, 72, 80, border = col_fd, fill = col_fd_l) +
  lab(36, 76, "reduced ferredoxin\n-500 mV assumed", s8, col_fd_d) +

  arr(120, 75, 120, 71, col_nad, 0.6) +
  annotate("path", x = M(c(99, 63, 63, 59)), y = c(81, 81, 78.5, 78.5),
           colour = col_fd, linewidth = 0.6, linejoin = "mitre", arrow = ar) +
  box(98, 146, 62, 70, border = col_nad, fill = col_nad_l) +
  lab(122, 66, "NAD(P)H\n-320 mV", s8, col_nad_d) +

  annotate("segment", x = M(59), y = 75, xend = M(97), yend = 68, colour = col_grey,
           linewidth = 0.4, linetype = "22",
           arrow = arrow(length = unit(1.3, "mm"), type = "closed", ends = "both")) +
  lab(78, 76, "NfnAB\n2 of 7", s7, col_grey) +

  arr(36, 71, 36, 64, col_fd, 0.6) +
  box(10, 62, 54, 63, border = col_fd, lw = 0.5) +
  lab(36, 58.5, "POR, KOR, IOR\nreductive carboxylation", s8, col_fd_d) +
  arr(36, 53, 36, 48.5, col_fd, 0.6) +
  lab(36, 43.5, "pyruvate, 2-oxoglutarate,\naryl 2-oxoacids", s8, col_txt) +
  arr(36, 39.5, 36, 37.5, col_fd, 0.6) +
  lab(36, 34.5, "biomass", s8, col_txt, fontface = "bold") +

  arr(122, 61, 122, 58, col_nad, 0.6) +
  lab(122, 56, "thioredoxin", s8, col_txt) +
  arr(122, 54, 122, 52, col_nad, 0.6) +
  lab(122, 50, "glycine reductase (GrdABC)", s8, col_txt) +
  arr(122, 48, 122, 46, col_nad, 0.6) +
  lab(122, 44, "acetyl-phosphate", s8, col_txt) +
  arr(122, 42, 122, 40, col_nad, 0.6) +
  lab(122, 37.5, "ATP (AckA)", s8, col_txt, fontface = "bold") +

  coord_fixed(xlim = c(5, 165), ylim = c(30, 120), expand = FALSE)

out_dir <- Sys.getenv("FIG_OUT", "figures/out"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "FigureS7.png"), p, device = agg_png,
       width = 160, height = 90, units = "mm", dpi = 600, bg = "white")
