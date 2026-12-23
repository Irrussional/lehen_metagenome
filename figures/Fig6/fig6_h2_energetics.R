source("figures/shared/figure_style.R")
lehen_figure_init()
library(ggplot2); library(patchwork)

grid_src <- Sys.getenv("PHASE_GRID", "17_thermodynamic_calculations/phase_grid.tsv")
R <- 8.314e-3; TK <- 313.15; F <- 96.485
ION    <- F * 0.110
ION_HI <- F * 0.130
NADS   <- 2.303 * R * TK / (2 * F) * 1000

d <- read.delim(grid_src, check.names = FALSE)
d <- d[d$temp == "39.9 C", ]
d <- d[d$process %in% c("NAD+, -320 mV", "Ferredoxin, -500 mV"), ]
nad <- d[d$process == "NAD+, -320 mV", ]
fd  <- d[d$process == "Ferredoxin, -500 mV", ]
fd  <- fd[match(paste(nad$pH, nad$log10_pH2), paste(fd$pH, fd$log10_pH2)), ]
stopifnot(!anyNA(fd$dG_per_H2))
bif <- nad; bif$process <- "bif"; bif$dG_per_H2 <- (nad$dG_per_H2 + fd$dG_per_H2) / 2
ion <- fd;  ion$process <- "ion"; ion$dG_per_H2 <- fd$dG_per_H2 - ION
d <- rbind(nad, bif, ion)
lab <- c("NAD+, -320 mV" = "'3d, NAD(P)'^'+'",
         "bif"           = "'3d, bifurcating'",
         "ion"           = "'4d, Fd + 1 ion'")
d <- d[d$process %in% names(lab), ]
d$process <- factor(lab[d$process], levels = lab)
d$fill <- pmax(pmin(d$dG_per_H2, 40), -40)
seg <- data.frame(pH = 7.5, lo = -0.187, hi = 0.093)
box <- data.frame(xmin = 7.0, xmax = 7.2, ymin = 0.601, ymax = 0.746)

pA <- ggplot(d, aes(pH, log10_pH2)) +
  geom_raster(aes(fill = fill)) +
  geom_contour(aes(z = dG_per_H2), breaks = seq(-40, 40, 10),
               colour = "grey35", linewidth = 0.15, linetype = "22") +
  geom_contour(aes(z = dG_per_H2), breaks = 0, colour = "grey10", linewidth = 0.5) +
  geom_segment(data = seg, inherit.aes = FALSE,
               aes(x = pH, xend = pH, y = lo, yend = hi), colour = "grey5", linewidth = 0.8) +
  geom_rect(data = box, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = "grey5", linewidth = 0.6) +
  geom_text(data = seg, inherit.aes = FALSE, aes(x = pH + 0.06, y = (lo + hi) / 2, label = "T1"),
             hjust = 0, vjust = 0.5, size = 2.8, family = "inter", colour = "grey5") +
  geom_text(data = box, inherit.aes = FALSE, aes(x = xmax + 0.06, y = (ymin + ymax) / 2, label = "T2"),
             hjust = 0, vjust = 0.5, size = 2.8, family = "inter", colour = "grey5") +
  facet_wrap(~process, nrow = 1, labeller = label_parsed) +
  scale_fill_gradient2(low = "#9c4a3c", mid = "#f2efe6", high = "#2d5d7c", midpoint = 0,
                       name = expression(Delta * G ~ "(kJ per mol" ~ H[2] * ")"),
                       limits = c(-40, 40), breaks = c(-40, -20, 0, 20, 40),
                       labels = c("-40", "-20", "0", "+20", "+40")) +
  scale_x_continuous(breaks = c(6, 7, 8), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(-4, -2, 0), expand = c(0, 0)) +
  labs(x = "cytoplasmic pH", y = expression(log[10] ~ "(" * H[2] ~ "partial pressure / bar)")) +
  theme(legend.position = "right", legend.key.width = unit(0.30, "cm"),
        legend.key.height = unit(0.62, "cm"), strip.text = element_text(size = 8.5),
        panel.spacing = unit(0.2, "lines"),
        axis.title.y = element_text(margin = margin(r = 3.994)))

E_H2 <- function(p, ph) -2.303 * R * TK * ph / F * 1000 - R * TK * log(p) / (2 * F) * 1000
routes <- list(
  "group 3d, NAD(P)+"               = list(function(ph) -320 - NADS * (ph - 7)),
  "group 4d, ferredoxin -420 mV"    = list(function(ph) rep(-420, length(ph))),
  "group 4d, ferredoxin -500 mV"    = list(function(ph) rep(-500, length(ph))),
  "group 4d, -500 mV, one ion at 110 to 130 mV" =
    list(function(ph) rep(-500 + 1000 * ION / (2 * F), length(ph)),
         function(ph) rep(-500 + 1000 * ION_HI / (2 * F), length(ph))))
p_seq <- 10^seq(-5, 2.4, length.out = 700)
g <- do.call(rbind, lapply(names(routes), function(nm) {
  vals <- do.call(cbind, unlist(lapply(routes[[nm]], function(f)
    lapply(c(7.0, 7.5), function(ph) -2 * F * (f(ph) - E_H2(p_seq, ph)) / 1000)), recursive = FALSE))
  data.frame(route = nm, p = p_seq, lo = apply(vals, 1, min), hi = apply(vals, 1, max))
}))
g$mid <- (g$lo + g$hi) / 2
g$route <- factor(g$route, levels = names(routes))
thr <- do.call(rbind, lapply(names(routes), function(nm) {
  cross <- unlist(lapply(routes[[nm]], function(f) sapply(c(7.0, 7.5), function(ph)
    exp((f(ph) + 2.303 * R * TK * ph / F * 1000) / (-R * TK / (2 * F) * 1000)))))
  data.frame(route = nm, lo = min(cross), hi = max(cross))
}))
thr$route <- factor(thr$route, levels = names(routes))
pal <- setNames(c("#B5654A", "#6E8CA8", "#2A4A5E", "#5C8A6B"), names(routes))

fig <- pA
lehen_save(fig, "Figure6", width = 160 / LEHEN_MM, height = 80 / LEHEN_MM)

cat("H2 at which each route turns exergonic, cytoplasmic pH 7.0 to 7.5\n")
for (i in seq_len(nrow(thr)))
  cat(sprintf("  %-32s %10.4g to %-10.4g bar\n", as.character(thr$route[i]), thr$lo[i], thr$hi[i]))
