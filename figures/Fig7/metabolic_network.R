root   <- Sys.getenv("LEHEN_ROOT", ".")
lcfile <- file.path(root, "1_AZA_new/3_Liquid_Chromatography_Graph_Pad/data.xlsx")

source("figures/shared/figure_style.R")
lehen_figure_init()
suppressMessages({library(ggplot2); library(dplyr); library(readxl); library(ggtext)})

MODE <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(MODE)) MODE <- "broken"
stopifnot(MODE %in% c("broken", "complete"))
FIG_W <- 6.3; FIG_H <- 5.0
TXT   <- 3.0
TXT_NODE <- 8 / 2.845276
TXT_GAS <- 3.4
LS    <- 3.8

gp  <- read.delim("figures/shared/guild_palette.tsv",
                  stringsAsFactors = FALSE)
hx  <- function(g) paste0("#", gp$hex[gp$guild == g])
guild_col <- c("Hydrogenotrophic methanogen" = hx("Hydrogenotrophic methanogen"),
               "Methylotrophic methanogen" = hx("Methylotrophic methanogen"),
               "Versatile methanogen" = hx("Versatile methanogen"),
               "Homoacetogen"         = hx("Homoacetogen"),
               "Fermenter"            = hx("Fermenter"),
               "not measured"         = "grey45")

date_map <- c("Jan-20"="2020-01-15","Jul-20"="2020-07-15","Apr-21"="2021-04-15",
              "Jun-21"="2021-06-15","Sept-21"="2021-09-15","Mar-22"="2022-03-15",
              "Oct-22"="2022-10-15","Oct-23"="2023-10-15","Mar-24"="2024-03-15")
lc <- read_excel(lcfile)
names(lc)[1] <- "date_label"
lc <- lc %>% filter(date_label %in% names(date_map)) %>%
  mutate(date = as.Date(date_map[date_label]),
         yr   = as.numeric(format(date, "%Y")) + (as.numeric(format(date, "%j")) - 1) / 365)
peak <- function(a) { d <- lc[!is.na(lc[[a]]), ]; d[which.max(d[[a]]), c("date_label", "yr", a)] }
mk <- function(a, lab, ox) { p <- peak(a)
  tibble(id = a, x = p$yr, y = ox, label = lab, hw = BOX_W, hh = BOX_H,
         peak_date = p$date_label, peak_gL = p[[a]]) }

BOX_W <- 7.5; BOX_H <- 3.5
LEG_Y <- 0.963
# geom_curve() has no linejoin argument: its grob is set to mitred corners for a sharp arrowhead
GeomCurveMitre <- ggproto("GeomCurveMitre", GeomCurve,
  parameters = function(self, extra = FALSE) GeomCurve$parameters(extra),
  draw_panel = function(self, ...) { g <- ggproto_parent(GeomCurve, self)$draw_panel(...); g$gp$linejoin <- "mitre"; g })
geom_curve_mitre <- function(...) { l <- geom_curve(...); l$geom <- GeomCurveMitre; l }
draw_key_darrow <- function(data, params, size) {
  col <- alpha(data$colour, data$alpha %||% NA); lwd <- data$linewidth * .pt
  grid::grobTree(
    grid::segmentsGrob(0.05, 0.5, 0.70, 0.5, gp = grid::gpar(col = col, lwd = lwd, lty = data$linetype %||% 1,
                                                              lineend = "butt")),
    grid::segmentsGrob(0.62, 0.5, 0.95, 0.5, gp = grid::gpar(col = col, fill = col, lwd = lwd, lty = 1,
                                                              linejoin = "mitre"),
                       arrow = grid::arrow(length = unit(0.16, "cm"), type = "closed")))
}
BR_T_WLP <- 0.33; CHW <- 1.68
H2X <- 2020.911; H2Y <- 1.25; H2_WLP <- 2021.50; H2_MTB <- 2021.03; H2_MR <- 2020.911; H2_HM_Y <- H2Y
XR <- c(2019.3, 2025.3); YR <- c(-5.3, 5.3)
nodes <- bind_rows(
  mk("methanol", "Methanol", -2), mk("acetate", "Acetate", 0),
  mk("ethanol", "Ethanol", -2),   mk("butyrate", "Butyrate", -1),
  tibble(id = "co2h2", x = 2019.72, y = 4,  label = "", hw = BOX_W, hh = BOX_H),
  tibble(id = "ch4",   x = 2024.85, y = -4, label = "", hw = BOX_W, hh = 5),
  tibble(id = "hcho",  x = 2020.01, y = 0,  label = "Formaldehyde", hw = 10.9, hh = BOX_H),
  tibble(id = "biomass", x = 2021.45, y = 0, label = "Biomass", hw = BOX_W, hh = BOX_H))
cat("Node dates (LC maxima):\n")
print(as.data.frame(filter(nodes, !is.na(peak_gL))[, c("id", "peak_date", "x", "y", "peak_gL")]))

edges <- tibble::tribble(
  ~from,      ~to,        ~guild,                 ~lab,                                             ~lty,    ~side, ~t,   ~lift, ~off, ~mx,     ~my,   ~mang,
  "co2h2",    "acetate",  "Homoacetogen",         "hydrogenotrophic<br>Wood-Ljungdahl pathway",     "solid",  1,    0.50, 5.0,   0,    NA,      NA,    NA,
  "methanol", "acetate",  "Homoacetogen",         "bacterial *mtaB*",   "solid",  1,    0.50, 2.4,   2.0,    NA,      NA,    NA,
  "methanol", "ch4",      "Versatile methanogen", "archaeal *mtaBCA*",                              "solid",  1,    ifelse(MODE == "broken", 0.66, 0.62), 2.4,  -4.4,    NA,      NA,    NA,
  "methanol", "ch4",      "Methylotrophic methanogen", "methyl reduction",                           "solid", -1,    ifelse(MODE == "broken", 0.36, 0.62), 2.6,  -7.0,  NA,      NA,    NA,
  "acetate",  "ch4",      "Versatile methanogen", "archaeal *pta-ackA*",                            "solid", -1,    0.60, 2.4,  -2.0,  NA,      NA,    NA,
  "acetate",  "ethanol",  "Homoacetogen",         "AOR<br>*adhE*",                               "solid", -1,    0.45, 2.4,   0,    NA,      NA,    NA,
  "acetate",  "butyrate", "Fermenter",            NA,                                               "solid",  1,    0.50, 2.4,   0,    NA,      NA,    NA,
  "ethanol",  "butyrate", "Fermenter",            "chain<br>elongation",                            "solid", -1,    0.58, 4.6,   0,    NA,      NA,    NA,
  "methanol", "hcho",     "not measured",         NA,                                               "22",     1,    0.50, 2.4,   0,    NA,      NA,    NA,
  "hcho",     "co2h2",    "not measured",         NA,                                               "22",     1,    0.50, 2.4,   0,    NA,      NA,    NA,
  "biomass",  "acetate",  "Fermenter",            NA,                                               "solid",  1,    0.50, 2.4,   0,    NA,      NA,    NA,
  "biomass",  "butyrate", "Fermenter",            "fermentation",                                   "curve",  1,    0.50, 2.4,   0,    0,       0,     0
)

if (MODE == "broken") {
  edges$lift <- 0
  wl <- edges$from == "co2h2"
  edges$lab[wl] <- "hydrogenotrophic<br>Wood-Ljungdahl<br>pathway"; edges$t[wl] <- BR_T_WLP
}

ports <- tibble::tribble(
  ~from,      ~to,        ~guild,                      ~ax,  ~ay,  ~bx,  ~by,
  "co2h2",    "acetate",  "Homoacetogen",               7.5, -1.0, -4.0,  3.5,
  "methanol", "acetate",  "Homoacetogen",               5.0,  3.5, -7.5, -1.5,
  "methanol", "ch4",      "Versatile methanogen",       6.0, -3.5, -7.5,  3.2,
  "methanol", "ch4",      "Methylotrophic methanogen", -6.0, -3.5, -7.5,  0.0,
  "acetate",  "ch4",      "Versatile methanogen",       0.0, -3.5, -5.0,  5.0,
  "acetate",  "ethanol",  "Homoacetogen",              -4.0, -3.5,  4.0,  3.5,
  "acetate",  "butyrate", "Fermenter",                  7.5,  0.0, -5.0,  3.5,
  "ethanol",  "butyrate", "Fermenter",                  7.5, -0.5, -7.5, -0.5,
  "methanol", "hcho",     "not measured",              -5.0,  3.5,  0.0, -3.5,
  "hcho",     "co2h2",    "not measured",               -1.2,  3.5,  5.83, -3.5,
  "biomass",  "acetate",  "Fermenter",                  7.5,  1.0, -7.5,  1.0,
  "biomass",  "butyrate", "Fermenter",                  7.5,  1.0, -4.0,  3.5)
stopifnot(identical(ports$from, edges$from), identical(ports$to, edges$to), identical(ports$guild, edges$guild))
CH4_HM <- -3.2

trim <- function(a, b, p, mm_x, mm_y) {
  xs <- a$x + p$ax * mm_x; ys <- a$y + p$ay * mm_y
  xt <- b$x + p$bx * mm_x; yt <- b$y + p$by * mm_y
  dx <- (xt - xs) / mm_x; dy <- (yt - ys) / mm_y; L <- sqrt(dx^2 + dy^2); ux <- dx / L; uy <- dy / L
  c(x  = xs + ux * 0.6 * mm_x, y  = ys + uy * 0.6 * mm_y,
    xe = xt - ux * 0.9 * mm_x, ye = yt - uy * 0.9 * mm_y, ang = atan2(dy, dx) * 180 / pi)
}

build <- function(panel_in) {
  edges <- edges
  mm_x <- diff(XR) / (panel_in[1] * 25.4); mm_y <- diff(YR) / (panel_in[2] * 25.4)
  geo <- t(sapply(seq_len(nrow(edges)), function(i)
    trim(nodes[nodes$id == edges$from[i], ], nodes[nodes$id == edges$to[i], ], ports[i, ], mm_x, mm_y)))
  ib <- which(edges$from == "biomass" & edges$to == "butyrate")
  ia <- which(edges$from == "biomass" & edges$to == "acetate")
  ab <- which(edges$from == "acetate" & edges$to == "butyrate")
  geo[ib, "x"]  <- geo[ia, "x"]
  geo[ib, "y"]  <- geo[ia, "y"]
  geo[ib, "xe"] <- geo[ab, "xe"] + 5 * mm_x
  geo[ib, "ye"] <- geo[ab, "ye"]
  cx <- (geo[ib, "x"] + geo[ib, "xe"]) / 2; cy <- (geo[ib, "y"] + geo[ib, "ye"]) / 2
  dxm <- (geo[ib, "xe"] - geo[ib, "x"]) / mm_x; dym <- (geo[ib, "ye"] - geo[ib, "y"]) / mm_y; Lm <- sqrt(dxm^2 + dym^2)
  nxm <- -dym / Lm; nym <- dxm / Lm
  ferm <- tibble(x = cx + nxm * (Lm / 2) * mm_x - 3.4 * mm_x, y = cy + nym * (Lm / 2) * mm_y - 1.9 * mm_y)
  edges$lab[ib] <- NA
  ed <- bind_cols(edges, as_tibble(geo)) %>%
    mutate(ang = ifelse(ang > 90, ang - 180, ifelse(ang < -90, ang + 180, ang)),
           lx = ifelse(is.na(mx), x + t * (xe - x) - side * lift * sin(ang * pi / 180) * mm_x, mx),
           ly = ifelse(is.na(my), y + t * (ye - y) + side * lift * cos(ang * pi / 180) * mm_y, my),
           ang = ifelse(is.na(mang), ang, mang),
           guild = factor(guild, levels = names(guild_col)))
  ll <- ed %>% filter(!is.na(lab)) %>% rowwise() %>%
    reframe(guild, ang, lx, ly, txt = strsplit(lab, "<br>", fixed = TRUE)[[1]]) %>%
    group_by(lx, ly) %>% mutate(k = n(), j = row_number()) %>% ungroup() %>%
    mutate(d  = ((k + 1) / 2 - j) * LS,
           tx = lx - d * sin(ang * pi / 180) * mm_x,
           ty = ly + d * cos(ang * pi / 180) * mm_y,
           rich = grepl("*", txt, fixed = TRUE) | grepl("<sub>", txt, fixed = TRUE))
  gas_dy <- 3.6 * mm_y
  co2 <- nodes[nodes$id == "co2h2", ]; ch4 <- nodes[nodes$id == "ch4", ]; hc <- nodes[nodes$id == "hcho", ]
  xl <- co2$x - 5.5 * mm_x; y0 <- co2$y - co2$hh * mm_y; yb <- ch4$y + CH4_HM * mm_y
  hm <- tibble(x = c(xl, xl, ch4$x - (ch4$hw + 0.9) * mm_x),
               y = c(y0, yb, yb),
               guild = factor("Hydrogenotrophic methanogen", levels = names(guild_col)))
  hm_lab <- tibble(x = (xl + ch4$x) / 2 - 0.3, y = yb + 2.6 * mm_y,
                   guild = factor("Hydrogenotrophic methanogen", levels = names(guild_col)))
  rbox <- function(n, rc = 1.4) {
    cr <- function(sx, sy, from) { th <- seq(from, from + pi / 2, length.out = 12)
      cbind(sx * (n$hw - rc) + rc * cos(th), sy * (n$hh - rc) + rc * sin(th)) }
    m <- rbind(cr(1, 1, 0), cr(-1, 1, pi / 2), cr(-1, -1, pi), cr(1, -1, 3 * pi / 2))
    tibble(id = n$id, x = n$x + m[, 1] * mm_x, y = n$y + m[, 2] * mm_y) }
  unm  <- bind_rows(rbox(co2), rbox(ch4), rbox(hc))
  meas <- bind_rows(lapply(c("methanol", "ethanol", "acetate", "butyrate", "biomass"),
                           function(k) rbox(nodes[nodes$id == k, ])))
  onroute <- function(i, t) c(ed$x[i] + t * (ed$xe[i] - ed$x[i]), ed$y[i] + t * (ed$ye[i] - ed$y[i]))
  at_x <- function(i, X) onroute(i, (X - ed$x[i]) / (ed$xe[i] - ed$x[i]))
  iw  <- which(ed$from == "co2h2" & ed$to == "acetate")
  ib2 <- which(ed$from == "methanol" & ed$to == "acetate")
  ir  <- which(ed$from == "methanol" & ed$to == "ch4" & ed$guild == "Methylotrophic methanogen")
  h2 <- tibble(id = "h2", x = H2X, y = H2Y, hw = 4.5, hh = 3.2)
  tg <- bind_rows(
    tibble(px = at_x(iw, H2_WLP)[1],  py = at_x(iw, H2_WLP)[2],  guild = "Homoacetogen"),
    tibble(px = at_x(ib2, H2_MTB)[1], py = at_x(ib2, H2_MTB)[2], guild = "Homoacetogen"),
    tibble(px = at_x(ir, H2_MR)[1],   py = at_x(ir, H2_MR)[2],   guild = "Methylotrophic methanogen"),
    tibble(px = xl, py = H2_HM_Y, guild = "Hydrogenotrophic methanogen")) %>%
    mutate(sx = h2$x + c(4.5, 2.9, 0, -4.5) * mm_x, sy = h2$y + c(1, -3.2, -3.2, 0) * mm_y) %>%
    mutate(guild = factor(guild, levels = names(guild_col)))
  h2arr <- tg %>% mutate(dx = (px - sx) / mm_x, dy = (py - sy) / mm_y, L = sqrt(dx^2 + dy^2),
                         x0 = sx + dx / L * 0.5 * mm_x, y0 = sy + dy / L * 0.5 * mm_y,
                         x1 = px - dx / L * 0.5 * mm_x, y1 = py - dy / L * 0.5 * mm_y)
  h2ring <- rbox(h2)
  bl <- ed %>% filter(!is.na(lab)) %>%
    mutate(bx = x + t * (xe - x), by = y + t * (ye - y))
  box <- bl %>% rowwise() %>%
    reframe(lab, bx, by, ang, w = max(nchar(gsub("*", "", strsplit(lab, "<br>", fixed = TRUE)[[1]], fixed = TRUE))) *
              CHW + 3.4, h = length(strsplit(lab, "<br>", fixed = TRUE)[[1]]) * LS - 0.2) %>%
    rowwise() %>%
    reframe(lab, cx = c(-1, 1, 1, -1) * w / 2, cy = c(-1, -1, 1, 1) * h / 2, bx, by, ang) %>%
    mutate(x = bx + (cx * cos(ang * pi / 180) - cy * sin(ang * pi / 180)) * mm_x,
           y = by + (cx * sin(ang * pi / 180) + cy * cos(ang * pi / 180)) * mm_y)
  if (MODE == "broken") {
    hm_lab$y <- yb
  } else {
    box <- box[0, ]
    ferm$y <- ferm$y + 1.9 * mm_y + 2.6 * mm_y
  }

  hd <- filter(ed, lty == "22") %>% mutate(dx = (xe - x) / mm_x, dy = (ye - y) / mm_y, L = sqrt(dx^2 + dy^2))
  nh <- nrow(hm)
  heads <- bind_rows(
    tibble(x = hd$xe - hd$dx / hd$L * 1.8 * mm_x, y = hd$ye - hd$dy / hd$L * 1.8 * mm_y, xe = hd$xe, ye = hd$ye,
           guild = hd$guild),
    tibble(x = hm$x[nh] - 1.8 * mm_x, y = hm$y[nh], xe = hm$x[nh], ye = hm$y[nh], guild = hm$guild[nh]))
  ggplot() +
    geom_hline(yintercept = c(-4, -2, -1, 0, 4), colour = "grey85", linewidth = 0.6,
               linetype = "22") +
    geom_curve_mitre(data = filter(ed, lty == "curve"), aes(x = x, y = y, xend = xe, yend = ye, colour = guild),
               curvature = -1.0, linewidth = 0.7, arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               show.legend = FALSE) +
    geom_segment(data = filter(ed, lty == "solid"), aes(x = x, y = y, xend = xe, yend = ye, colour = guild,
                                linetype = lty), linewidth = 0.7, key_glyph = draw_key_darrow, show.legend = TRUE,
                 linejoin = "mitre",
                 arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
    geom_segment(data = filter(ed, lty == "22"), aes(x = x, y = y, xend = xe, yend = ye, colour = guild),
                 linetype = "22", linewidth = 0.7, show.legend = FALSE) +
    geom_segment(data = heads, aes(x = x, y = y, xend = xe, yend = ye, colour = guild), linewidth = 0.7,
                 linejoin = "mitre", arrow = arrow(length = unit(0.16, "cm"), type = "closed"), show.legend = FALSE) +
    geom_polygon(data = box, aes(x = x, y = y, group = lab), fill = "white", colour = NA) +
    geom_text(data = filter(ll, !rich), aes(x = tx, y = ty, label = txt, colour = guild, angle = ang),
              size = TXT, family = "inter", show.legend = FALSE) +
    geom_richtext(data = filter(ll, rich), aes(x = tx, y = ty, label = txt, colour = guild, angle = ang),
                  size = TXT, family = "inter", fill = NA, label.colour = NA,
                  label.padding = unit(0, "pt"), show.legend = FALSE) +
    geom_path(data = hm, aes(x = x, y = y, colour = guild), linewidth = 0.7, linetype = "22",
              linejoin = "round", show.legend = FALSE) +
    geom_label(data = hm_lab, aes(x = x, y = y, colour = guild), label = "hydrogenotrophic methanogenesis",
               size = TXT, family = "inter", fill = if (MODE == "broken") "white" else NA, label.size = 0,
               label.padding = unit(if (MODE == "broken") 4 else 0, "pt"), show.legend = FALSE) +
    geom_polygon(data = meas, aes(x = x, y = y, group = id), fill = "grey94", colour = "grey30",
                 linewidth = 0.4) +
    geom_polygon(data = unm, aes(x = x, y = y, group = id), fill = "grey95", colour = "grey45",
                 linewidth = 0.45, linetype = "22") +
    geom_label(data = ferm, aes(x = x, y = y), label = "fermentation", colour = guild_col[["Fermenter"]],
               fill = if (MODE == "broken") "white" else NA, label.size = 0,
               label.padding = unit(if (MODE == "broken") 2.4 else 0, "pt"), size = TXT, family = "inter") +
    geom_segment(data = h2arr, aes(x = x0, y = y0, xend = x1, yend = y1, colour = guild), linewidth = 0.55,
                 linejoin = "mitre",
                 arrow = arrow(length = unit(0.13, "cm"), type = "closed"), show.legend = FALSE) +
    geom_polygon(data = h2ring, aes(x = x, y = y, group = id), fill = "grey95", colour = "grey45",
                 linewidth = 0.4, linetype = "22") +
    geom_text(data = h2, aes(x = x, y = y), label = "H[2]", parse = TRUE, size = 2.9, family = "inter") +
    lehen_keep_size(geom_text(data = filter(nodes, nzchar(label)), aes(x = x, y = y, label = label),
                              size = TXT_NODE, family = "inter")) +
    annotate("text", x = co2$x, y = co2$y, label = "CO[2]", parse = TRUE, size = TXT_GAS, family = "inter") +
    annotate("text", x = ch4$x, y = ch4$y, label = "CH[4]", parse = TRUE,
             size = TXT_GAS, family = "inter") +
    scale_colour_manual(values = guild_col, breaks = names(guild_col)[1:5], name = NULL) +
    scale_linetype_identity() +
    scale_x_continuous(limits = XR, breaks = 2020:2024, expand = c(0, 0)) +
    scale_y_continuous(limits = YR, breaks = c(-4, -2, -1, 0, 4), expand = c(0, 0)) +
    labs(x = NULL, y = "Mean carbon oxidation state") +
    guides(colour = guide_legend(override.aes = list(linewidth = 0.9, linetype = c("22", "solid", "solid", "solid", "solid")))) +
    theme(axis.title = element_text(size = 12), axis.text = element_text(size = 11),
          legend.position = "inside", legend.position.inside = c(0.985, LEG_Y),
          legend.justification = c(1, 1), legend.text = element_text(size = 10),
          legend.key.width = unit(0.7, "cm"), legend.key.height = unit(0.42, "cm"),
          plot.margin = margin(4, 6, 4, 4))
}

panel_size <- function(p, W, H) {
  grDevices::png(tempfile(fileext = ".png"), width = W, height = H, units = "in", res = 300)
  showtext::showtext_begin()
  on.exit({ showtext::showtext_end(); grDevices::dev.off() })
  g  <- ggplotGrob(p)
  pn <- g$layout[grepl("^panel", g$layout$name), ]
  wo <- setdiff(seq_along(g$widths),  pn$l); ho <- setdiff(seq_along(g$heights), pn$t)
  c(W - sum(sapply(wo, function(i) grid::convertWidth(g$widths[i],  "in", valueOnly = TRUE))),
    H - sum(sapply(ho, function(i) grid::convertHeight(g$heights[i], "in", valueOnly = TRUE))))
}
showtext::showtext_opts(dpi = 300)
pin <- c(FIG_W - 0.6, FIG_H - 0.4)
for (k in 1:2) pin <- panel_size(build(pin), FIG_W, FIG_H)
cat(sprintf("Panel: %.2f x %.2f in\n", pin[1], pin[2]))
p <- build(pin)

paths <- lehen_save(p, if (MODE == "broken") "Figure7" else "Figure7_complete", width = FIG_W, height = FIG_H)
cat("Wrote:\n"); for (pth in paths) cat("  ", pth, "\n")


