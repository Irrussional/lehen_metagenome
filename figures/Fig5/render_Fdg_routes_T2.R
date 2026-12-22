ROOT <- Sys.getenv("LEHEN_ROOT", ".")
source("figures/shared/figure_style.R"); lehen_figure_init()
lehen_ensure_pkgs("patchwork"); suppressPackageStartupMessages(library(patchwork))

JSON    <- file.path("17_thermodynamic_calculations", "routes_insitu_series_output.json")
FIG_W <- 6.3
FIG_H <- 110 / 25.4
BAR_LOW  <- -0.445
BAR_HIGH <-  0.08
NAME_AT  <-  0.15

PALETTE <- "figures/shared/guild_palette.tsv"
gp <- read.delim(PALETTE, colClasses = "character")
guild_hex <- function(guild, field) paste0("#", gp[[field]][gp$guild == guild])

ROUTES <- data.frame(
  key   = c("Eq.1 methanol disproportionation", "Eq.2 H2-dependent methyl reduction",
            "Eq.3 mixotrophic acetogenesis", "Eq.4 methanol disproportionation to acetate"),
  name  = c("Eq. 1, methylotrophic methanogenesis",
            "Eq. 2, hydrogen-dependent methylotrophic methanogenesis",
            "Eq. 3, mixotrophic acetogenesis",
            "Eq. 4, methanol disproportionation to acetate"),
  guild = c("Versatile methanogen", "Versatile methanogen", "Homoacetogen", "Homoacetogen"),
  shade = c("hex", "hex_dark", "hex_dark", "hex"),
  stringsAsFactors = FALSE
)
fill_of <- function(d) mapply(guild_hex, d$guild, d$shade)

t2 <- jsonlite::fromJSON(gsub("NaN", "null", paste(readLines(JSON, warn = FALSE), collapse = "\n"), fixed = TRUE))$T2

take <- function(d, field) {
  d$lo <- sapply(d$key, function(k) t2[[k]][[field]][1])
  d$hi <- sapply(d$key, function(k) t2[[k]][[field]][2])
  d$near <- pmax(d$lo, d$hi); d$far <- pmin(d$lo, d$hi)
  d
}
label_of <- function(d, digits) ifelse(
  sprintf(paste0("%.", digits, "f"), d$lo) == sprintf(paste0("%.", digits, "f"), d$hi),
  sprintf(paste0("%.", digits, "f"), d$lo),
  sprintf(paste0("%.", digits, "f to %.", digits, "f"), d$lo, d$hi)
)

panel <- function(d, xlim, breaks, name_x, value_gap, xlab, digits, on_axis = FALSE) {
  d$y <- rev(seq_len(nrow(d)))
  d$value_label <- label_of(d, digits)
  bar_lo <- if (on_axis) -0.40 else BAR_LOW
  bar_hi <- if (on_axis)  0.40 else BAR_HIGH
  p <- ggplot(d) +
    geom_rect(aes(xmin = 0, xmax = near, ymin = y + bar_lo, ymax = y + bar_hi, fill = base), colour = NA) +
    geom_rect(aes(xmin = near, xmax = far, ymin = y + bar_lo, ymax = y + bar_hi, fill = tip), colour = NA) +
    geom_text(aes(x = far - value_gap, y = y + (bar_lo + bar_hi) / 2, label = value_label), hjust = 0,
              size = 3.5, family = "inter", colour = "black") +
    scale_fill_identity() +
    scale_x_reverse(limits = c(0, xlim), breaks = breaks,
                    labels = function(v) sprintf("%d", as.integer(v)), expand = c(0, 0)) +
    labs(x = xlab, y = NULL) +
    theme(
      axis.title.x = element_text(size = 12, margin = margin(t = 5)),
      axis.text.x  = element_text(size = 11, colour = "black"),
      plot.margin  = margin(6, 8, 4, 8)
    )
  if (on_axis) {
    p + scale_y_continuous(limits = c(0.45, nrow(d) + 0.55), breaks = d$y, labels = parse(text = d$tick),
                           expand = c(0, 0)) +
      theme(axis.text.y = element_text(size = 11, colour = "black", hjust = 1),
            axis.ticks.y = element_line(linewidth = 0.351))
  } else {
    p + geom_text(aes(x = name_x, y = y + NAME_AT, label = name), hjust = 0, vjust = 0,
                  size = 3.7, family = "inter", colour = "black") +
      scale_y_continuous(limits = c(0.5, nrow(d) + 0.55), expand = c(0, 0)) +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
}

A <- take(ROUTES, "per_MeOH")
A$tick <- c("'Eq. 1'", "'Eq. 2'", "'Eq. 3'", "'Eq. 4'")
A$base <- fill_of(A); A$tip <- mapply(guild_hex, A$guild, "hex_light")
pA <- panel(A, -285, seq(0, -250, by = -50), -1.5, 2.5,
            "ΔG at T2 (kJ per mol methanol)", 1, on_axis = TRUE)

TICKS <- c("'Eq. 1'", "'Eq. 2'", "'Eq. 3'", "'Eq. 4'")
B <- take(ROUTES, "per_e")
B$tick <- TICKS
B$base <- fill_of(B); B$tip <- mapply(guild_hex, B$guild, "hex_light")
pB <- panel(B, -16, seq(0, -15, by = -3), -0.1, 0.2,
            "ΔG at T2 (kJ per mol of electrons supplied)", 2, on_axis = TRUE)

p <- (pA / pB) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.margin = margin(2, 2, 2, 2))) &
  theme(plot.tag = element_text(size = 13, family = "inter", face = "plain"))

paths <- lehen_save(p, "Figure5", width = FIG_W, height = FIG_H, dir = FIG_OUT)
print(A[, c("name", "lo", "hi")], row.names = FALSE)
print(B[, c("name", "lo", "hi")], row.names = FALSE)
cat("\nper mol H2 (legend): Eq. 2", sprintf("%.1f", t2[["Eq.2 H2-dependent methyl reduction"]]$per_H2),
    "| Eq. 3", sprintf("%.1f", t2[["Eq.3 mixotrophic acetogenesis"]]$per_H2), "\n")
print(paths)
