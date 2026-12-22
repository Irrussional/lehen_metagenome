LEHEN_PT <- 9
LEHEN_GEOM_TEXT <- LEHEN_PT / 2.845276
LEHEN_SIZES <- list(title = LEHEN_PT, axis = LEHEN_PT, tick = LEHEN_PT, legend = LEHEN_PT)
LEHEN_MM <- 25.4   # mm per inch: dimensions are specified in mm, converted at the save call

# A text layer marked with lehen_keep_size() keeps its own size in lehen_9pt().
lehen_keep_size <- function(layer) { layer$lehen_keep_size <- TRUE; layer }

# Every text element of a ggplot (theme elements and text/label layers) set to
# LEHEN_PT; blank elements stay blank, markdown elements keep their class.
# Recurses into patchwork composites. Applied by lehen_save(); a script that
# saves with ggsave() or draws with grid calls it, or sets its grid text, itself.
lehen_9pt <- function(p, pt = LEHEN_PT) {
  if (inherits(p, "patchwork") && length(p$patches$plots))
    p$patches$plots <- lapply(p$patches$plots, lehen_9pt, pt = pt)
  if (!inherits(p, "ggplot")) return(p)
  thm <- ggplot2::complete_theme(p$theme, default = ggplot2::theme_get())
  set <- list()
  for (nm in names(thm)) {
    el <- thm[[nm]]
    if (!inherits(el, "element_text") && !inherits(el, "ggplot2::element_text")) next
    el$size <- pt
    set[[nm]] <- el
  }
  if (length(set)) p <- p + do.call(ggplot2::theme, set)
  for (l in p$layers) {
    if (isTRUE(l$lehen_keep_size)) next
    if (any(grepl("Text|Label|Tiplab", class(l$geom)))) l$aes_params$size <- pt / 2.845276
  }
  p
}

LEHEN_SET2 <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
                "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3")
LEHEN_DARK2 <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                 "#66a61e", "#e6ab02", "#a6761d", "#666666")
LEHEN_TABLEAU10 <- c("#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1",
                     "#76b7b2", "#ff9da7", "#9c755f", "#edc948", "#bab0ac")

LEHEN_SEMANTIC <- c(
  pass      = "#3F7E5B", fail = "#B5654A", reference = "#7A7A7A",
  gain      = "#3F7E5B", loss = "#B5654A", neutral   = "#9A9A9A",
  up        = "#3F7E5B", down = "#B5654A"
)

lehen_pal <- function(n, set = c("set2", "dark2", "tableau10")) {
  set <- match.arg(set)
  pool <- switch(set, set2 = LEHEN_SET2, dark2 = LEHEN_DARK2, tableau10 = LEHEN_TABLEAU10)
  if (n > length(pool) && set != "tableau10") pool <- LEHEN_TABLEAU10
  if (n > length(pool)) stop(sprintf("need %d categorical colours; have %d max", n, length(pool)))
  unname(pool[seq_len(n)])
}

lehen_ensure_pkgs <- function(pkgs = c("ggplot2", "ggrepel", "showtext", "sysfonts")) {
  for (pk in pkgs) if (!requireNamespace(pk, quietly = TRUE))
    install.packages(pk, repos = "https://cloud.r-project.org")
}

lehen_load_inter <- function(family = "inter") {
  laf <- Sys.getenv("LOCALAPPDATA")
  win <- file.path(laf, "Microsoft", "Windows", "Fonts")
  reg_c <- c(file.path(win, "Inter-VariableFont_opsz,wght.ttf"),
             file.path(Sys.getenv("WINDIR"), "Fonts", "Inter-VariableFont_opsz,wght.ttf"))
  ital_c <- c(file.path(win, "Inter-Italic-VariableFont_opsz,wght.ttf"),
              file.path(Sys.getenv("WINDIR"), "Fonts", "Inter-Italic-VariableFont_opsz,wght.ttf"))
  reg  <- reg_c[file.exists(reg_c)][1]
  ital <- ital_c[file.exists(ital_c)][1]
  ok <- FALSE
  if (!is.na(reg)) {
    if (is.na(ital)) ital <- reg
    sysfonts::font_add(family, regular = reg, italic = ital)
    ok <- TRUE
  } else {
    message("Inter variable font not found locally; trying Google Fonts.")
    ok <- isTRUE(tryCatch({ sysfonts::font_add_google("Inter", family); TRUE },
                          error = function(e) FALSE))
  }
  showtext::showtext_auto()
  invisible(ok)
}

theme_lehen <- function(base_size = LEHEN_PT, family = "inter") {
  ggplot2::theme_classic(base_size = base_size, base_family = family, base_line_size = 0.351) +
    ggplot2::theme(
      text          = ggplot2::element_text(family = family),
      plot.title    = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption  = ggplot2::element_blank(),
      axis.title    = ggplot2::element_text(size = LEHEN_SIZES$axis),
      axis.text     = ggplot2::element_text(size = LEHEN_SIZES$tick),
      legend.title  = ggplot2::element_text(size = LEHEN_SIZES$legend),
      legend.text   = ggplot2::element_text(size = LEHEN_SIZES$legend),
      axis.line     = ggplot2::element_blank(),
      panel.border  = ggplot2::element_rect(fill = NA, colour = "black", linewidth = 0.351),
      axis.ticks    = ggplot2::element_line(linewidth = 0.351),
      panel.grid    = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      strip.background  = ggplot2::element_blank()
    )
}

lehen_figure_init <- function(family = "inter") {
  lehen_ensure_pkgs()
  suppressPackageStartupMessages(library(ggplot2))
  lehen_load_inter(family)
  ggplot2::theme_set(theme_lehen(family = family))
  invisible(TRUE)
}

lehen_frame <- function(linewidth = 0.351, colour = "black", margin = c(4, 8, 6, 6)) {
  ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = NA, colour = colour, linewidth = linewidth),
    plot.margin     = ggplot2::margin(margin[1], margin[2], margin[3], margin[4])
  )
}

# Output folder of every renderer: figures/out below the repository root, or FIG_OUT.
FIG_OUT <- Sys.getenv("FIG_OUT", "figures/out")

lehen_save <- function(plot, name, width, height, dir = FIG_OUT,
                       dpi = 300, formats = c("png")) {
  stopifnot(height >= 2.92, height <= 5.85)
  stopifnot(width  >= 2.5,  width  <= 8.27)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  paths <- character(0)
  plot <- lehen_9pt(plot)

  if ("png" %in% formats) {
    showtext::showtext_opts(dpi = dpi)
    pp <- file.path(dir, paste0(name, ".png"))
    ggplot2::ggsave(pp, plot, width = width, height = height, units = "in", dpi = dpi)
    paths["png"] <- pp
  }
  showtext::showtext_opts(dpi = 72)
  if ("pdf" %in% formats) {
    pp <- file.path(dir, paste0(name, ".pdf"))
    ggplot2::ggsave(pp, plot, width = width, height = height, units = "in", device = grDevices::cairo_pdf)
    paths["pdf"] <- pp
  }
  if ("svg" %in% formats) {
    pp <- file.path(dir, paste0(name, ".svg"))
    ok <- tryCatch({ ggplot2::ggsave(pp, plot, width = width, height = height, units = "in"); TRUE },
      error = function(e) tryCatch({
        grDevices::svg(pp, width = width, height = height); print(plot); grDevices::dev.off(); TRUE
      }, error = function(e2) FALSE))
    if (ok) paths["svg"] <- pp
  }
  showtext::showtext_opts(dpi = dpi)
  invisible(paths)
}
