source("figures/shared/community_style.R")

HATCH <- TRUE
BAR_W <- 0.55
XLIM  <- c(0.5, 4.5)
PH    <- 2.4

out_dir <- FIG_OUT
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

pal <- read_palette()
d   <- all_data()
st  <- style_table(d, pal, hatch=HATCH)
mag <- filter(d, method == "MAG")
stopifnot(n_distinct(mag$taxon) == 49)

xpos <- tibble(method="MAG", timepoint=TP_LEVELS, x=seq_along(TP_LEVELS))
r    <- stack_rects(mag, st, xpos, BAR_W)
r    <- bind_rows(r, unaccounted_rects(r, xpos, BAR_W, pal$hex[pal$guild == "Unaccounted"]))

shown <- st$taxon[st$taxon %in% mag$taxon]
band  <- list(label="Not recruited by the cohort", colour=pal$hex[pal$guild == "Unaccounted"])

f <- file.path(out_dir, "FigureS2.png")
render_figure(
  make = function(PW) list(
    bar = bar_panel(r, PW, PH, xlim=XLIM, breaks=seq_along(TP_LEVELS), labels=TP_LAB[TP_LEVELS], hatch=HATCH) +
      theme(axis.text.x=element_text(size=PT[["method"]], lineheight=0.95, colour="black", margin=margin(t=3))),
    legend = key_panel(list(list(title=NULL, taxa=shown)), st, unique(mag$guild), pal, band,
                       W=FIG_W, ncol=2, hatch=HATCH, allow_wrap=FALSE, even=TRUE)),
  file=f, PH=PH)
cat(sprintf("%d taxa plotted, %d in the key
", n_distinct(mag$taxon), length(shown)))

