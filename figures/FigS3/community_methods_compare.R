source("figures/shared/community_style.R")

out_dir <- FIG_OUT
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

pal <- read_palette()
d   <- all_data()
st  <- style_table(d, pal, hatch=TRUE)

methods   <- c("MAG", "Sylph-GTDB", "Sylph-GlobDB"); K <- length(methods)
METHOD_AX <- c(MAG="MAG", `Sylph-GTDB`="GTDB", `Sylph-GlobDB`="GlobDB")
W_BAR <- 0.9; GAP <- 0.8
xpos  <- expand_grid(timepoint=TP_LEVELS, method=methods) %>%
  mutate(x=(match(timepoint, TP_LEVELS) - 1)*(K + GAP) + match(method, methods))
r     <- stack_rects(d, st, xpos, W_BAR)
r     <- bind_rows(r, unaccounted_rects(r, xpos, W_BAR, pal$hex[pal$guild == "Unaccounted"]))
ctr   <- xpos %>% group_by(timepoint) %>% summarise(x=mean(x), .groups="drop") %>%
  arrange(match(timepoint, TP_LEVELS)) %>% mutate(label=TP_LAB[timepoint])

in_m  <- function(m) unique(d$taxon[d$method == m])
mem   <- tibble(taxon=st$taxon) %>%
  mutate(M=taxon %in% in_m("MAG"), G=taxon %in% in_m("Sylph-GTDB"), D=taxon %in% in_m("Sylph-GlobDB"),
         grp=case_when(M & G & D ~ "Shared by all three methods", M & G ~ "MAG and GTDB only",
                       M & D ~ "MAG and GlobDB only", G & D ~ "GTDB and GlobDB only",
                       M ~ "MAG only", G ~ "GTDB only", TRUE ~ "GlobDB only"))
shown <- st$taxon[st$mx > 0.001 | st$taxon %in% in_m("MAG")]
grp_order <- c("Shared by all three methods", "MAG and GTDB only", "MAG and GlobDB only",
               "GTDB and GlobDB only", "MAG only", "GTDB only", "GlobDB only")
sections <- lapply(grp_order, function(g){
  tx <- mem$taxon[mem$grp == g & mem$taxon %in% shown]
  list(title=sprintf("%s (n = %d)", g, length(tx)), taxa=tx)
})
sections <- Filter(function(s) length(s$taxa) > 0, sections)
band <- list(label="Not recruited (MAG) or\nnot assigned (GTDB, GlobDB)",
             colour=pal$hex[pal$guild == "Unaccounted"])

FIG_W_S1 <- 10.5
KW <- 7.0
render_figure_side(
  make_bar = function(PW, PH) bar_panel(r, PW, PH, xlim=c(0.5, max(xpos$x) + 0.5), breaks=xpos$x,
                                        labels=unname(METHOD_AX[xpos$method]), groups=ctr,
                                        hatch=TRUE, rot=TRUE),
  make_key = function(KW, Hmin) key_panel(sections, st, unique(st$guild), pal, band, W=KW, ncol=3,
                                          hatch=TRUE, Hmin=Hmin),
  file=file.path(out_dir, "FigureS3.png"), KW=KW, PH0=4, width=FIG_W_S1)
cat(sprintf("%d taxa plotted, %d in the key (%d not keyed, each below 0.1 %% in every bar)\n",
            nrow(st), length(shown), nrow(st) - length(shown)))
