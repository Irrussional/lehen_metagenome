suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggplot2); library(dplyr); library(readr)
  library(patchwork); library(showtext); library(sysfonts); library(scales)
})
base    <- Sys.getenv("LEHEN_ROOT", ".")
source("figures/shared/figure_style.R"); lehen_figure_init()
fam     <- "inter"; DPI <- 300; showtext::showtext_opts(dpi=DPI)
bold_f  <- Sys.getenv("INTER_BOLD", file.path(FIG_OUT, "fonts", "Inter-Bold-static.ttf"))
local({
  fdirs <- c(file.path(Sys.getenv("LOCALAPPDATA"), "Microsoft", "Windows", "Fonts"),
             file.path(Sys.getenv("WINDIR"), "Fonts"))
  reg  <- file.path(fdirs, "Inter-VariableFont_opsz,wght.ttf");        reg  <- reg[file.exists(reg)][1]
  ital <- file.path(fdirs, "Inter-Italic-VariableFont_opsz,wght.ttf"); ital <- ital[file.exists(ital)][1]
  if (!is.na(reg) && !is.na(ital) && file.exists(bold_f))
    sysfonts::font_add(fam, regular=reg, italic=ital, bold=bold_f)
  else warning("static bold Inter not registered; bold text falls back to the regular face")
})
trees   <- "07_taxonomic_classification/trees"
remap   <- Sys.getenv("RA_DIR", "12_read_mapping_and_MAG_abundance_estimation/ra_49")
clean_f <- "10_metabolic_guild_assignment/guild_calls_49.tsv"
pal_f   <- "figures/shared/guild_palette.tsv"
out_dir <- FIG_OUT
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

FIG_W  <- 6.3; FIG_H <- 8.0
TREE_W <- 0.95
GAP_TIP <- 0.09
GAP_LAB <- 0.05
MARG_PT <- c(tree_l=2, bar_l=5, bar_r=4)
LAB_MM <- 9/ggplot2::.pt
COL_AST_MM <- 4.0
COL_RHO_MM <- 4.0
STRIP_W <- (COL_AST_MM + COL_RHO_MM)/25.4
STRIP_FILL <- "grey90"
HL_TINT <- 0.18
HL_PAST_MM <- 1
SCALE_SUBS <- 0.5

AERO_DROP <- c("0039A__spades_maxbin2__bin.019",
               "0031A__megahit_concoct__33",
               "0039A__spades_concoct__68",
               "0039A__spades_concoct__1",
               "0039A__spades_concoct__6")
REDUND_DROP <- "0012A__spades_maxbin2__bin.013"

pal <- readr::read_tsv(pal_f, show_col_types=FALSE); pal <- pal[order(pal$order), ]
pal$guild[pal$guild == "SVOB"] <- "Syntrophic butyrate oxidiser"; pal$guild[pal$guild == "Unassigned"] <- "No guild assigned"
guild_order <- pal$guild
guild_col   <- setNames(paste0("#", pal$hex), pal$guild)
guild_col["No guild assigned"] <- paste0("#", pal$hex_dark[pal$guild == "No guild assigned"])
GUILD_LAB <- c()
guild_label <- function(b) ifelse(b %in% names(GUILD_LAB), GUILD_LAB[b], b)

gclean <- read_tsv(clean_f, show_col_types=FALSE)
grouped_tbl  <- gclean %>% select(bin=mag_id, guild)

tax_parts <- function(nm){
  w  <- strsplit(nm, " ", fixed=TRUE)[[1]]; g <- w[1]; ep <- paste(w[-1], collapse=" ")
  g_roman  <- grepl("[0-9]", g) || grepl("aceae$", g)
  ep_roman <- g_roman || grepl("^sp[0-9]", ep)
  if (!nzchar(ep) || g_roman == ep_roman)
    return(data.frame(t1=nm, f1=if (g_roman) "plain" else "italic", t2="", f2="plain"))
  data.frame(t1=g, f1="italic", t2=ep, f2="plain")
}
text_width_in <- function(txt, face, size_mm){
  f <- tempfile(fileext=".png")
  grDevices::png(f, width=FIG_W, height=FIG_H, units="in", res=DPI)
  showtext::showtext_begin()
  w <- mapply(function(t, fc) if (!nzchar(t)) 0 else grid::convertWidth(grid::grobWidth(
         grid::textGrob(t, gp=grid::gpar(fontfamily=fam, fontface=fc, fontsize=size_mm*ggplot2::.pt))),
         "in", valueOnly=TRUE), txt, face)
  showtext::showtext_end(); grDevices::dev.off(); unlink(f)
  unname(w)
}

SYN_4D <- local({ e <- readr::read_tsv(file.path(base,
  "3_AZA_Final/29_comparative_genomics_2026-09-27_grd/electrons/electron_disposal_per_MAG.tsv"), show_col_types=FALSE)
  e <- e[e$phylum == "Synergistota", ]
  setNames(e[["H2_Fd_energy_converting(NiFe_4d/4e/4g)"]], e$mag_id) })
SYN_DIVERGENT <- "0039A__megahit_concoct__42"
stopifnot(length(SYN_4D) == 7, all(SYN_4D == 1), SYN_DIVERGENT %in% names(SYN_4D))
RHOMB_MM <- 2.0
RHOMB_LWD <- 0.45
rhombus_grob <- function(frac=1, size_mm=RHOMB_MM, lwd=RHOMB_LWD){
  dia <- list(x=c(0.5, 1, 0.5, 0), y=c(1, 0.5, 0, 0.5))
  parts <- list()
  if (frac > 0) {
    if (frac >= 1) {
      parts <- c(parts, list(grid::polygonGrob(dia$x, dia$y, gp=grid::gpar(fill="black", col=NA))))
    } else {
      yl <- 0.5 - frac; yu <- 0.5 + frac
      xs <- c(0, frac, frac); ys <- c(0.5, yl, yu)
      if (frac > 0.5) { xs <- c(0, 0.5, frac, frac, 0.5); ys <- c(0.5, 0, yl, yu, 1) }
      parts <- c(parts, list(grid::polygonGrob(xs, ys, gp=grid::gpar(fill="black", col=NA))))
    }
  }
  parts <- c(parts, list(grid::polygonGrob(dia$x, dia$y, gp=grid::gpar(fill=NA, col="black", lwd=lwd))))
  grid::gTree(children=grid::gList(grid::grobTree(do.call(grid::gList, parts),
                 vp=grid::viewport(width=grid::unit(size_mm, "mm"), height=grid::unit(size_mm, "mm")))))
}

read_ml <- function(f){ t <- phangorn::midpoint(read.tree(file.path(trees, f)), node.labels="support")
  t$edge.length[t$edge.length < 0] <- 0; t }
bac  <- read_ml("bac120_49.treefile")
arch <- read_ml("ar53_49.treefile")
SUP_ALRT <- 80; SUP_UFB <- 95
scl  <- 0.2 * max(node.depth.edgelength(bac))
sc   <- read.tree(text="(BAC:1,ARCH:1);"); sc$edge.length <- c(scl, scl)
tr   <- bind.tree(sc, bac,  where=which(sc$tip.label=="BAC"))
tr   <- bind.tree(tr, arch, where=which(tr$tip.label=="ARCH"))
tr   <- drop.tip(tr, intersect(c(AERO_DROP, REDUND_DROP), tr$tip.label))
tr   <- ladderize(tr); N <- Ntip(tr)
stopifnot(N == 49)

DL_DEPTH <- -log(0.9)
cov <- function(s){ d <- read_tsv(file.path(remap, paste0(s,"_RA_tm10-90.tsv")), show_col_types=FALSE)
  names(d) <- c("bin","mean","RA","cov"); d %>% filter(bin!="unmapped") %>% select(bin, mean, RA) }
det_lim <- function(s){ d <- read_tsv(file.path(remap, paste0(s,"_RA_tm10-90.tsv")), show_col_types=FALSE)
  names(d) <- c("bin","mean","RA","cov")
  DL_DEPTH / sum(d$mean[d$bin != "unmapped"]) * (100 - d$RA[d$bin == "unmapped"]) }
t1 <- cov("0003A") %>% rename(cT1=mean, RA1=RA)
t2 <- cov("0012A") %>% rename(cT2=mean, RA2=RA)
dl1 <- det_lim("0003A"); dl2 <- det_lim("0012A")
cat(sprintf("detection limit (%% RA): T1 0003A %.6f, T2 0012A %.6f\n", dl1, dl2))

l2b <- c(-9, -6, -3, 0, 3, 6, 9, 12); l2l <- c("", "1/64", "", "1", "", "64", "", "")

build <- function(gtbl, gcol, gorder, stem){
  full <- gclean %>% transmute(bin=mag_id, display_name) %>%
    left_join(gtbl, by="bin") %>%
    mutate(guild=ifelse(is.na(guild) | !(guild %in% gorder), "No guild assigned", guild))
  dd <- full %>% left_join(t1, by="bin") %>% left_join(t2, by="bin") %>%
    mutate(across(c(cT1, cT2, RA1, RA2), ~coalesce(.x, 0))) %>%
    filter(!(cT1==0 & cT2==0)) %>%
    mutate(dRA=RA2-RA1, bound=RA1 < dl1 | RA2 < dl2,
           l2=log2(pmax(RA2, dl2) / pmax(RA1, dl1)))
  stopifnot(min(dd$l2) >= min(l2b) - 1, max(dd$l2) <= max(l2b) + 1)
  brks <- gorder[gorder %in% full$guild]
  stopifnot(!"Aerobic contaminant" %in% c(brks, full$guild))

  p0 <- ggtree(tr, linewidth=0.3)
  p0$data$arb <- p0$data$parent == Ntip(tr) + 1 & p0$data$node != Ntip(tr) + 1
  p0 <- p0 + aes(linetype=arb) + scale_linetype_manual(values=c(`FALSE`="solid", `TRUE`="22"), guide="none")
  supdat <- p0$data %>% filter(!isTip, !is.na(label), grepl("/", label)) %>%
    mutate(alrt=suppressWarnings(as.numeric(sub("/.*", "", label))),
           ufb =suppressWarnings(as.numeric(sub(".*/", "", label)))) %>%
    filter(alrt >= SUP_ALRT, ufb >= SUP_UFB)
  tipdat <- p0$data %>% filter(isTip) %>% select(label, x, y) %>%
    left_join(full %>% transmute(label=bin, display_name, guild), by="label") %>%
    bind_cols(bind_rows(lapply(.$display_name, tax_parts)))
  w_sp <- 0.5*text_width_in(" ", "plain", LAB_MM)
  tipdat <- tipdat %>% mutate(w1=text_width_in(t1, f1, LAB_MM), w2=text_width_in(t2, f2, LAB_MM),
                              w_in=w1 + ifelse(nzchar(t2), w_sp + w2, 0))
  mtip    <- max(tipdat$x)
  u       <- mtip / TREE_W
  lab_x   <- mtip + GAP_TIP*u
  x_min   <- -0.02*mtip
  X_RIGHT <- lab_x + (max(tipdat$w_in) + GAP_LAB)*u
  wA      <- (X_RIGHT - x_min)/u
  tipdat  <- tipdat %>% mutate(lead_end=lab_x - 0.03*u, trail_x=lab_x + (w_in + GAP_LAB)*u)
  p <- p0 +
    geom_segment(data=tipdat %>% filter(lead_end > x), aes(x=x, xend=lead_end, y=y, yend=y),
                 linetype="dotted", colour="grey72", linewidth=0.2, inherit.aes=FALSE) +
    geom_segment(data=tipdat %>% filter(trail_x < X_RIGHT), aes(x=trail_x, xend=X_RIGHT, y=y, yend=y),
                 linetype="dotted", colour="grey72", linewidth=0.2, inherit.aes=FALSE) +
    geom_point(data=supdat, aes(x=x, y=y), size=0.55, colour="black", inherit.aes=FALSE) +
    geom_point(data=tipdat, aes(x=x, y=y, colour=guild), size=1.4, inherit.aes=FALSE) +
    geom_text(data=tipdat, aes(x=lab_x, y=y, label=t1, fontface=f1),
              hjust=0, vjust=0.5, family=fam, size=LAB_MM, colour="black", inherit.aes=FALSE) +
    geom_text(data=tipdat %>% filter(nzchar(t2)), aes(x=lab_x + (w1 + w_sp)*u, y=y, label=t2, fontface=f2),
              hjust=0, vjust=0.5, family=fam, size=LAB_MM, colour="black", inherit.aes=FALSE) +
    scale_colour_manual(values=gcol, breaks=brks, labels=guild_label, name="Metabolic guild") +
    guides(colour=guide_legend(ncol=2, byrow=TRUE, title.position="top", override.aes=list(size=2.6))) +
    scale_y_continuous(limits=c(0.5, N+0.5), expand=c(0,0), oob=scales::oob_keep) +
    scale_x_continuous(limits=c(x_min, X_RIGHT), expand=c(0,0)) +
    annotate("segment", x=0, xend=SCALE_SUBS, y=-0.35, yend=-0.35, linewidth=0.4, colour="black") +
    annotate("text", x=SCALE_SUBS/2, y=-1.6, label=format(SCALE_SUBS), family=fam, size=LAB_MM, colour="black") +
    coord_cartesian(clip="off") +
    labs(tag="A") +
    theme(plot.margin=margin(2, 0, 2, MARG_PT[["tree_l"]]),
          panel.background=element_blank(), plot.background=element_blank())

  tipy <- tipdat %>% select(label, y)
  bd   <- dd %>% left_join(tipy, by=c("bin"="label"))
  # MAGs with zero coverage at T1 and T2 have no bar but are below the detection limit, so they carry an asterisk
  ast  <- bind_rows(bd %>% filter(bound) %>% select(y), tipy %>% filter(!label %in% dd$bin) %>% select(y))
  bar_theme <- function(g) g + scale_y_continuous(limits=c(0.5, N+0.5), expand=c(0,0)) +
    scale_colour_manual(values=gcol, guide="none") +
    theme_classic(base_family=fam, base_size=9, base_line_size=0.351) +
    theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(), axis.line=element_blank(),
          axis.title.y=element_blank(), axis.text.x=element_text(size=9, colour="black"),
          axis.title.x=element_text(size=9, lineheight=0.95),
          panel.border=element_rect(colour="black", fill=NA, linewidth=0.351),
          plot.margin=margin(2, MARG_PT[["bar_r"]], 2, MARG_PT[["bar_l"]]),
          panel.background=element_blank(), plot.background=element_blank())
  gl  <- function() geom_hline(yintercept=c(0.5, tipy$y + 0.5), colour="grey75",
                               linewidth=0.2, linetype="dotted")
  LW <- 2.4
  sy   <- sort(tipy$y[tipy$label %in% names(SYN_4D)])
  stopifnot(length(sy) == 7, all(diff(sy) == 1))
  fcol <- paste0("#", pal$hex[pal$guild == "Fermenter"])
  band_fill  <- grDevices::colorRampPalette(c("white",    fcol))(101)[round(100*HL_TINT) + 1]
  strip_band <- grDevices::colorRampPalette(c(STRIP_FILL, fcol))(101)[round(100*HL_TINT) + 1]
  xa <- COL_AST_MM/2; xr <- COL_AST_MM + COL_RHO_MM/2
  rr <- bd %>% filter(bin %in% names(SYN_4D)); stopifnot(nrow(rr) == 7)
  pS <- ggplot() +
    annotate("rect", xmin=0, xmax=COL_AST_MM + COL_RHO_MM, ymin=min(sy) - 0.5, ymax=max(sy) + 0.5,
             fill=strip_band, colour=NA) +
    geom_text(data=ast, aes(x=xa, y=y, label="*"), inherit.aes=FALSE, colour="grey20",
              fontface="bold", family=fam, size=9/ggplot2::.pt, hjust=0.5, vjust=0.75) +
    lapply(seq_len(nrow(rr)), function(i) annotation_custom(
      rhombus_grob(if (rr$bin[i] == SYN_DIVERGENT) 0.5 else 1),
      xmin=xr, xmax=xr, ymin=rr$y[i], ymax=rr$y[i])) +
    scale_x_continuous(limits=c(0, COL_AST_MM + COL_RHO_MM), expand=c(0,0)) +
    scale_y_continuous(limits=c(0.5, N+0.5), expand=c(0,0)) +
    theme_void() +
    theme(panel.background=element_rect(fill=STRIP_FILL, colour=NA), plot.margin=margin(2, 0, 2, 0))
  pB <- bar_theme(ggplot() + gl() + geom_vline(xintercept=0, colour="grey45", linewidth=0.25) +
    geom_segment(data=bd, aes(x=0, xend=dRA, y=y, yend=y, colour=guild), linewidth=LW, lineend="butt") +
    scale_x_continuous(breaks=c(-40,-20,0,20), labels=c("-40","","0","20"),
                       expand=expansion(mult=c(0.06,0.10))) +
    labs(tag="B", x="Change in RA\n(percentage points)", y=NULL))
  pC <- bar_theme(ggplot() + gl() + geom_vline(xintercept=0, colour="grey45", linewidth=0.25) +
    geom_segment(data=bd, aes(x=0, xend=l2, y=y, yend=y, colour=guild), linewidth=LW, lineend="butt") +
    scale_x_continuous(breaks=l2b, labels=l2l, expand=expansion(mult=c(0.10,0.10))) +
    labs(tag="C", x="Fold change in RA\n(T2/T1, log scale)", y=NULL))

  wBC <- (FIG_W - wA - STRIP_W - (MARG_PT[["tree_l"]] + 2*(MARG_PT[["bar_l"]] + MARG_PT[["bar_r"]]))/72 - 3*0.12)/2
  message(sprintf("wA %.2f wBC %.2f", wA, wBC)); stopifnot(wBC > 0.8)
  fig <- p + pB + pS + pC +
    plot_layout(widths=grid::unit(c(wA, 1, STRIP_W, 1), c("in", "null", "in", "null")), guides="collect") &
    theme(legend.position="bottom", legend.box="vertical", text=element_text(family=fam),
          legend.title=element_text(size=9, face="bold"), legend.text=element_text(size=9),
          legend.key.height=grid::unit(0.8,"lines"), legend.key.spacing.y=grid::unit(0,"pt"),
          legend.margin=margin(0,0,0,0),
          plot.tag=element_text(size=9, face="bold", family=fam),
          plot.tag.position="topleft", plot.tag.location="margin")
  fig <- lehen_9pt(fig)
  gt <- patchwork::patchworkGrob(fig)
  pan <- gt$layout[grepl("^panel-[0-9]+$", gt$layout$name), ]
  pan <- pan[order(pan$l), ]
  stopifnot(nrow(pan) == 4, length(unique(pan$t)) == 1)
  off_in <- (lab_x - 0.03*u - x_min)/u
  band <- grid::rectGrob(x=grid::unit(off_in, "in"), y=grid::unit((min(sy) - 1)/N, "npc"),
                         width=grid::unit(1, "npc") - grid::unit(off_in, "in") + grid::unit(HL_PAST_MM, "mm"),
                         height=grid::unit(length(sy)/N, "npc"), just=c("left", "bottom"),
                         gp=grid::gpar(fill=band_fill, col=NA))
  zb <- min(gt$layout$z[gt$layout$name != "background"]) - 0.5
  gt <- gtable::gtable_add_grob(gt, band, t=pan$t[1], b=pan$b[1], l=min(pan$l), r=max(pan$r),
                                z=zb, clip="off", name="syn_band")
  png <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(png, gt, width=FIG_W, height=FIG_H, units="in", dpi=DPI, bg="white")
  cat(sprintf("wrote %s (%d MAGs; %d bounded (*); tree panel %.2f in, bar panels about %.2f in; longest label %.2f in)\n",
              png, nrow(dd), sum(dd$bound), wA, wBC, max(tipdat$w_in)))
  readr::write_tsv(dd %>% select(bin, display_name, guild, cT1, cT2, RA1, RA2, dRA, l2, bound) %>%
                     arrange(desc(dRA)), sub("[.]png$", "_values.tsv", png))
  png
}

g <- build(grouped_tbl,  guild_col,    guild_order,    "Figure3")
