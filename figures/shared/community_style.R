suppressPackageStartupMessages({
  library(tidyverse); library(scales); library(patchwork); library(grid)
  library(systemfonts); library(ragg)
})

BASE <- Sys.getenv("LEHEN_ROOT", ".")
source("figures/shared/figure_style.R")
PNG_DPI <- 300
FIG_W   <- 6.3

FONT_DIR   <- file.path(FIG_OUT, "fonts")
INTER_BOLD <- file.path(FONT_DIR, "Inter-Bold-static.ttf")
register_inter <- function(fam = "Inter Fig"){
  if (fam %in% systemfonts::registry_fonts()$family) return(fam)
  sf   <- systemfonts::system_fonts()
  reg  <- sf$path[sf$family == "Inter" & grepl("Inter-VariableFont", basename(sf$path))][1]
  ital <- sf$path[sf$family == "Inter" & grepl("Inter-Italic-VariableFont", basename(sf$path))][1]
  stopifnot(!is.na(reg), !is.na(ital))
  if (!file.exists(INTER_BOLD)){
    dir.create(FONT_DIR, showWarnings = FALSE, recursive = TRUE)
    py <- tempfile(fileext = ".py")
    writeLines(c("from fontTools.ttLib import TTFont", "from fontTools.varLib import instancer",
                 sprintf("f = TTFont(r'%s')", reg),
                 "i = instancer.instantiateVariableFont(f, {'wght': 700, 'opsz': 14}, updateFontNames=True)",
                 sprintf("i.save(r'%s')", INTER_BOLD)), py)
    system2("python", py)
  }
  stopifnot(file.exists(INTER_BOLD))
  systemfonts::register_font(fam, plain = reg, bold = INTER_BOLD, italic = ital, bolditalic = INTER_BOLD)
  fam
}
FAM <- register_inter()

TP_LEVELS <- c("T1c","T2","T3","T4")
TP_LAB    <- c(T1c="T1\nJan 2020", T2="T2\nJul 2020", T3="T3\nOct 2023", T4="T4\nMar 2024")
SAMP      <- c(T1c="0003A", T2="0012A", T3="0026A", T4="0031A")

RA_DIR    <- Sys.getenv("RA_DIR", "12_read_mapping_and_MAG_abundance_estimation/ra_49")
RA_SFX    <- "_RA_tm10-90.tsv"
GUILD_F   <- "10_metabolic_guild_assignment/guild_calls_49.tsv"
SYL_DIR   <- file.path(BASE, "3_AZA_Final/02_taxonomy/sylph")
GTDB_UNK   <- c(T1c=0.1252, T2=0.1096, T3=0.0263, T4=0.0449)
GLOBDB_UNK <- c(T1c=0.1120, T2=0.1081, T3=0.0176, T4=0.0370)

AERO_GENERA <- c("Pseudomonas_E", "Stenotrophomonas", "Vreelandella",
                 "Sphingobium", "Allorhizobium", "Ralstonia")

SYL_GUILD_MAP <- c(
  "Acetomicrobium thermoterrenum"="Fermenter", "Proteiniphilum sp003517675"="Fermenter",
  "Seramator GOMCOTU_01240"="Fermenter", "Petrotoga mobilis"="Fermenter", "Petrotoga olearia"="Fermenter",
  "Thermosynergistes pyruvativorans"="Fermenter", "Soehngenia longivitae"="Fermenter",
  "Acetobacterium sp030156895"="Homoacetogen", "UBA117 sp030016715"="Hydrogenotrophic methanogen",
  "JAAYFZ01 MOTU40_081190"="Homoacetogen", "Anaerovirgula acetica"="Homoacetogen",
  "Garciella nitratireducens"="Fermenter", "Biomaibacter acetigenes"="Fermenter",
  "Alkalibacterium indicireducens"="Fermenter", "Enterococcus_B faecium"="Fermenter",
  "Arachnia lapidicapta"="Fermenter", "Arachnia MOTU40_060880"="Fermenter",
  "Oleispirillum sp030604885"="Fermenter")

GUILD_LABEL <- c()
guild_label <- function(g) ifelse(g %in% names(GUILD_LABEL), GUILD_LABEL[g], g)

MOTIFS <- c("/", "\\", "|", "-", "x", "+", ".")

read_palette <- function(file="guild_palette.tsv"){
  read_tsv(file.path("figures/shared", file), show_col_types=FALSE) %>%
    arrange(order) %>%
    mutate(across(c(hex, hex_dark, hex_light), ~paste0("#", .x)),
           guild=recode(guild, SVOB="Syntrophic butyrate oxidiser", Unassigned="No guild assigned"))
}

guild_calls <- function(){
  read_tsv(GUILD_F, show_col_types=FALSE) %>%
    transmute(mag_id, taxon=display_name,
              guild=if_else(grepl("fermenter", guild, ignore.case=TRUE), "Fermenter", guild))
}

read_mag <- function(){
  g <- guild_calls()
  map_dfr(TP_LEVELS, function(tp){
    d <- read_tsv(file.path(RA_DIR, paste0(SAMP[[tp]], RA_SFX)), show_col_types=FALSE)
    names(d) <- c("Genome","mean","RA","cov")
    d <- filter(d, Genome != "unmapped")
    stopifnot(nrow(d) == 49, all(d$Genome %in% g$mag_id))
    d %>% left_join(g, by=c("Genome"="mag_id")) %>%
      transmute(taxon, guild, timepoint=tp, frac=RA/100, method="MAG")
  })
}

read_sylph <- function(){
  one <- function(file, unk, label)
    read_tsv(file.path(SYL_DIR, file), show_col_types=FALSE) %>%
      pivot_longer(-species, names_to="timepoint", values_to="RA") %>%
      filter(timepoint %in% TP_LEVELS, !(sub(" .*", "", species) %in% AERO_GENERA)) %>%
      transmute(taxon=species, timepoint, frac=(RA/100)*(1-unk[timepoint]), method=label)
  bind_rows(one("sylph_summary_gtdb_r226_matrix.tsv",   GTDB_UNK,   "Sylph-GTDB"),
            one("sylph_summary_globdb_r226_matrix.tsv", GLOBDB_UNK, "Sylph-GlobDB"))
}

all_data <- function(){
  mag <- read_mag(); syl <- read_sylph()
  gm <- distinct(mag, taxon, guild)
  syl <- syl %>% left_join(gm, by="taxon") %>%
    mutate(guild=coalesce(guild, unname(SYL_GUILD_MAP[taxon]), "No guild assigned"))
  bind_rows(mag, syl) %>% filter(frac > 0)
}

style_table <- function(d, pal, hatch=TRUE){
  d %>% group_by(taxon, guild) %>% summarise(mx=max(frac), .groups="drop") %>%
    mutate(guild=factor(guild, levels=pal$guild)) %>% arrange(guild, desc(mx)) %>%
    group_by(guild) %>%
    mutate(i=row_number(), n=n(),
           colour=if (n[1] == 1) pal$hex[pal$guild == guild[1]]
                  else colorRampPalette(c(pal$hex_dark[pal$guild == guild[1]],
                                          pal$hex_light[pal$guild == guild[1]]))(n[1])[i],
           motif=if (hatch) ifelse(i == 1, "none", MOTIFS[(i - 2) %% length(MOTIFS) + 1]) else "none") %>%
    ungroup() %>% mutate(guild=as.character(guild))
}

stack_rects <- function(d, st, xpos, width){
  d %>% group_by(bar=paste(method, timepoint), method, timepoint, taxon) %>%
    summarise(frac=sum(frac), .groups="drop") %>%
    mutate(k=match(taxon, st$taxon)) %>% arrange(bar, k) %>% group_by(bar) %>%
    mutate(ymax=cumsum(frac), ymin=ymax - frac) %>% ungroup() %>%
    left_join(xpos, by=c("method","timepoint")) %>%
    mutate(xmin=x - width/2, xmax=x + width/2) %>%
    left_join(select(st, taxon, colour, motif), by="taxon")
}
unaccounted_rects <- function(r, xpos, width, colour){
  r %>% group_by(method, timepoint) %>% summarise(top=max(ymax), .groups="drop") %>%
    left_join(xpos, by=c("method","timepoint")) %>%
    transmute(xmin=x - width/2, xmax=x + width/2, ymin=top, ymax=1, colour=colour, motif="none")
}

sq <- function(a, b, by) if (a > b) numeric(0) else seq(a, b, by=by)
hatch_layers <- function(rects, sx, sy, s=0.055, min_in=0.08, col="white", lw=0.3, dot=0.35){
  seg <- list(); pts <- list()
  r <- rects %>% filter(motif != "none", (ymax - ymin)*sy >= min_in, (xmax - xmin)*sx >= min_in)
  for (j in seq_len(nrow(r))){
    X0 <- r$xmin[j]*sx; X1 <- r$xmax[j]*sx; Y0 <- r$ymin[j]*sy; Y1 <- r$ymax[j]*sy
    comps <- switch(r$motif[j], "/"="/", "\\"="\\", "|"="|", "-"="-", "x"=c("/","\\"), "+"=c("|","-"), "."=".")
    for (cp in comps){
      if (cp == "|"){ c <- sq(ceiling(X0/s)*s, X1, by=s); c <- c[c > X0 & c < X1]
        if (length(c)) seg[[length(seg)+1]] <- tibble(x=c, y=Y0, xend=c, yend=Y1) }
      if (cp == "-"){ c <- sq(ceiling(Y0/s)*s, Y1, by=s); c <- c[c > Y0 & c < Y1]
        if (length(c)) seg[[length(seg)+1]] <- tibble(x=X0, y=c, xend=X1, yend=c) }
      if (cp == "/"){ sc <- s*sqrt(2); c <- sq(ceiling((X0 - Y1)/sc)*sc, X1 - Y0, by=sc)
        xa <- pmax(X0, Y0 + c); xb <- pmin(X1, Y1 + c); k <- xb > xa
        if (any(k)) seg[[length(seg)+1]] <- tibble(x=xa[k], y=xa[k] - c[k], xend=xb[k], yend=xb[k] - c[k]) }
      if (cp == "\\"){ sc <- s*sqrt(2); c <- sq(ceiling((X0 + Y0)/sc)*sc, X1 + Y1, by=sc)
        xa <- pmax(X0, c - Y1); xb <- pmin(X1, c - Y0); k <- xb > xa
        if (any(k)) seg[[length(seg)+1]] <- tibble(x=xa[k], y=c[k] - xa[k], xend=xb[k], yend=c[k] - xb[k]) }
      if (cp == "."){ gx <- sq(ceiling(X0/s)*s + s/2, X1, by=s); gy <- sq(ceiling(Y0/s)*s + s/2, Y1, by=s)
        gx <- gx[gx < X1 - s/4]; gy <- gy[gy < Y1 - s/4]
        if (length(gx) && length(gy)) pts[[length(pts)+1]] <- expand_grid(x=gx, y=gy) }
    }
  }
  S <- bind_rows(seg); P <- bind_rows(pts)
  out <- list()
  if (nrow(S)) out[[1]] <- geom_segment(data=S %>% mutate(x=x/sx, xend=xend/sx, y=y/sy, yend=yend/sy),
                                        aes(x=x, y=y, xend=xend, yend=yend), inherit.aes=FALSE,
                                        colour=col, linewidth=lw, lineend="butt")
  if (nrow(P)) out[[length(out)+1]] <- geom_point(data=P %>% mutate(x=x/sx, y=y/sy), aes(x=x, y=y),
                                                  inherit.aes=FALSE, colour=col, size=dot, shape=16, stroke=0)
  out
}

PT <- c(item=9, axis=9, method=9, title=9, head=9, sub=9)   # all figure text 9 pt

is_latin_genus <- function(g) !grepl("[0-9]", g) & !grepl("aceae$", g) & !grepl("^[A-Z]{2}", g)
taxon_segments <- function(x){
  g <- sub(" .*", "", x); e <- ifelse(grepl(" ", x), sub("^[^ ]+ ", "", x), NA_character_)
  gi <- is_latin_genus(g); ei <- gi & !is.na(e) & grepl("^[a-z]+$", e)
  tibble(g, e, gi, ei)
}
pm_seg <- function(txt, it) ifelse(it, sprintf('italic("%s")', txt), sprintf('"%s"', txt))
str_w  <- function(x, italic=FALSE, size=PT[["item"]])
  systemfonts::string_width(x, family=FAM, italic=italic, size=size, res=72) / 72
taxon_label <- function(x, split=character(0)){
  s  <- taxon_segments(x)
  sp <- str_w(" ")
  wg <- str_w(s$g, s$gi); we <- ifelse(is.na(s$e), 0, str_w(coalesce(s$e, ""), s$ei))
  w1 <- wg + ifelse(is.na(s$e), 0, sp + we)
  one <- case_when(is.na(s$e)        ~ pm_seg(s$g, s$gi),
                   s$gi & s$ei       ~ sprintf('italic("%s %s")', s$g, s$e),
                   s$gi              ~ sprintf('paste(italic("%s"), " %s")', s$g, s$e),
                   TRUE              ~ sprintf('"%s %s"', s$g, s$e))
  wrap <- x %in% split & !is.na(s$e)
  tibble(taxon=x, w=ifelse(wrap, pmax(wg, we), w1), w1=w1, can_wrap=!is.na(s$e), wrap=wrap,
         l1=ifelse(wrap, pm_seg(s$g, s$gi), one), l2=ifelse(wrap, pm_seg(s$e, s$ei), NA_character_))
}

bar_panel <- function(rects, PW, PH, xlim, breaks, labels, groups=NULL, hatch=TRUE, rot=FALSE){
  sx <- PW / diff(xlim); sy <- PH / 1
  lab_len  <- max(systemfonts::string_width(labels, family=FAM, size=PT[["method"]], res=72))/72
  sub_drop <- if (rot) 0.06 + lab_len + 0.06 else 0.19
  p <- ggplot() +
    geom_rect(data=rects, aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, fill=I(colour)), colour=NA)
  if (hatch) p <- p + hatch_layers(rects, sx, sy, min_in=0.02)
  if (!is.null(groups))
    p <- p + annotate("text", x=groups$x, y=-sub_drop/PH, label=groups$label, vjust=1, hjust=0.5,
                      family=FAM, size=PT[["axis"]]/.pt, lineheight=0.95)
  p +
    scale_x_continuous(breaks=breaks, labels=labels, expand=c(0,0)) +
    scale_y_continuous(breaks=seq(0, 1, 0.25), labels=percent_format(accuracy=1), expand=c(0,0)) +
    coord_cartesian(xlim=xlim, ylim=c(0, 1), clip="off") +
    labs(x=NULL, y="Relative abundance") +
    theme_classic(base_family=FAM, base_size=PT[["title"]], base_line_size=0.351) +
    theme(axis.text.x=element_text(size=if (is.null(groups)) PT[["axis"]] else PT[["method"]],
                                   lineheight=0.95, colour="black", margin=margin(t=3),
                                   angle=if (rot) 90 else 0, hjust=if (rot) 1 else 0.5, vjust=0.5),
          axis.text.y=element_text(size=PT[["axis"]], colour="black"),
          axis.title.y=element_text(size=PT[["title"]], margin=margin(r=4)),
          axis.line.x=element_blank(), axis.ticks.x=element_blank(),
          plot.margin=margin(6, 4, if (is.null(groups)) 6 else if (rot) 4 + 72*(sub_drop - lab_len + 0.14)
                                else 6 + 72*(sub_drop + 0.12), 2))
}

KEY <- list(row=0.145, line2=0.118, sw_w=0.18, sw_h=0.1, tx=0.25, mingap=0.15, fudge=1.04, rmargin=0.06,
            head=0.2, rule=0.075, sub=0.18, secgap=0.07, blockgap=0.12)

key_panel <- function(sections, st, guilds, pal, band, W=FIG_W, ncol=3, hatch=FALSE, x0=0.02,
                      allow_wrap=TRUE, even=FALSE, Hmin=0){
  secs <- lapply(sections, function(s){ s$it <- filter(st, taxon %in% s$taxa); s })
  secs <- Filter(function(s) nrow(s$it) > 0, secs)
  all_tx <- unlist(lapply(secs, function(s) s$it$taxon))
  gd <- tibble(guild=pal$guild[pal$guild %in% guilds]) %>% left_join(select(pal, guild, hex), by="guild") %>%
    transmute(label=guild_label(guild), colour=hex) %>%
    bind_rows(tibble(label=band$label, colour=band$colour)) %>%
    mutate(h=1 + grepl("\n", label),
           w=map_dbl(label, function(l) max(str_w(strsplit(l, "\n")[[1]]))))
  place <- function(h){
    target <- ceiling(sum(h)/ncol); col <- 1; acc <- 0
    cc <- ro <- numeric(length(h)); used <- 0
    for (i in seq_along(h)){
      if (acc > 0 && acc + h[i] > target && col < ncol){ col <- col + 1; acc <- 0 }
      cc[i] <- col; ro[i] <- acc; acc <- acc + h[i]; used <- max(used, acc)
    }
    list(col=cc, r=ro, rows=used)
  }
  split <- character(0)
  repeat {
    lab <- taxon_label(all_tx, split)
    colmax <- rep(0, ncol)
    for (s in secs){
      l <- lab[match(s$it$taxon, lab$taxon), ]; p <- place(1 + l$wrap)
      for (c in unique(p$col)) colmax[c] <- max(colmax[c], l$w[p$col == c])
    }
    pg <- place(gd$h)
    for (c in unique(pg$col)) colmax[c] <- max(colmax[c], gd$w[pg$col == c])
    gap <- if (even) (W - KEY$rmargin - x0 - ncol*(KEY$tx + KEY$fudge*max(colmax))) / (ncol - 1)
           else (W - KEY$rmargin - x0 - sum(KEY$tx + KEY$fudge*colmax)) / (ncol - 1)
    cand <- lab %>% filter(can_wrap, !wrap) %>% arrange(desc(w1))
    if (!allow_wrap){ stopifnot(gap >= KEY$mingap); break }
    if (gap >= KEY$mingap || !nrow(cand)) break
    split <- c(split, cand$taxon[1])
  }
  xs <- if (even) x0 + (seq_len(ncol) - 1)*(KEY$tx + KEY$fudge*max(colmax) + gap)
        else x0 + c(0, cumsum(KEY$tx + KEY$fudge*colmax + gap))[seq_len(ncol)]

  heads <- list(); subs <- list(); items <- list(); rules <- c()
  y <- 0
  add_head <- function(label){
    heads[[length(heads)+1]] <<- tibble(x=x0, y=y - KEY$head/2, label=label)
    rules <<- c(rules, y - KEY$head - KEY$rule/2)
    y <<- y - KEY$head - KEY$rule - 0.06
  }
  add_head("Taxa")
  for (k in seq_along(secs)){
    s <- secs[[k]]
    if (k > 1) y <- y - KEY$secgap
    if (!is.null(s$title)){
      subs[[length(subs)+1]] <- tibble(x=x0, y=y - KEY$sub/2, label=s$title); y <- y - KEY$sub
    }
    it <- bind_cols(s$it, select(lab[match(s$it$taxon, lab$taxon), ], wrap, l1, l2)) %>% mutate(h=1 + wrap)
    p  <- place(it$h)
    items[[length(items)+1]] <- it %>% mutate(x=xs[p$col], yc=y - (p$r + h/2)*KEY$row)
    y <- y - p$rows*KEY$row
  }
  IT <- bind_rows(items)
  y  <- y - KEY$blockgap
  add_head("Metabolic guilds")
  pg <- place(gd$h)
  gd <- mutate(gd, x=xs[pg$col], yc=y - (pg$r + h/2)*KEY$row)
  y  <- y - pg$rows*KEY$row - 0.04
  H  <- -y

  sw <- IT %>% transmute(xmin=x, xmax=x + KEY$sw_w, ymin=yc - KEY$sw_h/2, ymax=yc + KEY$sw_h/2, colour, motif)
  t1 <- IT %>% transmute(x=x + KEY$tx, y=ifelse(wrap, yc + KEY$line2/2, yc), label=l1)
  t2 <- IT %>% filter(wrap) %>% transmute(x=x + KEY$tx, y=yc - KEY$line2/2, label=l2)
  gl <- gd %>% mutate(lines=strsplit(label, "\n")) %>% select(x, yc, h, lines) %>% unnest_longer(lines, indices_to="j") %>%
    transmute(x=x + KEY$tx, y=yc + ifelse(h == 2, (1.5 - j)*KEY$line2, 0), label=lines)
  HD <- bind_rows(heads); SB <- bind_rows(subs)
  p <- ggplot() +
    geom_text(data=HD, aes(x=x, y=y, label=label), hjust=0, vjust=0.5, family=FAM, fontface="bold",
              size=PT[["head"]]/.pt) +
    annotate("segment", x=x0, xend=W - KEY$rmargin, y=rules, yend=rules, colour="grey70", linewidth=0.35) +
    geom_rect(data=sw, aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, fill=I(colour)), colour=NA)
  if (hatch) p <- p + hatch_layers(sw, 1, 1)
  p <- p +
    geom_rect(data=sw, aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax), fill=NA, colour="grey45", linewidth=0.15) +
    geom_text(data=bind_rows(t1, t2), aes(x=x, y=y, label=label), parse=TRUE, hjust=0, vjust=0.5,
              family=FAM, size=PT[["item"]]/.pt) +
    geom_rect(data=gd, aes(xmin=x, xmax=x + KEY$sw_w, ymin=yc - KEY$sw_h/2, ymax=yc + KEY$sw_h/2, fill=I(colour)),
              colour="grey45", linewidth=0.15) +
    geom_text(data=gl, aes(x=x, y=y, label=label), hjust=0, vjust=0.5, family=FAM, size=PT[["item"]]/.pt)
  if (nrow(SB)) p <- p + geom_text(data=SB, aes(x=x, y=y, label=label), hjust=0, vjust=0.5, family=FAM,
                                   fontface="bold", size=PT[["sub"]]/.pt, colour="grey20")
  p <- p + coord_cartesian(xlim=c(0, W), ylim=c(-max(H, Hmin), 0), expand=FALSE, clip="off") +
    theme_void() + theme(plot.margin=margin(0, 0, 0, 0))
  list(plot=p, height=H, n_items=nrow(IT), n_wrapped=sum(IT$wrap), gap=gap)
}

render_figure <- function(make, file, PH){
  PW <- FIG_W - 0.7
  ragg::agg_png(tempfile(fileext=".png"), width=FIG_W, height=5, units="in", res=72)
  for (pass in 1:4){
    parts <- make(PW)
    fig <- parts$bar / wrap_elements(full=parts$legend$plot) +
      plot_layout(widths=unit(PW, "in"), heights=unit(c(PH, parts$legend$height), "in"))
    g <- patchworkGrob(fig)
    W <- convertWidth(sum(g$widths), "in", valueOnly=TRUE)
    H <- convertHeight(sum(g$heights), "in", valueOnly=TRUE)
    if (abs(W - FIG_W) < 0.005) break
    PW <- PW + (FIG_W - W)
  }
  invisible(dev.off())
  ggsave(file, fig, device=ragg::agg_png, width=W, height=H, units="in", dpi=PNG_DPI, bg="white")
  cat(sprintf("wrote %s  %.2f x %.2f in (bar panel %.2f x %.2f in; key %.2f in, %d items, %d on two lines)\n",
              basename(file), W, H, PW, PH, parts$legend$height, parts$legend$n_items, parts$legend$n_wrapped))
  invisible(c(W, H))
}

FIG_W_SIDE <- 8.27
render_figure_side <- function(make_bar, make_key, file, KW, PH0, width=FIG_W_SIDE){
  ragg::agg_png(tempfile(fileext=".png"), width=width, height=5, units="in", res=72)
  key0 <- make_key(KW, 0); PH <- PH0; PW <- width - KW - 0.75
  for (pass in 1:8){
    key <- make_key(KW, if (pass > 1) Hrow else 0)
    fig <- make_bar(PW, PH) | wrap_elements(full=key$plot)
    fig <- fig + plot_layout(widths=unit(c(PW, KW), "in"), heights=unit(PH, "in"))
    g <- patchworkGrob(fig)
    W <- convertWidth(sum(g$widths), "in", valueOnly=TRUE)
    H <- convertHeight(sum(g$heights), "in", valueOnly=TRUE)
    Hrow <- H
    done <- abs(W - width) < 0.005 && abs(H - key0$height) < 0.005
    if (done) break
    PW <- PW + (width - W)
    PH <- PH + (key0$height - H)
  }
  invisible(dev.off())
  ggsave(file, fig, device=ragg::agg_png, width=W, height=H, units="in", dpi=PNG_DPI, bg="white")
  cat(sprintf("wrote %s  %.2f x %.2f in (bar panel %.2f x %.2f in; key %.2f x %.2f in, %d items, %d on two lines, gap %.3f in)
",
              basename(file), W, H, PW, PH, KW, key0$height, key0$n_items, key0$n_wrapped, key0$gap))
  invisible(c(W, H))
}
