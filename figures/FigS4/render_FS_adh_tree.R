suppressPackageStartupMessages({
  library(ape); library(phangorn); library(ggtree); library(ggplot2)
  library(patchwork); library(grid)
})

root  <- Sys.getenv("LEHEN_ROOT", ".")
here  <- file.path(root, "1_AZA_new", "25_structural_ADH_analysis", "specificity")
source("figures/shared/figure_style.R")
lehen_figure_init()
showtext::showtext_opts(dpi = 300)

fig_w  <- 6.3
pa_h   <- 2.70
pb_h   <- 5.30
tip_pt <- 9
num_pt <- 9
leg_pt <- 9
tag_pt <- 9
pt2mm  <- function(pt) pt / ggplot2::.pt
PT     <- 1 / 72

tree_prefix <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(tree_prefix)) tree_prefix <- "adh188_s7_fx"   # the tree of Figure S4
stopifnot(!is.na(tree_prefix))
tr <- ape::read.tree(file.path(here, "iqtree_fe_adh", paste0(tree_prefix, ".treefile")))
orig <- sub('^>', '', sub(' .*', '', grep('^>', readLines(file.path(here, 'iqtree_fe_adh', 'adh188_trim.afa')), value = TRUE)))
k <- match(tr$tip.label, gsub('~', '_', orig, fixed = TRUE)); stopifnot(!anyNA(k)); tr$tip.label <- orig[k]
tr <- ape::drop.tip(tr, "cohort__0031A__megahit_concoct__34~k141_6564_1")
og_ko <- read.delim(file.path(here, "clean49", "outgroup_candidates_KO.tsv"))
og <- tr$tip.label[sub("^cohort__", "", tr$tip.label) %in% og_ko$orf_id[og_ko$ko %in% c("K01735", "K13829")]]
stopifnot(length(og) == 7, ape::is.monophyletic(ape::unroot(tr), og))
tr <- ape::root(tr, outgroup = og, resolve.root = TRUE)
tr$node.label <- ifelse(grepl("/", tr$node.label), sub(".*/", "", tr$node.label), "")
tips  <- tr$tip.label
panel <- grep("^panel__", tips, value = TRUE)
neg   <- grep("^negctrl__", tips, value = TRUE)
coh   <- grep("^cohort__", tips, value = TRUE)
mag_of <- function(x) sub("^cohort__", "", sub("~.*$", "", x))
stopifnot(length(tips) == 198, length(panel) == 10, length(neg) == 1,
          length(coh) == 187, length(unique(mag_of(coh))) == 47)
clade_node <- ape::getMRCA(tr, panel)
clade_tips <- tr$tip.label[unlist(phangorn::Descendants(tr, clade_node, "tips"))]
cat("reference clade:", length(clade_tips), "tips,", sum(clade_tips %in% coh), "cohort; DhaT inside:", neg %in% clade_tips,
    "; UFBoot", tr$node.label[clade_node - ape::Ntip(tr)], "
")

ref_label <- c(
  panel__Amet_MNO_Q9RCG0              = "*Amycolatopsis methanolica* MNO (Q9RCG0)",
  panel__Mgastri_MNO_C5MRT8           = "*Mycobacterium gastri* MNO (C5MRT8)",
  panel__Rery_MNO_Q53062              = "*Rhodococcus erythropolis* MNO (Q53062)",
  panel__Bmet_PB1_Mdh2_I3DVX6         = "*B. methanolicus* PB1 Mdh2 (I3DVX6)",
  panel__Bmet_MGA3_Mdh2_I3E2P9        = "*B. methanolicus* MGA3 Mdh2 (I3E2P9)",
  panel__Bmet_MGA3_Mdh3_I3E949        = "*B. methanolicus* MGA3 Mdh3 (I3E949)",
  panel__Bmet_PB1_Mdh1_I3DX19         = "*B. methanolicus* PB1 Mdh1 (I3DX19)",
  panel__Bmet_MGA3_Mdh_P31005         = "*B. methanolicus* MGA3 Mdh (P31005)",
  panel__Bmet_PB1_Mdh_I3DTP7          = "*B. methanolicus* PB1 Mdh (I3DTP7)",
  `panel__Dfundulus_TPOSR_Adh1_NHM28481.1` = "*Desulfofundulus* TPOSR Adh1 (NHM28481.1)",
  negctrl__sp_Q59477_DHAT_KLEPN       = "*Klebsiella pneumoniae* 1,3-propanediol DH (Q59477)"
)
stopifnot(setequal(names(ref_label), c(panel, neg)))

taxon_md <- function(name) vapply(strsplit(name, " ", fixed = TRUE), function(w) {
  if (!length(w)) return("")
  ital <- if (grepl("^[A-Z0-9]+[0-9]{2,}", w[1])) rep(FALSE, length(w))
          else c(TRUE, !grepl("^sp[0-9]", w[-1]))
  runs <- rle(ital); out <- character(0); j <- 0
  for (r in seq_along(runs$lengths)) {
    seg <- paste(w[j + seq_len(runs$lengths[r])], collapse = " "); j <- j + runs$lengths[r]
    out <- c(out, if (runs$values[r]) paste0("*", seg, "*") else seg)
  }
  paste(out, collapse = " ")
}, character(1))
md_runs <- function(md) {
  parts <- strsplit(md, "*", fixed = TRUE)[[1]]
  r <- data.frame(text = trimws(parts), italic = seq_along(parts) %% 2 == 0)
  r[nzchar(r$text), ]
}

gc <- read.delim("10_metabolic_guild_assignment/guild_calls_49.tsv",
                 check.names = FALSE)
meta <- data.frame(label = tips, stringsAsFactors = FALSE)
meta$role <- ifelse(meta$label %in% panel, "Methanol-active reference",
             ifelse(meta$label %in% neg, "Non-methanol control", "Cohort Fe-ADH"))
meta$mag  <- ifelse(meta$role == "Cohort Fe-ADH", mag_of(meta$label), NA)
meta$guild <- gc$guild[match(meta$mag, gc$mag_id)]
meta$name  <- gc$display_name[match(meta$mag, gc$mag_id)]
stopifnot(!any(is.na(meta$guild[meta$role == "Cohort Fe-ADH"])))
meta$md <- ifelse(meta$role == "Cohort Fe-ADH", taxon_md(ifelse(is.na(meta$name), "", meta$name)),
                  ref_label[meta$label])

pal <- read.delim("figures/shared/guild_palette.tsv")
pal$guild[pal$guild == "SVOB"] <- "Syntrophic butyrate oxidiser"; pal$guild[pal$guild == "Unassigned"] <- "No guild assigned"
guild_cols <- setNames(paste0("#", sub("^#", "", pal$hex)), pal$guild)
guilds_present <- intersect(names(guild_cols), unique(meta$guild))
guild_names <- c(x = "x")
guild_keys  <- ifelse(guilds_present %in% names(guild_names), guild_names[guilds_present], guilds_present)
fill_vals <- c(guild_cols[guilds_present], "Reference" = "grey15")
meta$fillg <- ifelse(is.na(meta$guild), "Reference", meta$guild)
shape_vals <- c("Cohort Fe-ADH" = 21, "Methanol-active reference" = 24, "Non-methanol control" = 23)
shape_keys <- c("Cohort Fe-ADH (MAG)", "Characterised methanol-oxidising enzyme", "Non-methanol control")

nA <- length(tips)
a_bot <- 0.24
a_yhi <- nA + 1
a_ylo <- (0.5 - a_bot * a_yhi / pa_h) / (1 - a_bot / pa_h)
a_u   <- (a_yhi - a_ylo) / pa_h
a_bar <- 0.5 - 0.07 * a_u
pa <- ggtree(tr, size = 0.25, color = "grey35") %<+% meta +
  geom_hilight(node = clade_node, fill = "grey85", alpha = 0.7, extend = 0.05) +
  geom_tippoint(aes(fill = fillg, shape = role), size = 1.3, stroke = 0.2, colour = "grey15") +
  annotate("segment", x = 0, xend = 0.5, y = a_bar, yend = a_bar, linewidth = 0.3) +
  annotate("text", x = 0.25, y = a_bar - 0.025 * a_u, label = "0.5", vjust = 1,
           size = pt2mm(num_pt), family = "inter") +
  scale_y_continuous(limits = c(a_ylo, a_yhi), expand = c(0, 0)) +
  scale_fill_manual(name = NULL, values = fill_vals, breaks = guilds_present, labels = guild_keys) +
  scale_shape_manual(name = NULL, values = shape_vals, breaks = names(shape_vals), labels = shape_keys) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3), nrow = 3, byrow = TRUE, order = 1),
         shape = guide_legend(override.aes = list(fill = c("grey70", "grey15", "grey15"), size = 3),
                              nrow = 1, order = 2)) +
  coord_cartesian(clip = "off")

sub <- ape::keep.tip(tr, clade_tips)
sub <- ape::ladderize(sub, right = FALSE)
sub$node.label[is.na(suppressWarnings(as.numeric(sub$node.label)))] <- ""
pb0 <- ggtree(sub, size = 0.35, color = "grey30") %<+% meta
d <- as.data.frame(pb0$data)
tipdat <- d[d$isTip, ]
nB <- nrow(tipdat)
b_bot <- 0.30
b_yhi <- nB + 0.5
b_ylo <- (0.5 - b_bot * b_yhi / pb_h) / (1 - b_bot / pb_h)

theme_fig <- theme(legend.position = "bottom", legend.box = "vertical",
                   legend.spacing.y = unit(4, "pt"), legend.margin = margin(0, 0, 0, 0),
                   legend.text = element_text(family = "inter", size = leg_pt),
                   legend.key.size = unit(4, "mm"),
                   plot.tag = element_text(family = "inter", face = "bold", size = tag_pt),
                   plot.margin = margin(2, 4, 2, 2))
assemble <- function(pb) {
  (pa / pb) + plot_layout(heights = unit(c(pa_h, pb_h), "in"), guides = "collect") +
    plot_annotation(tag_levels = "A") & theme_fig
}

tmp_dev <- tempfile(fileext = ".png")
png(tmp_dev, width = fig_w, height = 10, units = "in", res = 300)
grid.newpage()
pg <- patchwork::patchworkGrob(assemble(pb0 + scale_y_continuous(limits = c(b_ylo, b_yhi), expand = c(0, 0))))
w_in <- convertWidth(pg$widths, "in", valueOnly = TRUE)
h_in <- convertHeight(pg$heights, "in", valueOnly = TRUE)
w_null <- unitType(pg$widths) == "null"
h_null <- unitType(pg$heights) == "null"
tw <- function(lbl, pt, face = 1) vapply(lbl, function(s) {
  g <- textGrob(s, gp = gpar(fontfamily = "inter", fontsize = pt, fontface = face))
  convertWidth(grobWidth(g), "in", valueOnly = TRUE)
}, numeric(1), USE.NAMES = FALSE)
space_w <- tw(" ", tip_pt)
runs <- do.call(rbind, lapply(seq_len(nrow(tipdat)), function(i) {
  r <- md_runs(tipdat$md[i])
  r$w <- mapply(function(x, it) tw(x, tip_pt, if (it) 3 else 1), r$text, r$italic)
  r$off <- c(0, cumsum(r$w + space_w))[seq_len(nrow(r))]
  cbind(tip = i, x = tipdat$x[i], y = tipdat$y[i], r)
}))
tip_w <- vapply(seq_len(nrow(tipdat)), function(i) {
  r <- runs[runs$tip == i, ]; max(r$off + r$w) }, numeric(1))
sup   <- d[!d$isTip & nzchar(d$label), ]
sup$txt <- sprintf("%.0f", as.numeric(sup$label))
sup$w   <- tw(sup$txt, num_pt)
bar_w   <- tw("0.2", num_pt)
dev.off(); unlink(tmp_dev)
stopifnot(!any(h_null))
Wp    <- fig_w - sum(w_in[!w_null])
fig_h <- sum(h_in); cat(sprintf("fig_h %.2f in
", fig_h))
stopifnot(sum(w_null) == 1, Wp > 5, fig_h <= 9.6)

gx <- 2.5 * PT; gy <- 2 * PT
g_tip <- 0.075
L_in  <- max(sup$w) + gx + 0.02
s  <- min((Wp - L_in - g_tip - tip_w) / tipdat$x)
b_xlo <- -L_in / s
b_xhi <- b_xlo + Wp / s
t  <- pb_h / (b_yhi - b_ylo)
X  <- function(x) (x - b_xlo) * s
Y  <- function(y) (y - b_ylo) * t

par_x <- d$x[match(d$parent, d$node)]
obst <- list()
add_box <- function(x0, x1, y0, y1) obst[[length(obst) + 1]] <<- c(x0, x1, y0, y1)
lw <- 0.35 * 0.5 / 25.4
for (i in seq_len(nrow(d))) {
  if (d$node[i] != d$parent[i]) add_box(X(par_x[i]), X(d$x[i]), Y(d$y[i]) - lw, Y(d$y[i]) + lw)
  if (!d$isTip[i]) {
    ky <- d$y[d$parent == d$node[i] & d$node != d$node[i]]
    add_box(X(d$x[i]) - lw, X(d$x[i]) + lw, Y(min(ky)), Y(max(ky)))
  }
}
sym <- 5 * PT
tip_h <- 0.62 * tip_pt * PT
for (i in seq_len(nB)) {
  add_box(X(tipdat$x[i]) - sym, X(tipdat$x[i]) + sym, Y(tipdat$y[i]) - sym, Y(tipdat$y[i]) + sym)
  add_box(X(tipdat$x[i]) + g_tip, X(tipdat$x[i]) + g_tip + tip_w[i],
          Y(tipdat$y[i]) - tip_h, Y(tipdat$y[i]) + tip_h)
}
b_bar <- 0.5 - 0.09 / t
add_box(X(0), X(0.2), Y(b_bar) - 0.02 - num_pt * PT, Y(b_bar) + lw)

num_h <- 0.74 * num_pt * PT
pad   <- 1.2 * PT
hits  <- function(b) any(vapply(obst, function(o)
  b[1] < o[2] + pad && b[2] > o[1] - pad && b[3] < o[4] + pad && b[4] > o[3] - pad, logical(1)))
sup$hj <- sup$vj <- sup$lx <- sup$ly <- NA_real_; sup$where <- NA_character_
ord <- order(-sup$y)
skipped <- character(0)
for (i in ord) {
  xn <- X(sup$x[i]); yn <- Y(sup$y[i]); w <- sup$w[i]
  is_root <- sup$node[i] == sup$parent[i]
  xp <- if (is_root) -Inf else X(par_x[match(sup$node[i], d$node)])
  cand <- list()
  if (is_root) cand[["left"]] <- c(xn - gx - w, xn - gx, yn - num_h / 2, yn + num_h / 2)
  cand[["above"]] <- c(xn - gx - w, xn - gx, yn + gy, yn + gy + num_h)
  cand[["below"]] <- c(xn - gx - w, xn - gx, yn - gy - num_h, yn - gy)
  for (k in 1:40) {
    dx <- k * PT
    if (xn - gx - dx < xp + 2 * PT) break
    cand[[paste0("above-", k)]] <- c(xn - gx - dx - w, xn - gx - dx, yn + gy, yn + gy + num_h)
    cand[[paste0("below-", k)]] <- c(xn - gx - dx - w, xn - gx - dx, yn - gy - num_h, yn - gy)
  }
  cand[["right"]] <- c(xn + gx, xn + gx + w, yn - num_h / 2, yn + num_h / 2)
  cand[["right-above"]] <- c(xn + gx, xn + gx + w, yn + gy, yn + gy + num_h)
  cand[["right-below"]] <- c(xn + gx, xn + gx + w, yn - gy - num_h, yn - gy)
  ok <- names(cand)[!vapply(cand, hits, logical(1))]
  if (!length(ok)) {
    pad0 <- pad; pad <- 0.3 * PT
    ok <- names(cand)[!vapply(cand, hits, logical(1))]
    pad <- pad0
  }
  if (!length(ok)) {
    skipped <<- c(skipped, sprintf("%s (node %d)", sup$txt[i], sup$node[i]))
    message("no free position for support value ", sup$txt[i], " at node ", sup$node[i], " x=", round(xn,3), " y=", round(yn,3), " parent x=", round(xp,3), "; left out"); next
  }
  b <- cand[[ok[1]]]
  sup$where[i] <- ok[1]
  sup$lx[i] <- b[2]; sup$ly[i] <- b[3]
  add_box(b[1], b[2], b[3], b[4])
}
sup$x_lab <- b_xlo + sup$lx / s
sup$y_lab <- b_ylo + sup$ly / t

pb <- pb0 +
  geom_text(data = sup, aes(x = x_lab, y = y_lab, label = txt), hjust = 1, vjust = 0,
            size = pt2mm(num_pt), family = "inter", colour = "grey30", inherit.aes = FALSE) +
  geom_tippoint(aes(fill = fillg, shape = role), size = 2.4, stroke = 0.3, colour = "grey15") +
  geom_text(data = runs, aes(x = x + (g_tip + off) / s, y = y, label = text,
                             fontface = ifelse(italic, "italic", "plain")),
            hjust = 0, size = pt2mm(tip_pt), family = "inter", inherit.aes = FALSE) +
  annotate("segment", x = 0, xend = 0.2, y = b_bar, yend = b_bar, linewidth = 0.3) +
  annotate("text", x = 0.1, y = b_bar - 0.02 / t, label = "0.2", vjust = 1,
           size = pt2mm(num_pt), family = "inter") +
  scale_fill_manual(values = fill_vals, guide = "none") +
  scale_shape_manual(values = shape_vals, guide = "none") +
  scale_x_continuous(limits = c(b_xlo, b_xhi), expand = c(0, 0)) +
  scale_y_continuous(limits = c(b_ylo, b_yhi), expand = c(0, 0)) +
  coord_cartesian(clip = "off")

p <- assemble(pb)
dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
png_path <- file.path(FIG_OUT, "FigureS4.png")
ggplot2::ggsave(png_path, p, width = fig_w, height = fig_h, units = "in", dpi = 300, bg = "white")
cat(sprintf("wrote %s (%.2f x %.2f in)\n", png_path, fig_w, fig_h))
cat(sprintf("panel B: %.2f x %.2f in, %.2f in per substitution/site\n", Wp, pb_h, s))
cat("cohort Fe-ADH:", length(coh), "sequences in", length(unique(mag_of(coh))), "MAGs; clade:",
    length(clade_tips), "tips,", sum(clade_tips %in% coh), "cohort\n")
cat("support values (node: value, position):\n")
print(sup[order(-sup$y), c("node", "txt", "where")], row.names = FALSE)
