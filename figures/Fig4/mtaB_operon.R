#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr); library(tidyr); library(purrr)
  library(tibble); library(ggplot2); library(gggenes); library(patchwork)
})

source("figures/shared/figure_style.R"); lehen_figure_init()

WORK <- file.path(Sys.getenv("LEHEN_ROOT", "."), "1_AZA_new/13_methanol_genomic_context")
GENE_WINDOW <- 10L
GAP         <- 1500
METHYL_CATS <- c("MtbA", "MttC_MtbC", "MeAmMT")
KEEP_CATS   <- c("MtaB", "MtaC", "MtaA", "MTII_bac")

load_pair <- function(annot_f, raw_f) {
  a <- read_tsv(file.path(WORK, annot_f), show_col_types = FALSE)
  r <- read_tsv(file.path(WORK, raw_f),   show_col_types = FALSE)
  a %>% left_join(r %>% select(gene_id, start, end, strand),
                  by = "gene_id", suffix = c("", ".raw")) %>%
    mutate(start  = coalesce(start,  start.raw),
           end    = coalesce(end,    end.raw),
           strand = coalesce(strand, strand.raw)) %>%
    select(-ends_with(".raw"))
}
df_all <- bind_rows(
  load_pair("operon_annotation_table.tsv", "operon_genes_raw.tsv"),
  load_pair("operon_annotation_new.tsv",   "operon_genes_new.tsv")
)

lmap <- c(MS = "M. mazei", DTU008 = "DTU008",
          MRL = "Moorella sp003116935", CLB = "Clostridium_B",
          CLW = "Anaerovirgula form.",
          Methanomassiliicoccus = "Methanomassiliicoccus",
          Acetobacterium = "Acetobacterium", JAAYFZ01 = "JAAYFZ01")
df_all <- df_all %>% mutate(organism = coalesce(lmap[short_name], short_name)) %>%
  filter(!organism %in% c("JAAYFZ01", "Acetobacterium")) %>%
  filter(abs(gene_position) <= GENE_WINDOW)

focal_info <- df_all %>% filter(gene_position == 0) %>% select(locus_id, focal_strand = strand)
df_all <- df_all %>%
  left_join(focal_info, by = "locus_id") %>%
  group_by(locus_id) %>%
  mutate(locus_min = min(start), locus_max = max(end),
         rel_start = if_else(focal_strand == "+", start - locus_min, locus_max - end),
         rel_end   = if_else(focal_strand == "+", end   - locus_min, locus_max - start),
         forward   = if_else(focal_strand == "+", strand == "+", strand == "-")) %>%
  ungroup()

classify_gene <- function(ko, gene, desc) {
  ko   <- ifelse(is.na(ko),   "", ko)
  gene <- ifelse(is.na(gene), "", toupper(gene))
  desc <- ifelse(is.na(desc), "", desc)
  if (ko == "K04480" || gene == "MTAB") return("MtaB")
  if (ko == "K14081" || gene %in% c("MTAC","MTGC") || str_detect(desc, "DSY3155")) return("MtaC")
  if (gene == "MTAA" && str_detect(desc, "MtaA")) return("MtaA")
  if (ko == "K14080" || gene == "MTAA") return("MtaA")
  if (gene == "MTQA" || str_detect(desc, "tetrahydrofolate methyltransferase")) return("MTII_bac")
  return("other")
}
df_all <- df_all %>% rowwise() %>%
  mutate(category = classify_gene(dram_ko, blast_gene_name, blast_description)) %>% ungroup() %>%
  mutate(category = if_else(category %in% KEEP_CATS, category, "other"))

sat <- read_tsv(file.path(WORK, "operon_satellites_new.tsv"), show_col_types = FALSE) %>%
  filter(!category %in% METHYL_CATS, !organism %in% c("JAAYFZ01", "Acetobacterium")) %>%
  mutate(category = if_else(category %in% KEEP_CATS, category, "other")) %>%
  group_by(organism, segment) %>%
  mutate(seg_min   = min(start),
         rel_start = start - seg_min,
         rel_end   = end   - seg_min,
         forward   = strand == "+",
         unit_id   = paste0(organism, "_", segment)) %>%
  ungroup()

genes <- bind_rows(
  df_all %>% transmute(unit_id = locus_id, organism, category, rel_start, rel_end, forward, gene_id),
  sat    %>% transmute(unit_id, organism, category, rel_start, rel_end, forward, gene_id)
)

orf_map <- tribble(
  ~unit_id, ~drawn, ~cat_s6,    ~mag_orf,
  "L1",   51L, "MtaB",     "8",
  "L1",   52L, "MtaC",     "9",
  "L1",   56L, "MtaA",     "13",
  "L2",    2L, "MtaA",     "2",
  "L3",   16L, "MtaA",     "3",
  "L3",   17L, "MtaB",     "2",
  "L3",   18L, "MtaC",     "1",
  "L4",   30L, "MtaC",     "2",
  "L4",   31L, "MtaB",     "3",
  "L5",    4L, "MtaA",     "4",
  "L6",  115L, "MtaA",     "28",
  "L7",  616L, "MtaC",     "678",
  "L7",  617L, "MtaB",     "677",
  "L8",   37L, "MtaB",     "213",
  "L8",   38L, "MtaC",     "214",
  "L9",   15L, "MtaB",     "68",
  "L9",   16L, "MtaC",     "67",
  "L9",   17L, "MTII_bac", "66",
  "L10",   4L, "MTII_bac", "2",
  "L10",   7L, "MtaC",     "5",
  "L10",   8L, "MtaB",     "6",
  "L11",  24L, "MTII_bac", "38",
  "L11",  25L, "MtaB",     "37",
  "L11",  27L, "MtaC",     "35",
  "L12",   3L, "MtaB",     "3",
  "Methanomassiliicoccus_seg1", 1L, "MtaC", "1"
)
contig_map <- c(
  L1 = "NODE_249", L2 = "NODE_3168", L3 = "NODE_1507", L4 = "NODE_298", L5 = "NODE_1518",
  L6 = "NODE_1",   L7 = "NODE_1",    L8 = "NODE_4",
  L9 = "k141_23491", L10 = "k141_29434", L11 = "NODE_222",
  L12 = "k141_24824", Methanomassiliicoccus_seg1 = "k141_8388"
)

genes <- genes %>% mutate(drawn = as.integer(sub(".*_", "", gene_id))) %>%
  left_join(orf_map, by = c("unit_id", "drawn")) %>%
  mutate(tag = if_else(is.na(mag_orf), NA_character_,
                       paste0(contig_map[unit_id], "_", mag_orf)))

clip_bounds <- genes %>% filter(category %in% KEEP_CATS) %>%
  group_by(unit_id) %>%
  summarise(clip_left = min(rel_start), clip_right = max(rel_end), .groups = "drop")
genes <- genes %>%
  left_join(clip_bounds, by = "unit_id") %>%
  filter(rel_end >= clip_left & rel_start <= clip_right) %>%
  mutate(rel_start = rel_start - clip_left, rel_end = rel_end - clip_left) %>%
  select(-clip_left, -clip_right)

ord_tbl <- tribble(
  ~unit_id, ~ord,
  "L1",  1, "L4", 2, "L3", 3, "L2", 4, "L5", 5,
  "L6",  1, "L7", 2, "L8", 3,
  "L9",  1,
  "L10", 1,
  "L11", 1,
  "L12", 1, "Methanomassiliicoccus_seg1", 2
)
units <- genes %>%
  group_by(unit_id) %>%
  summarise(organism = first(organism), width = max(rel_end), .groups = "drop") %>%
  left_join(ord_tbl, by = "unit_id") %>%
  arrange(organism, ord) %>%
  mutate(track = ord, offset = 0)

genes <- genes %>%
  left_join(units %>% select(unit_id, track, offset), by = "unit_id") %>%
  mutate(x = rel_start + offset, xend = rel_end + offset, y = -track)

backbone <- genes %>% group_by(unit_id, organism, y) %>%
  summarise(x = min(x) - 400, xend = max(xend) + 400, .groups = "drop")

stopifnot(all(!is.na(genes$tag[genes$category != "other"])),
          all(genes$cat_s6[genes$category != "other"] == genes$category[genes$category != "other"]),
          nrow(filter(genes, category != "other")) == nrow(orf_map))

NAME_IT  <- c(MtaB = "mtaB", MtaC = "mtaC", MtaA = "mtaA")
lab_gene <- genes %>% filter(category %in% names(NAME_IT)) %>%
  mutate(xm = (x + xend)/2, name = NAME_IT[category])
lab_role <- genes %>% filter(category == "MTII_bac") %>%
  mutate(xm = (x + xend)/2, name = "MT-II")
ARROWHEAD_MM <- 1.7
BP_PER_MM    <- 144
Y_PER_MM     <- 0.105
TAG_DROP_Y   <- 0.30 + 1.0 * Y_PER_MM

lab_tag  <- genes %>% filter(!is.na(tag)) %>%
  mutate(head_bp = pmin(ARROWHEAD_MM * BP_PER_MM, abs(xend - x)),
         xm = (x + xend)/2 + if_else(forward, -1, 1) * head_bp/2)

row_lab <- genes %>%
  group_by(organism, unit_id, y) %>% summarise(.groups = "drop") %>%
  mutate(locus = if_else(str_detect(unit_id, "^L[0-9]+$"), unit_id, "L12"),
         contig = contig_map[unit_id])

COL_L <- c("M. mazei", "Clostridium_B", "Anaerovirgula form.")
COL_R <- c("Moorella sp003116935", "DTU008", "Methanomassiliicoccus")
org_order <- c(COL_L, COL_R)
org_sp <- c(
  "M. mazei"              = 'italic("Methanosarcina mazei")',
  "Moorella sp003116935"  = 'italic("Moorella")~"sp003116935"',
  "DTU008"                = '"DTU008"',
  "Clostridium_B"         = 'italic("Clostridium_B")',
  "Anaerovirgula form."   = 'italic("Anaerovirgula formicacetica")',
  "Methanomassiliicoccus" = 'italic("Methanomassiliicoccus")'
)
org_fam <- c(
  "M. mazei" = "Methanosarcinaceae", "Moorella sp003116935" = "Moorellaceae",
  "DTU008" = "Methanomassiliicoccaceae", "Clostridium_B" = "Clostridiaceae",
  "Anaerovirgula form." = "Natronincolaceae", "Methanomassiliicoccus" = "Methanomassiliicoccaceae"
)
for (d in c("genes", "backbone", "lab_tag", "row_lab"))
  assign(d, within(get(d), organism <- factor(organism, levels = org_order)))
org_labels <- tibble(organism = factor(org_order, levels = org_order),
                     label = org_sp[org_order], fam = org_fam[org_order])

pal <- c(MtaA = "#2F5F8A", MtaB = "#B0392E", MtaC = "#C8A030", MTII_bac = "#7FA8CC", other = "#C8CDD0")
pal_lab <- c(MtaA = "MtaA (MT-II, archaeal)", MtaB = "MtaB (MT-I)", MtaC = "MtaC (CoP)",
             MTII_bac = "AcsE/MtqA family (MT-II, bacterial)", other = "Other")
present_cats <- genes %>% filter(category != "other") %>% pull(category) %>% unique()
brks <- c(intersect(names(pal), present_cats), "other")

GUT <- 5000
LEG_TOP <- 0; A_TOP <- 10.3; A_BOT <- 18.3; B_TOP <- 11.4; B_BOT <- 10   # pt: legend and panel-tag spacing
L_INSET_BP <- 490
TITLE_DY <- 0.80; EXP_TOP <- 0.555; EXP_BOT <- 0.515   # 4 mm clear of the dotted box on every side

col_plot <- function(orgs, with_scale_bar, tag = NULL) {
  g  <- genes    %>% filter(organism %in% orgs) %>% droplevels()
  bb <- backbone %>% filter(organism %in% orgs) %>% droplevels()
  lt <- lab_tag  %>% filter(organism %in% orgs) %>% droplevels()
  rl <- row_lab  %>% filter(organism %in% orgs) %>% droplevels()
  ol <- org_labels %>% filter(organism %in% orgs) %>% droplevels()
  xmax <- max(bb$xend) + 650

  p <- ggplot() +
    geom_segment(data = bb, aes(x = x, xend = xend, y = y, yend = y),
                 colour = "#8a9099", linewidth = 0.35) +
    geom_gene_arrow(data = g,
                    aes(xmin = x, xmax = xend, y = y, forward = forward, fill = category),
                    arrowhead_height = unit(3.2, "mm"), arrow_body_height = unit(3.2, "mm"),
                    arrowhead_width = unit(1.7, "mm"), linewidth = 0.25, colour = "#3f4348") +
    geom_text(data = lt, aes(x = xm, y = y - TAG_DROP_Y, label = mag_orf),
              size = 2.8, family = "inter", colour = "grey25") +
    geom_text(data = rl, aes(x = -GUT + L_INSET_BP, y = y, label = locus),
              size = 2.8, family = "inter", colour = "grey35", hjust = 0) +
    geom_text(data = rl, aes(x = -GUT + L_INSET_BP + 960, y = y, label = contig),
              size = 2.8, family = "inter", colour = "grey35", hjust = 0) +
    geom_text(data = ol, aes(x = -GUT + 1250, y = -1 + TITLE_DY, label = label), parse = TRUE,
              hjust = 0, vjust = 0.5, size = 3.2, family = "inter")

  if (!is.null(tag)) {
    tg <- tibble(organism = factor(orgs[1], levels = levels(g$organism)), label = tag)
    p <- p + geom_text(data = tg, aes(x = -GUT + 60, y = Inf, label = label),
                       hjust = 0, vjust = 1.05, size = 4.2, family = "inter",
                       fontface = "bold", colour = "black")
  }

  if (with_scale_bar) {
    sb_org <- factor(tail(orgs, 1), levels = levels(g$organism))
    bar <- grid::gTree(children = grid::gList(
      grid::segmentsGrob(x0 = 0, x1 = 1, y0 = unit(-2.5, "mm"), y1 = unit(-2.5, "mm"),
                         gp = grid::gpar(lwd = 0.7 * .pt, lineend = "butt", col = "black")),
      grid::textGrob("1 kb", x = unit(-1.5, "mm"), y = unit(-2.5, "mm"), hjust = 1,
                     gp = grid::gpar(fontfamily = "inter", fontsize = 9, col = "black"))))
    p <- p + layer(data = tibble(organism = sb_org), stat = "identity", position = "identity",
                   geom = ggplot2:::GeomCustomAnn, inherit.aes = FALSE,
                   params = list(grob = bar, xmin = xmax - 650 - 1000, xmax = xmax - 650,
                                 ymin = -Inf, ymax = -Inf))
  }

  p +
    facet_grid(rows = vars(organism), scales = "free_y", space = "free_y") +
    scale_fill_manual(values = pal, breaks = brks, labels = pal_lab[brks],
                      limits = names(pal), drop = FALSE, name = NULL) +
    scale_x_continuous(limits = c(-GUT, xmax), expand = expansion(add = c(0, 0))) +
    scale_y_continuous(expand = expansion(add = c(EXP_BOT, EXP_TOP))) +
    labs(x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_lehen() +
    theme(
      panel.border     = element_rect(fill = NA, colour = "grey45", linewidth = 0.3, linetype = "dotted"),
      axis.line        = element_blank(),
      strip.background = element_blank(), strip.text = element_blank(),
      panel.spacing    = unit(2.0, "mm"),
      axis.text        = element_blank(), axis.ticks = element_blank(),
      legend.position  = "none",
      plot.margin      = margin(2, 3, if (with_scale_bar) 16 else 2, 3)
    )
}

p_l <- col_plot(COL_L, with_scale_bar = FALSE) +
  labs(tag = "A") + theme(plot.tag.location = "margin", plot.tag.position = "topleft",
                          plot.tag = element_text(family = "inter", size = 9, hjust = 0, vjust = 1))
p_r <- col_plot(COL_R, with_scale_bar = TRUE)

w_l <- GUT + max(filter(backbone, organism %in% COL_L)$xend) + 650
w_r <- GUT + max(filter(backbone, organism %in% COL_R)$xend) + 650

cols <- (p_l | p_r) + patchwork::plot_layout(widths = c(w_l, w_r))

leg_df <- tibble(
  fill  = brks,
  label = unname(pal_lab[brks]),
  x     = c(0.05, 1.82, 2.95, 0.05, 2.62)[seq_along(brks)],
  row   = c(1, 1, 1, 0, 0)[seq_along(brks)]
)
p_leg <- ggplot(leg_df) +
  geom_rect(aes(xmin = x, xmax = x + 0.135, ymin = row + 0.42, ymax = row + 0.58, fill = fill),
            colour = "#3f4348", linewidth = 0.25) +
  geom_text(aes(x = x + 0.21, y = row + 0.5, label = label),
            hjust = 0, size = 2.9, family = "inter", colour = "black") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(limits = c(0, 6.1), expand = expansion(0)) +
  scale_y_continuous(limits = c(0.2, 1.8), expand = expansion(0)) +
  theme_void() + theme(plot.margin = margin(LEG_TOP, 3, 0, 3))

p_A <- cols / p_leg +
  patchwork::plot_layout(heights = c(1, 0.115)) +
  patchwork::plot_annotation(theme = lehen_frame(margin = c(A_TOP, 8, A_BOT, 6)))

register_inter_bold <- function(bold_ttf = Sys.getenv("INTER_BOLD", file.path(FIG_OUT, "fonts", "Inter-Bold-static.ttf"))) {
  fdir <- file.path(Sys.getenv("LOCALAPPDATA"), "Microsoft", "Windows", "Fonts")
  reg  <- file.path(fdir, "Inter-VariableFont_opsz,wght.ttf")
  ital <- file.path(fdir, "Inter-Italic-VariableFont_opsz,wght.ttf")
  if (!file.exists(bold_ttf)) {
    dir.create(dirname(bold_ttf), showWarnings = FALSE, recursive = TRUE)
    system2("python", c("-m", "fontTools.varLib.instancer", shQuote(reg), "wght=700", "opsz=14",
                        "-o", shQuote(bold_ttf)))
  }
  stopifnot(file.exists(reg), file.exists(ital), file.exists(bold_ttf))
  sysfonts::font_add("inter", regular = reg, italic = ital, bold = bold_ttf)
  showtext::showtext_auto()
}

register_inter_bold()
envB <- new.env()
sys.source("figures/Fig4/mtaB_pool.R", envir = envB)
p_b <- envB$p_F3b + lehen_frame(margin = c(B_TOP, 8, B_BOT, 6)) +
  labs(tag = "B") +
  theme(plot.tag = element_text(family = "inter", face = "bold", size = 12),
        plot.tag.location = "margin", plot.tag.position = "topleft")

FIG_W <- 6.3
H_A   <- 5.15
H_GAP <- 0.06
H_B   <- 2.45

fig <- patchwork::wrap_elements(full = p_A) /
       patchwork::plot_spacer() /
       patchwork::free(p_b) +
  patchwork::plot_layout(heights = c(H_A, H_GAP, H_B))

dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
showtext::showtext_opts(dpi = 300)
png_fig <- file.path(FIG_OUT, "Figure4.png")
p_A <- lehen_9pt(p_A); p_b <- lehen_9pt(p_b); fig <- lehen_9pt(fig)
ggplot2::ggsave(tempfile(fileext = ".png"), p_A, width = FIG_W, height = H_A, units = "in", dpi = 300)
ggplot2::ggsave(tempfile(fileext = ".png"), p_b, width = FIG_W, height = H_B, units = "in", dpi = 300)
ggplot2::ggsave(png_fig, fig, width = FIG_W, height = H_A + H_GAP + H_B, units = "in", dpi = 300)

cat(sprintf("Wrote %s (%.2f x %.2f in)\n", png_fig, FIG_W, H_A + H_GAP + H_B))
cat(sprintf("Rows: left %d, right %d | genes drawn: %d | labelled: %d | bp per in: %.0f\n",
            nrow(distinct(filter(genes, organism %in% COL_L), organism, y)),
            nrow(distinct(filter(genes, organism %in% COL_R), organism, y)),
            nrow(genes), sum(!is.na(genes$tag)), (w_l + w_r) / FIG_W))
