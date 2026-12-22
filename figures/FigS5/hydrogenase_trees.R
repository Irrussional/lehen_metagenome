# Figure S5. Maximum-likelihood trees of the [NiFe] group 4d (Mbh) and group 3d large subunits.
# (A) group 4d: 33 HydDB references and the seven Synergistota MAG subunits, rooted on the group 4e (Ech) large
# subunits of the cohort; (B) group 3d: the clade holding the eight Synergistota MAG subunits, from a tree of
# 174 HydDB references rooted on the group 3c subunits of the cohort. Filled circles: UFBoot >= 95 %.
# Inputs: 14_hydrogenase_analysis/trees/nife4d.contree, nife3d.contree. Run from the repository root.

suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggplot2); library(dplyr); library(stringr); library(patchwork)
})
source("figures/shared/figure_style.R"); lehen_figure_init()
WORK <- "14_hydrogenase_analysis"

SYN_GENERA <- c("Aminobacterium", "Anaerobaculum", "Aminiphilus", "Aminomonas", "Dethiosulfovibrio",
                "Pyramidobacter", "Thermovirga", "Synergistes", "Thermanaerovibrio", "Cloacibacillus")
ROUTE <- c(`4d` = "#4e79a7", `3d` = "#c08a5b")

mag_lab <- function(x) {
  x <- str_remove(str_remove(x, "^Q_"), "_(3d|4d)$")
  copy2 <- str_detect(x, "_copy2"); x <- str_remove(x, "_copy2")
  lab <- case_when(str_starts(x, "UBA1876") ~ '"UBA1876 sp003446665"',
                   x == "Thermovirga_lienii" ~ 'italic("Thermovirga lienii")',
                   TRUE ~ paste0('italic("', str_extract(x, "^[A-Za-z]+"), '")~"', str_remove(x, "^[A-Za-z]+_"), '"'))
  if_else(copy2, paste0(lab, '~"(copy 2)"'), lab)
}
tip_table <- function(tr) {
  tibble(label = tr$tip.label) %>%
    mutate(kind = case_when(str_starts(label, "Q_") ~ "mag", str_starts(label, "O_") ~ "out", TRUE ~ "ref"),
           genus = str_match(label, "^R_([A-Za-z]+)_")[, 2],
           synref = kind == "ref" & genus %in% SYN_GENERA, is_mag = kind == "mag", is_out = kind == "out",
           show = case_when(kind == "mag" ~ mag_lab(label),
                            synref ~ paste0('italic("', str_replace_all(str_remove(str_remove(label, "^R_"), "_WP_.*$"), "_", " "), '")'),
                            TRUE ~ NA_character_))
}

tree_panel <- function(file, g, sub = FALSE, xmax_mult = 1.9) {
  tr <- read.tree(file.path(WORK, "trees", file))
  tr <- root(tr, grep("^O_", tr$tip.label, value = TRUE), resolve.root = TRUE)
  if (sub) tr <- extract.clade(tr, getMRCA(tr, grep("^Q_", tr$tip.label, value = TRUE)))
  tr <- ladderize(tr, right = TRUE)
  tt <- tip_table(tr)
  if (sub) tt <- tt %>% mutate(synref = kind == "ref",
                               show = if_else(kind == "ref", paste0('italic("', str_replace_all(str_remove(str_remove(label, "^R_"), "_WP_.*$"), "_", " "), '")'), show))
  p <- ggtree(tr, linewidth = 0.25, colour = "#5b6068")
  sup <- suppressWarnings(as.numeric(p$data$label)); sup[p$data$isTip] <- NA
  nd <- p$data[which(sup >= 95), ]
  q <- grep("^Q_", tr$tip.label, value = TRUE)
  key <- unique(c(getMRCA(tr, q), getMRCA(tr, setdiff(q, grep("Aminithiophilus|copy2", q, value = TRUE)))))
  kl <- p$data %>% filter(node %in% key) %>% mutate(lab = label)
  p <- p %<+% tt +
    geom_point(data = nd, aes(x, y), size = 0.55, colour = "#2b2e33") +
    geom_text(data = kl, aes(x, y, label = lab), size = 2.8, family = "inter", hjust = 1.15, vjust = -0.5,
              colour = "#2b2e33") +
    geom_tippoint(aes(subset = is_mag), colour = ROUTE[[g]], size = 1.6) +
    geom_tippoint(aes(subset = is_out), colour = "#9aa0a6", size = 0.9, shape = 1) +
    geom_tiplab(aes(subset = is_mag, label = show), parse = TRUE, colour = ROUTE[[g]], size = 2.8,
                family = "inter", offset = 0.02) +
    geom_tiplab(aes(subset = synref, label = show), parse = TRUE, colour = "#3f4348", size = 2.8,
                family = "inter", offset = 0.02) +
    geom_treescale(x = 0, y = 0, width = if (sub) 0.2 else 0.5, fontsize = 2.8, linesize = 0.3,
                   family = "inter", offset = 0.35) +
    xlim(-max(p$data$x) * 0.08, max(p$data$x) * xmax_mult) +
    { if (!sub) {
        cl <- list(
          c("^O_", "Group 4e (Ech) of the cohort"))
        lapply(cl, function(k) geom_cladelab(node = getMRCA(tr, grep(k[1], tr$tip.label, value = TRUE)),
                                             label = k[2], fontsize = 2.8, family = "inter", offset = 0.1,
                                             barsize = 0.3, barcolour = "#5b6068", textcolour = "#3f4348",
                                             angle = 0, hjust = 0, offset.text = 0.05))
      } } +
    theme_void(base_family = "inter") +
    lehen_frame()
  p
}

a <- tree_panel("nife4d.contree", "4d", xmax_mult = 3.5)
b <- tree_panel("nife3d.contree", "3d", sub = TRUE, xmax_mult = 4.7)
fig <- (a | b) + plot_layout(widths = c(0.93, 1.07)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "inter"))
FIG_W_MM <- 160; FIG_H_MM <- 200
fig <- lehen_9pt(fig)
showtext::showtext_opts(dpi = 300)
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
png_path <- file.path(FIG_OUT, "FigureS5.png")
ggplot2::ggsave(png_path, fig, width = FIG_W_MM / LEHEN_MM, height = FIG_H_MM / LEHEN_MM, units = "in", dpi = 300, bg = "white")
