# Figure S6. Loci of the [NiFe] group 4d (A) and group 3d (B) hydrogenases of the seven Synergistota MAGs, oriented so
# that the large subunit points right.
# Input: 14_hydrogenase_analysis/data/fig_loci.tsv, fig_contig_ends.tsv. Run from the root of the repository.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(gggenes); library(patchwork)
})

source("figures/shared/figure_style.R"); lehen_figure_init()
WORK <- "14_hydrogenase_analysis"

ORG <- c("Acetomicrobium sp002385485", "UBA1876 sp003446665", "Aminivibrio sp016756745",
         "Aminivibrio sp009929115", "Thermosynergistes sp001508935", "Thermovirga lienii",
         "Aminithiophilus sp016756725")
LAB <- c(
  "Acetomicrobium sp002385485"    = 'italic("Acetomicrobium")~"sp002385485"',
  "UBA1876 sp003446665"           = '"UBA1876 sp003446665"',
  "Aminivibrio sp016756745"       = 'italic("Aminivibrio")~"sp016756745"',
  "Aminivibrio sp009929115"       = 'italic("Aminivibrio")~"sp009929115"',
  "Thermosynergistes sp001508935" = 'italic("Thermosynergistes")~"sp001508935"',
  "Thermovirga lienii"            = 'italic("Thermovirga lienii")',
  "Aminithiophilus sp016756725"   = 'italic("Aminithiophilus")~"sp016756725"')

PAL <- c(large4d = "#4e79a7", mbh = "#A9C1DA", mrp = "#8A9A5B",
         large3d = "#c08a5b", hoxy = "#E6CBAE", fdh = "#8C7AA0",
         prot = "#6B6F75", other = "#DADDE0")
PAL_LAB <- c(large4d = 'paste("Mbh large subunit (group 4d; ", H[2], " to ferredoxin)")',
             mbh = '"Other Mbh subunits"', mrp = '"Mrp-type antiporter subunits"',
             large3d = 'paste("[NiFe] group 3d large subunit (\u2009", H[2], " to NAD(P)H and Fd)")',
             hoxy = '"Group 3d small subunit"', fdh = '"HydABC bifurcation module"',
             prot = '"Maturation protease (HycI type)"', other = '"Other"')

loci <- read_tsv(file.path(WORK, "data/fig_loci.tsv"), show_col_types = FALSE,
                 col_types = cols(locus = col_character(), copy = col_character(), forward = col_character())) %>%
  mutate(copy = replace_na(copy, ""), forward = forward == "True",
         category = case_when(category == "large" ~ paste0("large", locus), category == "hmod" ~ "mbh",
                              category == "small" ~ "hoxy", TRUE ~ category))
ends <- read_tsv(file.path(WORK, "data/fig_contig_ends.tsv"), show_col_types = FALSE,
                 col_types = cols(locus = col_character(), copy = col_character())) %>% mutate(copy = replace_na(copy, ""))

track_y <- function(d) {
  ROWS <- if (all(d$locus == "3d")) c(paste(ORG[1:5], ""), "Thermosynergistes sp001508935 2", paste(ORG[6:7], ""))
          else paste(ORG, "")
  d %>% mutate(key = paste(name, copy),
               key = if_else(key == "Thermosynergistes sp001508935 1", "Thermosynergistes sp001508935 ", key),
               y = -match(key, ROWS))
}

locus_plot <- function(g, legend = TRUE) {
  d <- loci %>% filter(locus == g) %>% track_y()
  e <- ends %>% filter(locus == g) %>% track_y() %>%
    left_join(distinct(d, name, copy, y2 = y), by = c("name", "copy"))
  bb <- d %>% group_by(name, copy, y) %>% summarise(x = min(x), xend = max(xend), .groups = "drop")
  ylab <- d %>% distinct(name, copy, y) %>%
    mutate(lab = if_else(copy == "2", paste0(LAB[name], '~"(copy 2)"'), LAB[name]))
  ggplot() +
    geom_segment(data = bb, aes(x = x / 1000, xend = xend / 1000, y = y, yend = y),
                 colour = "#8a9099", linewidth = 0.35) +
    geom_gene_arrow(data = d, aes(xmin = x / 1000, xmax = xend / 1000, y = y, forward = forward,
                                  fill = category),
                    arrowhead_height = unit(3.0, "mm"), arrow_body_height = unit(3.0, "mm"),
                    arrowhead_width = unit(1.4, "mm"), linewidth = 0.25, colour = "#3f4348",
                    show.legend = legend) +
    geom_segment(data = e, aes(x = x / 1000, xend = x / 1000, y = y2 - 0.32, yend = y2 + 0.32),
                 colour = "black", linewidth = 0.9) +
    scale_fill_manual(values = PAL, breaks = names(PAL_LAB), labels = parse(text = PAL_LAB), name = NULL,
                      drop = FALSE, limits = names(PAL_LAB)) +
    scale_y_continuous(breaks = ylab$y, labels = parse(text = ylab$lab),
                       expand = expansion(add = 0.45)) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
    labs(x = "Position (kb)", y = NULL) +
    theme_lehen() +
    theme(panel.border = element_blank(), axis.line.x = element_line(linewidth = 0.4),
          axis.ticks.y = element_blank(), axis.text.y = element_text(size = 9, hjust = 1),
          axis.text.x = element_text(size = 9), axis.title.x = element_text(size = 10),
          legend.position = "bottom", legend.location = "plot", legend.text = element_text(size = 9),
          legend.key.size = unit(0.35, "cm")) +
    guides(fill = if (legend) guide_legend(ncol = 2) else "none") +
    lehen_frame()
}

pa <- locus_plot("4d")
pb <- locus_plot("3d", legend = FALSE)

fig <- pa / pb + plot_layout(heights = c(7, 8), guides = "keep") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "inter"))

FIG_W_MM <- 160; FIG_H_MM <- 110
fig <- lehen_9pt(fig)
showtext::showtext_opts(dpi = 300)
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
png_path <- file.path(FIG_OUT, "FigureS6.png")
ggplot2::ggsave(png_path, fig, width = FIG_W_MM / LEHEN_MM, height = FIG_H_MM / LEHEN_MM, units = "in", dpi = 300, bg = "white")
