root <- Sys.getenv("LEHEN_ROOT", ".")
source("figures/shared/figure_style.R")
lehen_figure_init()
library(ggplot2)

pool <- read.delim(file.path(root, "3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm",
                             "mtaB_pool_4asm_id95_T1-0003A/mtaB_pool_by_carrier.tsv"),
                   skip = 3, header = FALSE, check.names = FALSE)
names(pool) <- c("carrier", "CoPM_T1", "CoPM_T2", "CoPM_T3", "CoPM_T4", "T1", "T2", "T3", "T4")
pool <- pool[pool$carrier != "ALL", ]

pal <- read.delim("figures/shared/guild_palette.tsv")
hex <- function(guild, col = "hex") paste0("#", pal[pal$guild == guild, col])

carriers <- c(
  "Methanosarcina mazei"             = "mazei",
  "DTU008 (Methanomassiliicoccales)" = "DTU008",
  "Methanomassiliicoccus"            = "Mmc",
  "Moorella sp003116935"             = "Moorella",
  "Clostridium_B"                    = "ClosB",
  "Anaerovirgula formicacetica"      = "Anaero")
pool$group <- ifelse(pool$carrier %in% names(carriers), carriers[pool$carrier], "other")
tp <- c("T1", "T2", "T3", "T4")
long <- do.call(rbind, lapply(tp, function(t) data.frame(tp = t, group = pool$group, share = pool[[paste0("CoPM_", t)]])))
long <- aggregate(share ~ tp + group, long, sum)

lvl <- c("mazei", "DTU008", "Mmc", "Moorella", "ClosB", "Anaero", "other")
long$group <- factor(long$group, levels = rev(lvl))
fill <- c(mazei = hex("Versatile methanogen"),
          DTU008 = hex("Methylotrophic methanogen"), Mmc = hex("Methylotrophic methanogen", "hex_light"),
          Moorella = hex("Homoacetogen", "hex_dark"), ClosB = hex("Homoacetogen"),
          Anaero = hex("Homoacetogen", "hex_light"), other = hex("Unassigned"))
labs_leg <- expression(mazei    = italic("M. mazei") * vphantom("Mp"),
                       DTU008   = "DTU008" * vphantom("Mp"),
                       Mmc      = italic("Methanomassiliicoccus") * vphantom("Mp"),
                       Moorella = italic("Moorella") ~ "sp003116935" * vphantom("Mp"),
                       ClosB    = italic("Clostridium_B") * vphantom("Mp"),
                       Anaero   = italic("A. formicacetica") * vphantom("Mp"),
                       other    = "Other" * vphantom("Mp"))

ylab <- c(T1 = "T1  Jan 2020", T2 = "T2  Jul 2020", T3 = "T3  Oct 2023", T4 = "T4  Mar 2024")
long$tp <- factor(long$tp, levels = rev(tp))
tot <- data.frame(tp = factor(tp, levels = rev(tp)),
                  copm = unname(colSums(pool[, paste0("CoPM_", tp)])))
tot$lab <- ifelse(tot$copm < 100, sprintf("%.1f", tot$copm), sprintf("%.0f", tot$copm))

p_F3b <- ggplot(long, aes(x = share, y = tp, fill = group)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  geom_text(data = tot, aes(x = copm + 8, y = tp, label = lab), inherit.aes = FALSE,
            hjust = 0, size = 3.2, family = "inter") +
  scale_fill_manual(values = fill, breaks = lvl, labels = labs_leg, name = NULL) +
  scale_x_continuous(breaks = seq(0, 700, 100), labels = scales::label_comma(), expand = c(0, 0)) +
  scale_y_discrete(labels = ylab) +
  coord_cartesian(xlim = c(0, 720), clip = "off") +
  labs(x = expression(italic("mtaB")~"coverage (CoPM)"), y = NULL) +
  theme(legend.position = "top", legend.justification = "left", legend.location = "plot",
        legend.text = element_text(size = 9),
        legend.key.size = grid::unit(3.5, "mm"), legend.key.spacing.x = grid::unit(2.5, "mm"),
        legend.margin = margin(0, 0, 2, 0), legend.box.spacing = grid::unit(2, "mm"),
        axis.text = element_text(size = 9), axis.title.x = element_text(size = 10),
        axis.ticks.y = element_blank(), panel.border = element_blank(),
        axis.line.x = element_line(linewidth = 0.351),
        plot.margin = margin(4, 12, 4, 4)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

F3B_W <- 6.3
F3B_H <- 2.45


