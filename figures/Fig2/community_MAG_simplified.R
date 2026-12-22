source("figures/shared/community_style.R")

BAR_W <- 0.85
FIG_H <- 1027/300

out_dir <- FIG_OUT
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

NAMED <- c("JAAYAC01", "Methanobacterium formicicum", "Methanobacterium sp000499765", "UBA117",
           "Methanobacterium_D sp030017655", "Methanosarcina mazei",
           "Moorella sp003116935", "Clostridium_B", "Anaerovirgula formicacetica",
           "Thermodesulfomicrobium sp003530935", "Acetomicrobium sp002385485")
REST  <- c("Methylotrophic methanogen" = "Methanomassiliicoccales",
           "Homoacetogen"              = "Other homoacetogens",
           "No guild assigned"         = "No guild assigned",
           "Sulfate/sulfur respirer"   = "Other sulfate or sulfur respirers",
           "Fermenter"                 = "Other fermenters")
N_REST <- c(2, 3, 2, 5, 26)
BAND   <- "Not recruited by the analysed MAGs"

pal <- read_palette()
mag <- read_mag()
stopifnot(n_distinct(mag$taxon) == 49)
ra  <- read_tsv(file.path(RA_DIR, "per_MAG_RA_49.tsv"),
                show_col_types=FALSE) %>%
  pivot_longer(c(T1c_RA, T2_RA, T3_RA, T4_RA), names_to="timepoint", values_to="RA") %>%
  transmute(taxon=display_name, timepoint=sub("_RA$", "", timepoint), RA)
chk <- inner_join(mag, ra, by=c("taxon", "timepoint"))
stopifnot(nrow(chk) == nrow(mag), all(abs(100*chk$frac - chk$RA) < 1e-9))

mag   <- mutate(mag, entry=if_else(taxon %in% NAMED, taxon, unname(REST[guild])))
n_mag <- mag %>% distinct(taxon, entry) %>% count(entry, name="n_MAGs")
stopifnot(!anyNA(mag$entry), all(NAMED %in% mag$taxon),
          all(n_mag$n_MAGs[match(REST, n_mag$entry)] == N_REST),
          identical(sort(unique(mag$taxon[mag$entry == REST[["Methylotrophic methanogen"]]])),
                    c("DTU008", "Methanomassiliicoccus")))

st  <- style_table(mag, pal, hatch=FALSE)
ent <- mag %>% distinct(entry, guild) %>%
  mutate(guild=factor(guild, levels=pal$guild), summed=!(entry %in% NAMED), k=match(entry, st$taxon)) %>%
  arrange(guild, summed, k) %>% group_by(guild) %>%
  mutate(i=row_number(), n=n(),
         colour=if (n[1] == 1) pal$hex[pal$guild == guild[1]]
                else colorRampPalette(c(pal$hex_dark[pal$guild == guild[1]],
                                        pal$hex_light[pal$guild == guild[1]]))(n[1])[i]) %>%
  ungroup() %>% mutate(guild=as.character(guild))
stopifnot(nrow(ent) == 16)
band_col <- pal$hex[pal$guild == "Unaccounted"]

v <- mag %>% group_by(entry, timepoint) %>% summarise(RA=100*sum(frac), .groups="drop") %>%
  pivot_wider(names_from=timepoint, values_from=RA) %>% left_join(n_mag, by="entry") %>%
  slice(match(ent$entry, entry))
band_ra <- 100 - colSums(v[TP_LEVELS])
v <- bind_rows(v, tibble(entry=BAND, !!!as.list(band_ra)))
stopifnot(all(abs(colSums(v[TP_LEVELS]) - 100) < 1e-9))
v %>% transmute(entry, n_MAGs, T1=sprintf("%.2f", T1c), T2=sprintf("%.2f", T2),
                T3=sprintf("%.2f", T3), T4=sprintf("%.2f", T4)) %>%
  write_tsv(file.path(out_dir, "Figure2_values.tsv"), na="")

lev <- c(BAND, rev(ent$entry))
d   <- v %>% select(entry, all_of(TP_LEVELS)) %>%
  pivot_longer(all_of(TP_LEVELS), names_to="timepoint", values_to="RA") %>%
  mutate(entry=factor(entry, levels=lev), timepoint=factor(timepoint, levels=TP_LEVELS), frac=RA/100)
stopifnot(!anyNA(d$entry), nrow(d) == 4*length(lev))

lab <- bind_rows(taxon_label(NAMED) %>% transmute(entry=taxon, pm=l1),
                 tibble(entry=c(unname(REST), BAND), pm=sprintf('"%s"', entry)))
fills  <- setNames(c(band_col, rev(ent$colour)), lev)
labels <- parse(text=lab$pm[match(lev, lab$entry)])

p <- ggplot(d, aes(x=timepoint, y=frac, fill=entry)) +
  geom_col(position="stack", width=BAR_W) +
  scale_fill_manual(values=fills, labels=labels, name=NULL) +
  scale_x_discrete(labels=TP_LAB, expand=expansion(add=0.5)) +
  scale_y_continuous(breaks=seq(0, 1, 0.25), labels=percent_format(accuracy=1), expand=c(0, 0)) +
  coord_cartesian(ylim=c(0, 1), clip="off") +
  labs(x=NULL, y="Relative abundance") +
  guides(fill=guide_legend(ncol=1, byrow=TRUE, override.aes=list(colour=NA))) +
  theme_classic(base_family=FAM, base_size=PT[["title"]], base_line_size=0.351) +
  theme(axis.text.x=element_text(size=PT[["method"]], lineheight=0.95, colour="black", margin=margin(t=3)),
        axis.text.y=element_text(size=PT[["axis"]], colour="black"),
        axis.title.y=element_text(size=PT[["title"]], margin=margin(r=4)),
        axis.line.x=element_blank(), axis.ticks.x=element_blank(),
        legend.position="right",
        legend.key.height=unit(0.4, "cm"), legend.key.width=unit(0.45, "cm"), legend.key.spacing.y=unit(1.2, "mm"),
        legend.text=element_text(size=PT[["item"]], hjust=0),
        legend.margin=margin(0, 0, 0, 0), legend.box.spacing=unit(0.12, "in"),
        plot.margin=margin(6, 4, 6, 2))

f <- file.path(out_dir, "Figure2.png")
ggsave(f, p, device=ragg::agg_png, width=FIG_W, height=FIG_H, units="in", dpi=PNG_DPI, bg="white")
cat(sprintf("wrote %s  %.2f x %.2f in; %d MAGs in %d key entries and the band\n",
            f, FIG_W, FIG_H, n_distinct(mag$taxon), nrow(ent)))
