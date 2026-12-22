# Figure S8. Genus composition of the LESP-001A sump water by 16S rRNA gene V4 amplicon sequencing, drawn with
# the entries, guild order and colours of Figure 2 (read from figures/shared/community_style.R at run time).
# Genera excluded from the MAG cohort as probable contaminants (Pseudomonas, Stenotrophomonas, Sphingobium,
# Ralstonia, Halomonas) are removed and the remaining shares renormalised to 100 %.
# Inputs: 18_16S_amplicon_series/genus_series_LESP.tsv, guild_lookup.csv. Run from the repository root.

SERIES <- "18_16S_amplicon_series"

source("figures/shared/community_style.R")

NAMED <- c("JAAYAC01", "Methanobacterium formicicum", "Methanobacterium sp000499765", "UBA117",
           "Methanobacterium_D sp030017655", "Methanosarcina mazei",
           "Moorella sp003116935", "Clostridium_B", "Anaerovirgula formicacetica",
           "Thermodesulfomicrobium sp003530935", "Acetomicrobium sp002385485")
REST  <- c("Methylotrophic methanogen" = "Methanomassiliicoccales",
           "Homoacetogen"              = "Other homoacetogens",
           "No guild assigned"         = "No guild assigned",
           "Sulfate/sulfur respirer"   = "Other sulfate or sulfur respirers",
           "Fermenter"                 = "Other fermenters")

pal <- read_palette()
mag <- read_mag()
stopifnot(n_distinct(mag$taxon) == 49)
mag <- mutate(mag, entry = if_else(taxon %in% NAMED, taxon, unname(REST[guild])))
st  <- style_table(mag, pal, hatch = FALSE)
f2  <- mag %>% distinct(entry, guild) %>%
  mutate(guild = factor(guild, levels = pal$guild), summed = !(entry %in% NAMED),
         k = match(entry, st$taxon)) %>%
  arrange(guild, summed, k) %>% group_by(guild) %>%
  mutate(i = row_number(), n = n(),
         colour = if (n[1] == 1) pal$hex[pal$guild == guild[1]]
                  else colorRampPalette(c(pal$hex_dark[pal$guild == guild[1]],
                                          pal$hex_light[pal$guild == guild[1]]))(n[1])[i]) %>%
  ungroup() %>% mutate(guild = as.character(guild))
stopifnot(nrow(f2) == 16)

f2_colour <- setNames(f2$colour, f2$entry)
guild_hex <- setNames(pal$hex, pal$guild)

raw <- read_tsv(file.path(SERIES, "genus_series_LESP.tsv"), show_col_types = FALSE)
SAMPLINGS <- names(raw)[-1]
dates <- as.Date(unlist(raw[raw$genus == "date", -1]))
nlib  <- as.integer(unlist(raw[raw$genus == "libraries", -1]))
shares <- raw %>% filter(!genus %in% c("date", "libraries")) %>%
  mutate(across(all_of(SAMPLINGS), as.numeric))

look_all <- read_csv(file.path(SERIES, "guild_lookup.csv"), show_col_types = FALSE)
AERO <- c("Pseudomonas", "Stenotrophomonas", "Sphingobium", "Ralstonia", "Halomonas")
AERO <- intersect(AERO, look_all$genus)
stopifnot(length(AERO) == 5)
look <- look_all %>%
  transmute(genus, guild = recode(guild_display,
                                  "Syntrophic oxidiser" = "Syntrophic butyrate oxidiser",
                                  "Unassigned"          = "No guild assigned",
                                  "Aerobic-marker genus" = "No guild assigned"))

ENTRY_OF_GENUS <- c(
  "Methanobacterium"       = "Methanobacterium formicicum",
  "Methanosarcina"         = "Methanosarcina mazei",
  "Moorella"               = "Moorella sp003116935",
  "Thermodesulfomicrobium" = "Thermodesulfomicrobium sp003530935",
  "Acetomicrobium"         = "Acetomicrobium sp002385485",
  "Methanomassiliicoccus"  = "Methanomassiliicoccales")
SUMMED_OF_GUILD <- c(
  "Hydrogenotrophic methanogen"  = "Other hydrogenotrophic methanogens",
  "Methylotrophic methanogen"    = "Methanomassiliicoccales",
  "Versatile methanogen"         = "Other versatile methanogens",
  "Homoacetogen"                 = "Other homoacetogens",
  "Syntrophic butyrate oxidiser" = "Syntrophic butyrate oxidisers",
  "Sulfate/sulfur respirer"      = "Other sulfate or sulfur respirers",
  "Fermenter"                    = "Other fermenters",
  "No guild assigned"            = "No guild assigned")

aero_pct <- shares %>% filter(genus %in% AERO) %>%
  summarise(across(all_of(SAMPLINGS), sum))
cat("aerobic-marker reads removed, % of all reads:
")
print(round(as.data.frame(aero_pct), 2))

d <- shares %>% filter(!genus %in% AERO) %>% left_join(look, by = "genus") %>%
  mutate(guild = coalesce(guild, "No guild assigned"),
         entry = coalesce(unname(ENTRY_OF_GENUS[genus]), unname(SUMMED_OF_GUILD[guild])))
stopifnot(!anyNA(d$entry), !anyNA(d$guild))

v <- d %>% group_by(entry, guild) %>%
  summarise(across(all_of(SAMPLINGS), sum), .groups = "drop") %>%
  filter(rowSums(across(all_of(SAMPLINGS))) > 0)
stopifnot(all(colSums(v[SAMPLINGS]) + aero_pct > 99.9),
          all(colSums(v[SAMPLINGS]) < 100.01))
v <- mutate(v, across(all_of(SAMPLINGS), ~ 100 * .x / sum(.x)))
stopifnot(all(abs(colSums(v[SAMPLINGS]) - 100) < 1e-9))

ent <- v %>% transmute(entry, guild,
                       named = entry %in% NAMED | entry == "Methanomassiliicoccales",
                       mx = do.call(pmax, across(all_of(SAMPLINGS)))) %>%
  mutate(guild = factor(guild, levels = pal$guild)) %>%
  arrange(guild, !named, desc(mx)) %>%
  mutate(colour = coalesce(unname(f2_colour[entry]), unname(guild_hex[as.character(guild)])),
         guild = as.character(guild))
stopifnot(!anyNA(ent$colour), !any(duplicated(ent$colour)),
          !any(grepl("[Aa]erobic", ent$entry)))

LAB <- c("Methanobacterium formicicum"        = "Methanobacterium",
         "Methanosarcina mazei"               = "Methanosarcina",
         "Moorella sp003116935"               = "Moorella",
         "Thermodesulfomicrobium sp003530935" = "Thermodesulfomicrobium",
         "Acetomicrobium sp002385485"         = "Acetomicrobium")
ent <- mutate(ent, label = coalesce(unname(LAB[entry]), entry))

lev <- rev(ent$entry)

p_data <- v %>% select(entry, all_of(SAMPLINGS)) %>%
  pivot_longer(all_of(SAMPLINGS), names_to = "sampling", values_to = "pct") %>%
  mutate(date = dates[match(sampling, SAMPLINGS)],
         entry = factor(entry, levels = lev), frac = pct / 100)
stopifnot(!anyNA(p_data$entry), !anyNA(p_data$date))

fills  <- setNames(ent$colour[match(lev, ent$entry)], lev)
ITAL <- c("Methanobacterium", "Methanosarcina", "Moorella",
          "Thermodesulfomicrobium", "Acetomicrobium")
labels <- parse(text = vapply(lev, function(e){
  l <- ent$label[match(e, ent$entry)]
  if (l %in% ITAL) sprintf('italic("%s")', l) else sprintf('"%s"', l)
}, character(1)))

PAD  <- 70
XLIM <- c(min(dates) - PAD, max(dates) + PAD)

p <- ggplot(p_data, aes(x = date, y = frac, fill = entry)) +
  geom_area(position = "stack", colour = NA) +
  geom_vline(xintercept = dates, colour = "white", linewidth = 0.3, alpha = 0.55) +
  annotate("point", x = dates, y = rep(1.015, length(dates)), shape = 25, size = 1.3,
           fill = "grey25", colour = "grey25") +
  scale_fill_manual(values = fills, labels = labels, name = NULL) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = c(0, 0), limits = XLIM) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = percent_format(accuracy = 1),
                     expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(x = NULL, y = "Share of amplicon reads") +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE,
                             override.aes = list(colour = "grey45", linewidth = 0.15))) +
  theme_classic(base_family = FAM, base_size = PT[["title"]]) +
  theme(axis.text.x = element_text(size = PT[["axis"]], colour = "black", margin = margin(t = 3)),
        axis.text.y = element_text(size = PT[["axis"]], colour = "black"),
        axis.title.y = element_text(size = PT[["title"]], margin = margin(r = 4)),
        legend.position = "right",
        legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.45, "cm"),
        legend.text = element_text(size = PT[["item"]], hjust = 0),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.12, "in"),
        plot.margin = margin(10, 4, 6, 2))

W <- 160 / 25.4; H <- 84 / 25.4
out_dir <- Sys.getenv("FIG_OUT", "figures/out"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- file.path(out_dir, "FigureS8.png")
ggsave(out, p, device = ragg::agg_png, width = W, height = H, units = "in",
       dpi = 300, bg = "white")

v %>% mutate(across(all_of(SAMPLINGS), ~sprintf("%.2f", .x))) %>%
  write_tsv(file.path(out_dir, "FigureS8_values.tsv"))

cat(sprintf("wrote %s  %.2f x %.2f in (%.0f x %.0f mm); %d entries, %d samplings %s to %s\n",
            out, W, H, W*25.4, H*25.4, nrow(ent), length(dates),
            format(min(dates)), format(max(dates))))
