ROOT <- Sys.getenv("LEHEN_ROOT", ".")
source("figures/shared/figure_style.R"); lehen_figure_init()
suppressPackageStartupMessages({library(readxl); library(dplyr); library(tidyr); library(patchwork)})

inter_register_bold <- function(family = "inter") {
  win  <- file.path(Sys.getenv("LOCALAPPDATA"), "Microsoft", "Windows", "Fonts")
  reg  <- file.path(win, "Inter-VariableFont_opsz,wght.ttf")
  ital <- file.path(win, "Inter-Italic-VariableFont_opsz,wght.ttf")
  bold <- file.path(tempdir(), "Inter-Bold-static.ttf")
  if (file.exists(reg) && !file.exists(bold))
    try(system2("python", c("-m", "fontTools.varLib.instancer", shQuote(reg), "wght=700", "opsz=14",
                            "-o", shQuote(bold)), stdout = FALSE, stderr = FALSE), silent = TRUE)
  if (!file.exists(bold)) {
    warning("static Inter bold not available; panel tags drawn in the regular weight")
    return(invisible(FALSE))
  }
  sysfonts::font_add(family, regular = reg, italic = if (file.exists(ital)) ital else reg, bold = bold)
  invisible(TRUE)
}
inter_register_bold()

LC_FILE <- file.path(ROOT, "1_AZA_new/3_Liquid_Chromatography_Graph_Pad/data.xlsx")
END_AT  <- as.Date("2025-04-29")
DILUTION_DATE <- NA

FIG_W_MM <- 160
FIG_H_MM <- 142
PT    <- 1 / .pt

COL <- c(methanol = "#AA5540", acetate = "#4A6890", butyrate = "#5D9A84", ethanol = "#D6B25A")
LAB <- c(methanol = "Methanol", acetate = "Acetate", butyrate = "Butyrate", ethanol = "Ethanol")
SHP <- c(methanol = 16, acetate = 17, butyrate = 15, ethanol = 18)
ETOH_BOX_LINE <- "#9C7F33"

raw <- read_excel(LC_FILE, col_names = FALSE)
hdr <- as.character(raw[1, ]); hdr[1] <- "date_label"
colnames(raw) <- hdr; raw <- raw[-1, ]
dat <- raw %>%
  filter(!is.na(date_label), date_label != "") %>%
  mutate(across(-date_label, ~ as.numeric(as.character(.x))),
         date_label = trimws(gsub("\u00a0", " ", date_label)))
date_map <- c("Jan-20" = "2020-01-15", "Jul-20" = "2020-07-15", "Apr-21" = "2021-04-15",
              "Jun-21" = "2021-06-15", "Sept-21" = "2021-09-15", "Mar-22" = "2022-03-15",
              "Oct-22" = "2022-10-15", "Oct-23" = "2023-10-15", "Mar-24" = "2024-03-15",
              "Apr-25" = "2025-04-29")
dat <- dat %>% filter(date_label %in% names(date_map)) %>%
  mutate(date = as.Date(date_map[date_label])) %>% filter(date <= END_AT)
stopifnot(abs(dat$methanol[dat$date_label == "Jul-20"] - 46.95243) < 1e-6)
dat <- dat %>% mutate(`iso-butyrate` = coalesce(`iso-butyrate`, 0))

XLIM     <- as.Date(c("2019-09-01", "2025-07-01"))
TP_DATES <- as.Date(c("2020-01-15", "2020-07-15", "2023-10-15", "2024-03-15"))
tp_line  <- function(ytop = Inf)
  geom_segment(data = data.frame(x = TP_DATES), aes(x = x, xend = x, y = 0, yend = ytop),
               inherit.aes = FALSE, linetype = "dashed", colour = "grey70", linewidth = 0.3)
dil_line <- if (is.na(DILUTION_DATE)) NULL else
  geom_vline(xintercept = DILUTION_DATE, colour = "grey35", linewidth = 0.5)
xscale <- scale_x_date(limits = XLIM, date_breaks = "1 year", date_labels = "%Y", expand = expansion(0))

fig_theme <- theme(
  plot.tag    = element_text(face = "bold", family = "inter"),
  plot.margin = margin(4, 6, 4, 4)
)

MW <- c(methanol = 32.04, acetate = 60.05, ethanol = 46.07, butyrate = 88.11)
SCALE <- 20
lc_long <- dat %>% select(date, methanol, acetate, butyrate, ethanol) %>%
  pivot_longer(-date, names_to = "analyte", values_to = "conc") %>%
  filter(!is.na(conc)) %>%
  mutate(conc = conc / MW[analyte] * 1000,
         plot_y = if_else(analyte == "methanol", conc, conc * SCALE),
         analyte = factor(analyte, levels = names(COL)))
pa <- ggplot(lc_long, aes(date, plot_y, colour = analyte, shape = analyte)) +
  tp_line(ytop = 1555) + dil_line +
  geom_line(linewidth = 0.7) + geom_point(size = 2.0) +
  annotate("text", x = TP_DATES, y = 1628, label = c("T1", "T2", "T3", "T4"),
           size = LEHEN_PT * PT, family = "inter", colour = "grey35") +
  scale_colour_manual(values = COL, labels = LAB) +
  scale_shape_manual(values = SHP, labels = LAB) +
  xscale +
  scale_y_continuous(name = "Methanol (mM)", limits = c(0, 1700), breaks = seq(0, 1500, 250), expand = expansion(0),
                     sec.axis = sec_axis(~ . / SCALE, name = "Other metabolites (mM)", breaks = seq(0, 80, 20))) +
  labs(x = NULL, colour = NULL, shape = NULL) +
  fig_theme +
  theme(axis.text.x = element_blank())

NE <- c(methanol = 6, acetate = 8, ethanol = 12, butyrate = 20)
eq <- function(g, sp) g / MW[[sp]] * NE[[sp]]
eqd <- dat %>%
  transmute(date, methanol = eq(methanol, "methanol"), acetate = eq(acetate, "acetate"),
            butyrate = eq(butyrate + `iso-butyrate`, "butyrate"), ethanol = eq(ethanol, "ethanol"))
SAMPLED <- eqd$date
fill_gap <- function(x, y) {
  ok <- !is.na(y)
  out <- approx(as.numeric(x[ok]), y[ok], xout = as.numeric(x), rule = 1)$y
  out
}
band <- eqd %>% arrange(date) %>%
  mutate(across(-date, ~ fill_gap(date, .x))) %>%
  pivot_longer(-date, names_to = "sp", values_to = "e")
first_m <- min(eqd$date[!is.na(eqd$methanol)])
band <- bind_rows(band,
                  tibble(date = first_m - 1, sp = names(COL),
                         e = c(0, approx(as.numeric(eqd$date), eqd$acetate, as.numeric(first_m) - 1)$y,
                               approx(as.numeric(eqd$date), eqd$butyrate, as.numeric(first_m) - 1)$y,
                               0))) %>%
  mutate(e = coalesce(e, 0),
         sp = factor(sp, levels = c("methanol", "ethanol", "butyrate", "acetate"))) %>%
  arrange(date)
YB <- 9.6
pb <- ggplot(band, aes(date, e, fill = sp)) +
  geom_area(position = "stack", colour = NA) +
  geom_vline(xintercept = SAMPLED, colour = "white", linewidth = 0.3, alpha = 0.55) +
  annotate("point", x = SAMPLED, y = YB, shape = 25, size = 1.8, fill = "grey25", colour = "grey25") +
  geom_segment(data = data.frame(x = TP_DATES), aes(x = x, xend = x, y = 0, yend = YB - 0.35),
               inherit.aes = FALSE, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  scale_fill_manual(values = COL, labels = LAB, guide = "none") +
  xscale +
  scale_y_continuous(name = "Electron equivalents (eq/L)", limits = c(0, YB + 0.35),
                     breaks = seq(0, 9, 1.5), expand = expansion(0)) +
  labs(x = NULL) +
  fig_theme

p <- (pa / pb) +
  plot_layout(heights = c(1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "right", legend.direction = "vertical",
        legend.key.width = unit(0.4, "cm"), legend.key.height = unit(0.4, "cm"),
        legend.margin = margin(0, 0, 0, 0))
paths <- lehen_save(p, "Figure1", width = FIG_W_MM / LEHEN_MM, height = FIG_H_MM / LEHEN_MM,
                    dir = FIG_OUT)
cat("written:\n"); print(paths)

