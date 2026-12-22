suppressPackageStartupMessages(library(tidyverse))
# Relative abundance (RA) of the 49 MAGs from the CoverM tables of run_coverm_49.sh. RA is the trimmed mean depth
# (10-90) of a MAG divided by the sum over the 49 MAGs, multiplied by the share of reads recruited. RA_mean is the
# relative abundance reported by CoverM. Run from the root of the repository.
#   COVERM_DIR  folder of the CoverM tables
#   RA_DIR      output folder: per_MAG_RA_49.tsv, recruitment_49.tsv, <library>_RA_tm10-90.tsv
cdir  <- Sys.getenv("COVERM_DIR", "coverm_49")
odir  <- Sys.getenv("RA_DIR", "12_read_mapping_and_MAG_abundance_estimation/ra_49")
guild <- read_tsv("10_metabolic_guild_assignment/guild_calls_49.tsv", show_col_types=FALSE)
samp  <- c(T1c="0003A", T2="0012A", T3="0026A", T4="0031A")
dir.create(odir, showWarnings=FALSE, recursive=TRUE)
out   <- file.path(odir, "per_MAG_RA_49.tsv")

col <- function(d, pat, not=NULL){
  i <- grep(pat, names(d)); if (!is.null(not)) i <- i[!grepl(not, names(d)[i])]
  stopifnot(length(i) == 1); d[[i]]
}
rd <- function(tp){
  f <- Sys.glob(file.path(cdir, paste0(samp[[tp]], "_coverm*_tm10-90.tsv"))); stopifnot(length(f) == 1)
  d <- read_tsv(f, show_col_types=FALSE)
  d <- tibble(Genome=d$Genome, mean=col(d, " Mean$", not="Trimmed"), RA_mean=col(d, "Relative Abundance"),
              cov=col(d, "Covered Fraction"), tmean=col(d, "Trimmed Mean$"))
  recruited <- 100 - d$RA_mean[d$Genome == "unmapped"]
  g <- filter(d, Genome != "unmapped")
  stopifnot(nrow(g) == 49)
  odd <- filter(g, (tmean > 0) != (RA_mean > 0))
  if (nrow(odd)) { cat("detected by one depth only (", tp, "):\n"); print(odd) }
  g <- mutate(g, RA = tmean / sum(tmean) * recruited)
  bind_rows(tibble(Genome="unmapped", tmean=NA_real_, RA=100 - recruited, cov=NA_real_), select(g, Genome, tmean, RA, cov)) %>%
    rename(`Trimmed Mean (10-90)`=tmean, `Relative Abundance (%)`=RA, `Covered Fraction`=cov) %>%
    write_tsv(file.path(odir, paste0(samp[[tp]], "_RA_tm10-90.tsv")), na="NA")
  transmute(g, mag_id=Genome, RA, RA_mean, cov, mean, tmean, timepoint=tp, recruited)
}
long <- map_dfr(names(samp), rd)
rates <- long %>% distinct(timepoint, recruited) %>% transmute(timepoint, recruited_pct=round(recruited, 2))
cat("=== share of reads recruited by the 49 ===\n"); print(rates, row.names=FALSE)

wide <- long %>%
  left_join(guild %>% select(mag_id, display_name, guild), by="mag_id") %>%
  select(-recruited) %>%
  pivot_wider(names_from=timepoint, values_from=c(RA, cov, mean, tmean, RA_mean), names_glue="{timepoint}_{.value}") %>%
  select(mag_id, display_name, guild, T1c_RA, T2_RA, T3_RA, T4_RA, T1c_cov, T2_cov, T3_cov, T4_cov,
         T1c_mean, T2_mean, T3_mean, T4_mean, T1c_tmean, T2_tmean, T3_tmean, T4_tmean,
         T1c_RA_mean, T2_RA_mean, T3_RA_mean, T4_RA_mean) %>%
  arrange(desc(T3_RA))
stopifnot(nrow(wide) == 49, !anyNA(wide$display_name))
write_tsv(wide, out)
write_tsv(rates, file.path(odir, "recruitment_49.tsv"))
cat("\nwrote", out, "(", nrow(wide), "MAGs )\n")
