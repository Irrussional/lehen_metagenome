# Virus-to-host copy ratios, T1 to T4 (Supplementary Methods 8; copy_ratio columns of Table S6). Run from the root of
# the repository after 04_element_table.py.
# Copy ratio = virus depth / host depth. Virus depth = vOTU reads x mean read length / genome length (element_table.tsv).
# Host depth = mean depth of the host bin in the CoverM genome-mode mapping of the 76 representatives (95 % read
# identity); for the unclassified bacterial lineage that hosts the T2 and T3 phages, the median gene depth of the
# cellular contigs of 0031A spades maxbin2 bin.003 in the gene catalogue. A ratio is computed when the host depth is at
# least 1x and the element carries at least 100 reads.
#   VIROME_SWEEP  folder of element_table.tsv; the table is written to its figures/ subfolder
#   RECRUIT_BINS  per-bin mean coverage of the 76 representatives (01_mag_recruitment_bins.tsv)
#   CATALOGUE     gene catalogue folder (genes.tsv, genes95_cluster.tsv, gene coverage)
ROOT <- Sys.getenv("LEHEN_ROOT", ".")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
})

TP <- c(T1 = "0003A", T2 = "0012A", T3 = "0026A", T4 = "0031A")
BASES <- c(T1 = 24007051367, T2 = 21162319128, T3 = 18423676499, T4 = 22178168130)
READS <- c(T1 = 252045692, T2 = 224860414, T3 = 197360074, T4 = 232126652)
RL <- BASES / READS
SWEEP <- Sys.getenv("VIROME_SWEEP", file.path(ROOT, "3_AZA_Final/09_virome/sweep"))
CAT <- Sys.getenv("CATALOGUE", file.path(ROOT, "3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm"))
OUT <- file.path(SWEEP, "figures")

elements <- tribble(
  ~element, ~votus, ~len_bp, ~category, ~display, ~host_bin,
  "NODE_553 baseline phage", "T1c__NODE_553", 38245, "M. formicicum", "M. formicicum", "0039A__spades_concoct__65",
  "NODE_407 provirus", "T1c__NODE_407", 42600, "M. formicicum", "Other", "0039A__spades_concoct__65",
  "NODE_126/483 phage", "T3__NODE_126;T2__NODE_483", 43800, "Methanobacteriaceae lineages", "Other", "0012A__spades_concoct__9",
  "NODE_90 phage", "T4__NODE_90", 45000, "Methanobacteriaceae lineages", "Other", "0012A__spades_concoct__9",
  "NODE_100 phage", "T4__NODE_100", 43100, "Methanobacteriaceae lineages", "Other", "0031A__spades_concoct__13",
  "T2 phage", "T2__NODE_783;T3__NODE_268;T2__NODE_3791;T2__NODE_4072;T4__NODE_1034;T3__NODE_2601", 42000,
    "Host group", "Unclassified bacterial lineage", "HOSTGROUP",
  "T3 phage", "T3__NODE_171;T4__NODE_146", 57400, "Host group", "Unclassified bacterial lineage", "HOSTGROUP",
  "NODE_399", "T3__NODE_399", 13800, "Host group", "Other", "HOSTGROUP",
  "NODE_441", "T4__NODE_441", 15600, "Host group", "Other", "HOSTGROUP",
  "NODE_597 provirus", "T2__NODE_597", 20700, "Proteiniphilum", "Other", "0026A__megahit_maxbin2__bin.006",
  "NODE_115 provirus", "T2__NODE_115", 40900, "Moorella (ambiguous)", "Other", "0012A__megahit_maxbin2__bin.017",
  "NODE_117 phage", "T4__NODE_117", 40000, "Syntrophaceticus", "Syntrophaceticus", "0026A__spades_concoct__41",
  "NODE_182 provirus", "T1c__NODE_182", 56700, "Other hosts", "Other T1 bins", "0039A__spades_maxbin2__bin.006",
  "NODE_658 phage", "T1c__NODE_658", 32900, "Other hosts", "Other T1 bins", "0039A__spades_maxbin2__bin.006",
  "NODE_2 provirus", "T1c__NODE_2", 42400, "Other hosts", "Other T1 bins", "0039A__megahit_maxbin2__bin.008",
  "NODE_63 provirus", "T3__NODE_63", 35500, "Other hosts", "Other", "0012A__spades_metabat2__bin.19",
  "5 kb element", "T2__NODE_3459", 4983, "No host assigned", "Other", NA,
  "NODE_416 phage", "T1c__NODE_416", 46553, "No host assigned", "Other", NA,
  "NODE_108 phage", "T4__NODE_108", 41500, "No host assigned", "T4 phages, no host", NA,
  "NODE_87 phage", "T4__NODE_87", 45461, "No host assigned", "T4 phages, no host", NA
)

el <- read_tsv(file.path(SWEEP, "element_table.tsv"), show_col_types = FALSE)
rb <- read_tsv(Sys.getenv("RECRUIT_BINS", file.path(CAT, "movers_mobile/_verify_unbinned/01_mag_recruitment_bins.tsv")), show_col_types = FALSE)

# lineage depth: cellular contigs of bin.003 in the gene catalogue
hdr <- grep("^>", read_lines(file.path(ROOT, "3_AZA_Final/09_virome/t2_elements_host/blast/bin003.fa")), value = TRUE)
bin_contigs <- tibble(contig = sub("^>.*___", "", hdr)) |>
  mutate(node = str_extract(contig, "^NODE_\\d+"), len = as.numeric(str_match(contig, "_length_(\\d+)_")[, 2]))
phage_like <- read_lines(file.path(ROOT, "3_AZA_Final/09_virome/t2_elements_host/wish_clean/phage_homologous_contigs.txt"))
phage_like <- sub("^.*___", "", phage_like[startsWith(phage_like, "0031A__spades_maxbin2__bin.003")])
cell <- filter(bin_contigs, !contig %in% phage_like,
               !node %in% c("NODE_146", "NODE_244", "NODE_390", "NODE_441", "NODE_281", "NODE_3417", "NODE_927"))
genes <- read_tsv(file.path(CAT, "genes.tsv"), show_col_types = FALSE) |> filter(sample == "0031A", contig %in% cell$contig)
clus <- read_tsv(file.path(CAT, "genes95_cluster.tsv"), col_names = c("rep", "member"), show_col_types = FALSE) |>
  filter(member %in% genes$gene_id)
cov <- read_tsv(file.path(CAT, "gene_coverage_4asm_id95_T1-0003A.tsv"), show_col_types = FALSE)
mean_cols <- grep(" Mean$", names(cov), value = TRUE)
hg <- clus |>
  inner_join(select(cov, Contig, all_of(mean_cols)), by = c("rep" = "Contig")) |>
  pivot_longer(all_of(mean_cols), names_to = "col", values_to = "depth") |>
  mutate(tp = names(TP)[match(str_extract(col, "(?<=JMF-2412-08-)\\d{4}A"), TP)]) |>
  group_by(tp) |>
  summarise(host_depth = median(depth), .groups = "drop") |>
  mutate(host_share = 100 * host_depth * sum(cell$len) / BASES[tp])

# copy ratios
vir <- elements |>
  separate_rows(votus, sep = ";") |>
  inner_join(select(el, votu, starts_with("reads_"), starts_with("pctviral_")), by = c("votus" = "votu")) |>
  pivot_longer(c(starts_with("reads_"), starts_with("pctviral_")), names_to = c(".value", "tp"), names_sep = "_") |>
  group_by(element, tp) |>
  summarise(reads = sum(reads), pctviral = sum(pctviral), .groups = "drop") |>
  left_join(select(elements, -votus), by = "element")
stopifnot(n_distinct(vir$element) == nrow(elements))

host_depth <- bind_rows(
  select(rb, host_bin = bin, tp = timepoint, host_depth = mean_cov),
  transmute(hg, host_bin = "HOSTGROUP", tp, host_depth)
)
ratios <- vir |>
  left_join(host_depth, by = c("host_bin", "tp")) |>
  mutate(virus_depth = reads * RL[tp] / len_bp,
         ratio = ifelse(!is.na(host_depth) & host_depth >= 1 & reads >= 100, virus_depth / host_depth, NA_real_)) |>
  group_by(element) |>
  mutate(baseline = suppressWarnings(min(ratio, na.rm = TRUE)),
         baseline = ifelse(is.finite(baseline), baseline, NA_real_)) |>
  ungroup()

ratio_table <- ratios |>
  select(element, category, tp, ratio, baseline) |>
  pivot_wider(names_from = tp, values_from = ratio, names_prefix = "ratio_") |>
  mutate(peak_over_baseline = pmax(ratio_T1, ratio_T2, ratio_T3, ratio_T4, na.rm = TRUE) / baseline) |>
  arrange(match(element, elements$element))
dir.create(OUT, showWarnings = FALSE)
write_tsv(ratio_table, file.path(OUT, "virus_host_copy_ratio.tsv"))
