#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 02: genus series of LESP-001A, the input of Figure S8. Run from the root of the repository.
# Input : <AMPLICON_WORK>/results/asv_table_and_taxonomy.rds (01_dada2_pipeline.R), sample_metadata.csv
# Output: 18_16S_amplicon_series/genus_series_LESP.tsv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Biostrings)
})

PROJ <- "18_16S_amplicon_series"
res  <- file.path(Sys.getenv("AMPLICON_WORK", file.path(PROJ, "work")), "results")

obj  <- readRDS(file.path(res, "asv_table_and_taxonomy.rds"))
cnt  <- t(obj$seqtab)                 # ASV x library
taxa <- obj$taxa[rownames(cnt), , drop = FALSE]
meta <- read.csv(file.path(PROJ, "sample_metadata.csv"), stringsAsFactors = FALSE)

stopifnot(all(colnames(cnt) %in% meta$library))
meta <- meta[match(colnames(cnt), meta$library), ]

# --- genus label with a rank fallback --------------------------------------
rank_fallback <- function(tx) {
  g <- tx[, "Genus"]
  for (r in c("Family", "Order", "Class", "Phylum", "Kingdom")) {
    miss <- is.na(g) | !nzchar(g)
    if (!any(miss)) break
    lab <- tx[, r]
    g[miss] <- ifelse(is.na(lab[miss]), NA_character_,
                      paste0(lab[miss], " (", r, ")"))
  }
  g[is.na(g)] <- "unassigned"
  g
}
genus <- rank_fallback(taxa)

# --- genus share per library, then mean over libraries of one sampling ------
share <- sweep(cnt, 2, colSums(cnt), "/") * 100
gshare <- rowsum(share, group = genus)

series <- function(well) {
  idx <- which(meta$well == well)
  if (!length(idx)) return(NULL)
  m <- meta[idx, ]
  sub <- gshare[, m$library, drop = FALSE]
  lv <- unique(m$sampling_label[order(m$date)])
  out <- sapply(lv, function(l) rowMeans(sub[, m$library[m$sampling_label == l], drop = FALSE]))
  out <- as.data.frame(out, check.names = FALSE)
  nlib <- sapply(lv, function(l) sum(m$sampling_label == l))
  dt   <- sapply(lv, function(l) m$date[m$sampling_label == l][1])
  out  <- out[order(-rowSums(out)), , drop = FALSE]
  list(table = out, nlib = nlib, date = dt)
}

write_series <- function(s, file) {
  hdr <- data.frame(genus = c("date", "libraries"),
                    rbind(s$date, s$nlib), check.names = FALSE)
  names(hdr) <- c("genus", colnames(s$table))
  body <- data.frame(genus = rownames(s$table), round(s$table, 3), check.names = FALSE)
  write.table(rbind(hdr, body), file, sep = "\t", quote = FALSE, row.names = FALSE)
}

sL <- series("LESP-001A"); write_series(sL, file.path(PROJ, "genus_series_LESP.tsv"))
