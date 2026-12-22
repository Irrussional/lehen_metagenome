#!/usr/bin/env Rscript
# ASVs of the 16S rRNA gene V4 amplicon series of LESP-001A and LEH-002, 2019 to 2023, with SILVA 138.2 taxonomy.
# The primer-trimmed reads were sequenced by Microsynth with the primers 515F (GTGYCAGCMGCCGCGGTAA) and 806R
# (GGACTACNVGGGTWTCTAAT). The V3-V4 run of the 2021-22 extracts is left out because genus shares differ between primer
# pairs. Error models are learned per run, and the runs are merged on the ASV sequence. For this, the truncation is
# the same in all runs.
# Finished steps are read from checkpoints/. Delete a file there to repeat its step.

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

# Run from the root of the repository.
#   AMPLICON_READS  folder of the primer-trimmed reads, one subfolder per run
#   SILVA_TRAINSET  SILVA 138.2 genus training set for assignTaxonomy
#   AMPLICON_WORK   work and results folder (default 18_16S_amplicon_series/work)
PROJ      <- "18_16S_amplicon_series"
READ_ROOT <- Sys.getenv("AMPLICON_READS")
SILVA     <- Sys.getenv("SILVA_TRAINSET")
WORK      <- Sys.getenv("AMPLICON_WORK", file.path(PROJ, "work"))
stopifnot(nzchar(READ_ROOT), nzchar(SILVA))

RUNS <- c("NGS007761_012021", "NGS02015_082022", "NGS02646_072023",
          "NGS03210_022024", "MS2508_4487377")

# ONLY_RUNS limits the per-run steps to the runs named; the merge below needs every run.
only <- Sys.getenv("ONLY_RUNS")
if (nzchar(only)) RUNS <- strsplit(only, ",")[[1]]
PER_RUN_ONLY <- nzchar(Sys.getenv("PER_RUN_ONLY"))

# The shortest reads are about 225 nt (R2 of NGS03210) and the amplicon is about 253 nt without primers. Truncation at
# 220 and 200 nt leaves an overlap of about 167 nt. mergePairs needs 12 nt.
TRUNC_F <- 220
TRUNC_R <- 200

filt_dir <- file.path(WORK, "filtered")
chk_dir  <- file.path(WORK, "checkpoints")
res_dir  <- file.path(WORK, "results")
for (d in c(filt_dir, chk_dir, res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# library name from the file name, for both naming schemes of the runs
lib_name <- function(x) {
  b <- basename(x)
  b <- sub("[.]fastq([.]gz)?$", "", b)
  b <- sub("[.]trim$", "", b)
  b <- sub("_trimmed$", "", b)
  b <- sub("_R[12](_001)?$", "", b)
  b <- sub("_S[0-9]+$", "", b)
  b
}

seqtabs <- list()

for (run in RUNS) {
  rdir <- file.path(READ_ROOT, run)
  r1 <- sort(list.files(rdir, pattern = "_R1", full.names = TRUE))
  r2 <- sort(list.files(rdir, pattern = "_R2", full.names = TRUE))
  stopifnot(length(r1) == length(r2), length(r1) > 0)
  libs <- lib_name(r1)
  stopifnot(identical(libs, lib_name(r2)))
  message(sprintf("[%s] %d libraries", run, length(libs)))

  fdir <- file.path(filt_dir, run); dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  fF <- setNames(file.path(fdir, paste0(libs, "_F.fastq.gz")), libs)
  fR <- setNames(file.path(fdir, paste0(libs, "_R.fastq.gz")), libs)

  ck <- function(x) file.path(chk_dir, paste0(run, "_", x, ".rds"))

  if (!file.exists(ck("01_filt"))) {
    out <- filterAndTrim(r1, fF, r2, fR,
                         truncLen = c(TRUNC_F, TRUNC_R),
                         maxN = 0, maxEE = c(2, 2), truncQ = 2,
                         rm.phix = TRUE, compress = TRUE, multithread = TRUE)
    rownames(out) <- libs
    saveRDS(out, ck("01_filt"))
  }
  out <- readRDS(ck("01_filt"))

  keep <- libs[file.exists(fF[libs]) & file.exists(fR[libs])]
  if (length(keep) < length(libs))
    message("  dropped after filtering: ", paste(setdiff(libs, keep), collapse = ", "))

  if (!file.exists(ck("02_err"))) {
    saveRDS(list(F = learnErrors(fF[keep], multithread = TRUE, randomize = TRUE),
                 R = learnErrors(fR[keep], multithread = TRUE, randomize = TRUE)),
            ck("02_err"))
  }
  err <- readRDS(ck("02_err"))

  if (!file.exists(ck("03_dada"))) {
    saveRDS(list(F = dada(fF[keep], err = err$F, multithread = TRUE, pool = "pseudo"),
                 R = dada(fR[keep], err = err$R, multithread = TRUE, pool = "pseudo")),
            ck("03_dada"))
  }
  dd <- readRDS(ck("03_dada"))

  if (!file.exists(ck("04_merged"))) {
    saveRDS(mergePairs(dd$F, fF[keep], dd$R, fR[keep], verbose = TRUE), ck("04_merged"))
  }
  mg <- readRDS(ck("04_merged"))

  st <- makeSequenceTable(mg)
  seqtabs[[run]] <- st

  getN <- function(x) sum(getUniques(x))
  track <- data.frame(
    library   = keep,
    run       = run,
    input     = out[keep, "reads.in"],
    filtered  = out[keep, "reads.out"],
    denoisedF = sapply(dd$F[keep], getN),
    denoisedR = sapply(dd$R[keep], getN),
    merged    = sapply(mg[keep], getN),
    row.names = NULL
  )
  write.csv(track, file.path(res_dir, paste0("read_tracking_", run, ".csv")), row.names = FALSE)
}

if (PER_RUN_ONLY) { message("per-run steps done for: ", paste(RUNS, collapse=", ")); quit(save="no") }

# merge the runs and remove chimeras from the pooled table
seqtab <- mergeSequenceTables(tables = seqtabs, repeats = "error")
message("merged table: ", nrow(seqtab), " libraries, ", ncol(seqtab), " ASVs")
if (!file.exists(file.path(chk_dir, "10_seqtab_nochim.rds"))) {
  nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                               multithread = TRUE, verbose = TRUE)
  saveRDS(nochim, file.path(chk_dir, "10_seqtab_nochim.rds"))
}
nochim <- readRDS(file.path(chk_dir, "10_seqtab_nochim.rds"))
message(sprintf("after chimera removal: %d libraries, %d ASVs, %.1f%% of reads kept",
                nrow(nochim), ncol(nochim), 100 * sum(nochim) / sum(seqtab)))

# keep ASVs of the length of the V4 region
w <- nchar(colnames(nochim))
print(table(w))
nochim <- nochim[, w >= 245 & w <= 260, drop = FALSE]
message("after length filter 245-260 nt: ", ncol(nochim), " ASVs")

if (!file.exists(file.path(chk_dir, "11_taxa.rds"))) {
  saveRDS(assignTaxonomy(nochim, SILVA, multithread = TRUE, tryRC = TRUE),
          file.path(chk_dir, "11_taxa.rds"))
}
taxa <- readRDS(file.path(chk_dir, "11_taxa.rds"))

saveRDS(list(seqtab = nochim, taxa = taxa), file.path(res_dir, "asv_table_and_taxonomy.rds"))

# text outputs
cnt <- t(nochim)                                  # ASVs as rows
asv_ids <- sprintf("ASV%04d", seq_len(nrow(cnt)))
writeXStringSet(setNames(DNAStringSet(rownames(cnt)), asv_ids),
                file.path(res_dir, "asv_sequences.fasta"))
out_cnt <- data.frame(asv = asv_ids, sequence = rownames(cnt), cnt, check.names = FALSE)
write.table(out_cnt, file.path(res_dir, "asv_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
out_tax <- data.frame(asv = asv_ids, sequence = rownames(cnt),
                      taxa[rownames(cnt), , drop = FALSE], check.names = FALSE)
write.table(out_tax, file.path(res_dir, "asv_taxonomy.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

message("done")
