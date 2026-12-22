# Classifies the 16S rRNA genes found by 03_rrna_scan.py against SILVA 138.2, for rule (b) (DADA2 assignTaxonomy,
# minBoot 80). SILVA_TRAINSET: silva_nr99_v138.2_toGenus_trainset.fa.gz. Run from the curation working folder.
suppressPackageStartupMessages({library(dada2); library(Biostrings)})
set.seed(1)
s <- readDNAStringSet("rrna/16S_genes.fa")
tax <- assignTaxonomy(as.character(s), Sys.getenv("SILVA_TRAINSET"),
                      minBoot = 80, multithread = FALSE, tryRC = TRUE)
out <- data.frame(gene = names(s), length = width(s), tax, row.names = NULL)
write.table(out, "rrna/16S_silva.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
