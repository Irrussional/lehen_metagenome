# Rule (b): SILVA 138.2 classification (DADA2 assignTaxonomy, RDP naive Bayes, minBoot 80) of the 16S rRNA genes
# found by barrnap on rRNA-carrying contigs (03_rrna_scan.py). Run from the curation working folder; SILVA_TRAINSET is
# silva_nr99_v138.2_toGenus_trainset.fa.gz.
suppressPackageStartupMessages({library(dada2); library(Biostrings)})
set.seed(1)
s <- readDNAStringSet("rrna/16S_genes.fa")
tax <- assignTaxonomy(as.character(s), Sys.getenv("SILVA_TRAINSET"),
                      minBoot = 80, multithread = FALSE, tryRC = TRUE)
out <- data.frame(gene = names(s), length = width(s), tax, row.names = NULL)
write.table(out, "rrna/16S_silva.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
