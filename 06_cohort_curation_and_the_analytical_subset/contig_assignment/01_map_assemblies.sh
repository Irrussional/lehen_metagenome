#!/bin/bash
# Aligns the contigs of the four assemblies to the cleaned MAGs with minimap2. 02_depth_tracking.py reads the
# alignments to separate binned from unbinned contigs.
# MAGS: one FASTA file of the cleaned MAGs, contig names <MAG>|<contig>. Run from the working folder of the assignment.
set -e -o pipefail
R=${LEHEN_ROOT:-.}
MAGS=${MAGS:?set MAGS to the FASTA of the cleaned MAGs}
mkdir -p paf
declare -A A=([0039A]=$R/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm/assemblies/0039A.fasta)
for s in 0012A 0026A 0031A; do A[$s]=$R/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY/JMF-2412-08-${s}_spades_scaffolds_1000bp.fasta; done
cp "$MAGS" mags.fna
for s in 0039A 0012A 0026A 0031A; do
  [ -s paf/$s.paf ] && continue
  minimap2 -c -x asm10 -t 16 --secondary=no mags.fna "${A[$s]}" 2>> mm_paf.log | cut -f1-12 > paf/$s.paf.part
  mv paf/$s.paf.part paf/$s.paf
done
