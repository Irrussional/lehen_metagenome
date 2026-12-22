#!/bin/bash
# Aligns the candidates to the MAGs for condition 3 of 03_judge_candidates.py.
# Run from the working folder of the assignment, after 03_judge_candidates.py extract.
set -e
minimap2 -c -x asm20 -t 8 --secondary=no mags.fna candidates.fna > candidates_vs_mags_asm20.paf 2> mm2.log
