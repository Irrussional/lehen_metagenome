#!/bin/bash
set -euo pipefail
S=adh188
THREADS=${THREADS:-4}
{ echo "mafft: $(mafft --version 2>&1)"; echo "trimal: $(trimal --version 2>&1 | head -1)"; iqtree2 --version | head -1; } > versions.txt
[ -s ${S}_linsi.afa ] || mafft --localpair --maxiterate 1000 --thread "$THREADS" --quiet ${S}_full.fasta > ${S}_linsi.afa
[ -s ${S}_trim.afa ] || trimal -in ${S}_linsi.afa -out ${S}_trim.afa -automated1
echo "$S: $(grep -c '>' ${S}_trim.afa) sequences after trimAl" >> versions.txt
COMMON="-st AA -B 1000 -bnni --alrt 1000 -T $THREADS"
[ -s ${S}_s1.contree ] || iqtree2 -s ${S}_trim.afa $COMMON -m MFP --seed 20261201 --prefix ${S}_s1 >> ${S}_s1.stdout 2>&1
M=$(grep -m1 "^Best-fit model:" ${S}_s1.log | awk '{print $3}')
echo "model fixed for seeds 2 to 10: $M" | tee model_fixed.txt
for seed in 2 3 4 5 6 7 8 9 10; do
  [ -s ${S}_s${seed}_fx.contree ] || iqtree2 -s ${S}_trim.afa $COMMON -m "$M" --seed $((20261200 + seed)) \
    --prefix ${S}_s${seed}_fx >> ${S}_s${seed}_fx.stdout 2>&1
done
