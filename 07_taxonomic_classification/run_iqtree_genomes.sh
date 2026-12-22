#!/bin/bash
set -euo pipefail
for m in ar53 bac120; do
  iqtree2 -s ${m}_49.faa -st AA -m MFP -B 1000 -bnni --alrt 1000 -T "${THREADS:-12}" --seed 20261114 \
    --prefix ${m}_49 -redo > ${m}_49.stdout 2>&1
done
