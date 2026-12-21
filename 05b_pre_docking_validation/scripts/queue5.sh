#!/bin/bash
cd /tmp/predock
while ! grep -q QUEUEDONE logs/timings.txt 2>/dev/null; do sleep 10; done
t0=${SECONDS}
./vina --receptor rec/receptor_6NJS_STAT3.pdbqt --ligand lig/KQV.pdbqt \
  --center_x 13.03 --center_y 55.64 --center_z 0.25 \
  --size_x 22 --size_y 33 --size_z 24 \
  --exhaustiveness 1 --num_modes 9 --seed 42 \
  --out out/6NJS_KQV_e1.pdbqt > logs/6NJS_KQV_e1.log 2>&1
echo "6NJS_KQV_e1 exhaustiveness=1 elapsed=$((SECONDS-t0))s" >> logs/timings.txt
echo DONE5 >> logs/timings.txt
