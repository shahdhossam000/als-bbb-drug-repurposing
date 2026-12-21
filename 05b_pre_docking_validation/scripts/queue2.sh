#!/bin/bash
cd /tmp/predock
one () {
  tag="${1}"; rec="${2}"; lig="${3}"
  t0=${SECONDS}
  ./vina --receptor "rec/${rec}" --ligand "lig/${lig}" \
    --center_x "${4}" --center_y "${5}" --center_z "${6}" \
    --size_x "${7}" --size_y "${8}" --size_z "${9}" \
    --exhaustiveness "${10}" --num_modes 9 --seed 42 \
    --out "out/${tag}.pdbqt" > "logs/${tag}.log" 2>&1
  echo "${tag} exhaustiveness=${10} elapsed=$((SECONDS-t0))s" >> logs/timings.txt
}
one 6NJS_KQV_e4  receptor_6NJS_STAT3.pdbqt KQV.pdbqt 13.03 55.64 0.25 22 33 24 4
one 6O0K_LBM_e8  receptor_6O0K_BCL2.pdbqt LBM.pdbqt -15.32 2.21 -9.59 22 25 32 8
one 2AZ5_307_e8  receptor_2AZ5_TNF.pdbqt 307.pdbqt -19.41 74.65 33.85 22 21 21 8
one 4EKL_0RF_e32 receptor_4EKL_AKT1.pdbqt 0RF.pdbqt 28.03 5.22 10.89 24 20 23 32
echo QUEUEDONE >> logs/timings.txt
