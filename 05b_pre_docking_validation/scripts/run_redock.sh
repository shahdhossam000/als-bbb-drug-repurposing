#!/bin/bash
set -u
cd /tmp/predock
mkdir -p out logs
run () {
  tag=$1; rec=$2; lig=$3
  t0=$SECONDS
  ./vina --receptor rec/$rec --ligand lig/$lig \
    --center_x $4 --center_y $5 --center_z $6 \
    --size_x $7 --size_y $8 --size_z $9 \
    --exhaustiveness ${10} --num_modes 9 --seed 42 \
    --out out/${tag}.pdbqt > logs/${tag}.log 2>&1
  echo "$tag elapsed=$((SECONDS-t0))s score1=$(grep -m1 -E '^ +1 +' logs/${tag}.log | awk '{print $2}')"
}
run 4EKL_0RF_e8  receptor_4EKL_AKT1.pdbqt 0RF.pdbqt 28.03 5.22 10.89 24 20 23 8
run 4EKL_0RF_e32 receptor_4EKL_AKT1.pdbqt 0RF.pdbqt 28.03 5.22 10.89 24 20 23 32
run 6NJS_KQV_e8  receptor_6NJS_STAT3.pdbqt KQV.pdbqt 13.03 55.64 0.25 22 33 24 8
run 6NJS_KQV_e32 receptor_6NJS_STAT3.pdbqt KQV.pdbqt 13.03 55.64 0.25 22 33 24 32
run 6O0K_LBM_e8  receptor_6O0K_BCL2.pdbqt LBM.pdbqt -15.32 2.21 -9.59 22 25 32 8
run 6O0K_LBM_e32 receptor_6O0K_BCL2.pdbqt LBM.pdbqt -15.32 2.21 -9.59 22 25 32 32
run 2AZ5_307_e8  receptor_2AZ5_TNF.pdbqt 307.pdbqt -19.41 74.65 33.85 22 21 21 8
run 2AZ5_307_e32 receptor_2AZ5_TNF.pdbqt 307.pdbqt -19.41 74.65 33.85 22 21 21 32
echo ALLDONE
