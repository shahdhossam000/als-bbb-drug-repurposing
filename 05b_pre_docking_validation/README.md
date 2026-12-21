# Pre-docking preparation and redocking validation

This folder is the step before `06_docking`. It records what each of the five receptor structures
actually contains, what was stripped and what was kept, how the receptors and the ligands were
prepared, and the control that tests whether the docking engine can reproduce a known
crystallographic pose at all.

The report is `Pre-Docking_Preparation_and_Validation.pdf`, with the editable version beside it.

## What the validation found

| Structure | Ligand | Top pose RMSD | Best pose RMSD (rank) |
|---|---|---|---|
| 4EKL AKT1 | ipatasertib | 2.27 A | 1.50 A (5) |
| 6O0K BCL-2 | venetoclax | 2.89 A | 0.90 A (2) |
| 2AZ5 TNF | SPD-304 | 3.72 A | 1.63 A (5) |
| 6NJS STAT3 | SD36 | 2.18 A | 2.18 A (1) |

The search finds the crystallographic pose in three of the four cases, but the scoring function
never ranks it first, and the correct pose always sits within half a kcal/mol of the pose above it.
1NFK has no ligand, so NFKB1 cannot be validated by redocking with that entry.

## Subfolders

- `logs/` the AutoDock Vina log for every completed run, plus the boron control and the wall times.
- `poses/` the output pose files, all modes, one per run.
- `receptors_pdbqt/` the prepared receptors used as docking input.
- `ligands_native/` the four crystallised ligands as PDBQT, with their ideal SDF conformers and
  chemical component dictionary files.
- `ligands_drugs/` the six drugs and bortezomib as protonated 3D SDF and PDBQT.
- `structures/` the five deposited PDB entries as downloaded.
- `scripts/` the preparation and analysis scripts, the run drivers, and every command line in order.
- `results/` the printed RMSD output, the per-mode scores as JSON, and the software versions.
- `manifest_of_contents.pdf` one row per file, with size, timestamp and what it proves.

## Reproducing a run

The runs used AutoDock Vina 1.2.5 on one CPU core, with Meeko 0.9.0 for PDBQT preparation.
The exact command lines are in `scripts/commands_as_executed.txt`. For example, the AKT1 run:

    vina --receptor receptors_pdbqt/receptor_4EKL_AKT1.pdbqt \
         --ligand ligands_native/0RF.pdbqt \
         --center_x 28.03 --center_y 5.22 --center_z 10.89 \
         --size_x 24 --size_y 20 --size_z 23 \
         --exhaustiveness 8 --num_modes 9 --seed 42 \
         --out 4EKL_0RF_e8.pdbqt

The RMSD against the crystal pose is then computed with `scripts/compute_results.py`, which builds
the reference molecule from the component dictionary bond orders with `scripts/xmol.py` and reports
a symmetry-corrected heavy-atom RMSD for every mode.

Two runs did not complete and are not counted anywhere: STAT3 at exhaustiveness 8 and at 4, both
killed before finishing. The STAT3 line above comes from a single search pass and should be
repeated before it is quoted.
