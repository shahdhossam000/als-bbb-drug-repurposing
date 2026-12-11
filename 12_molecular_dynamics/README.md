# 12_molecular_dynamics

**Status: not run.** This folder holds prepared, submission-ready inputs and the
method specification for the two complexes. It deliberately contains no
trajectories, no RMSD / RMSF / Rg / hydrogen-bond plots and no MM-PBSA numbers,
because no service we could reach would run the job in time. Anything in here
that looked like MD output would be invented, and this project does not carry
invented results.

## Why the stage is empty

The plan named WebGRO as the free route. WebGRO is not accepting work:

- Its protein-with-ligand page (simlab.uams.edu/ProteinWithLigand/) states that
  job submission has been temporarily stopped because of maintenance on the
  Ethernet switches for the Grace cluster.
- The same page states that PRODRG, the server WebGRO uses to build ligand
  topologies, is down. Without it a protein-ligand system cannot be set up at
  all.
- Registration requires an email address from an academic institution that is
  already registered with them, which is not an account that can be created on
  her behalf.

Two further points that hold even when WebGRO is healthy:

- WebGRO runs GROMOS with PRODRG ligand parameters. It does not run CHARMM36.
- WebGRO returns RMSD, RMSF, radius of gyration, hydrogen bonds and SASA. It
  does not do MM-PBSA.

So WebGRO would not have delivered the stated method or the binding free energy
even if the queue had been open.

Free routes checked, as of 11 December 2026:

| Service | Verdict |
|---|---|
| WebGRO | submissions stopped, ligand topology dependency down |
| SiBioLead | MD is a paid plan; only docking is free |
| moleculardocking.online | prepaid credits, about 22 USD for 100 ns, Amber99SB-ILDN not CHARMM36 |
| Neurosnap | paid plans |
| BioDockify | credit based, free credits are a trial |
| Athanor Bio Tools | free and no login, but needs a complete prepared GROMACS topology, which cannot be built without GROMACS |
| ChemServer | free account, but MD is done on request by hand, not self-serve |
| CCBB, University of Calicut | closest match on paper, GROMACS 2024.4 with CHARMM36 and MM-PBSA, but it is a lab service reached by email, not a portal |

She is submitting this stage on a platform herself. That run is the live one.
The files below exist so her submission takes the docking poses unchanged and
does not fail on preparation.

## What is here

```
00_inputs/    the docking complexes and poses as they are in 06_docking, plus
              the original 4EKL from the PDB, kept as evidence for the notes below
01_complexes/ two cleaned complexes ready to upload: protein chain A, ligand as
              HETATM on its own chain L, single model, waters and co-crystal removed
02_ligands/   the best pose of each drug on its own, model 1 of the nine Vina modes
03_qc/        pose quality check and the residue contacts within 4 A
```

## The two complexes

| Complex | Vina (kcal/mol) | Cavity | Protein atoms | Ligand atoms |
|---|---|---|---|---|
| AKT1 (4EKL) + Trifluoperazine | -9.2 | 1, 1663 A3 | 2685 | 28 |
| AKT1 (4EKL) + Celecoxib | -8.6 | 1, 1663 A3 | 2685 | 28 |

Receptor coordinates are identical between the two files, as they must be for
the comparison to mean anything. Both are 4EKL chain A, residues 144 to 478, 329
residues, heavy atoms only, no hydrogens.

## Pose check

Both poses sit in the ATP pocket and neither has a bad contact, so both are
usable starting structures for MD:

- Trifluoperazine: closest ligand-protein approach 3.02 A, no atom pair under
  2.0 A, 21 residues within 4 A.
- Celecoxib: closest approach 2.35 A, no atom pair under 2.0 A, 14 residues
  within 4 A. The 2.35 A is a tight contact to the Gly159 backbone and energy
  minimisation will relieve it.

ATP-site residues in contact include Lys179, Glu228, Ala230, Glu234 and Asp292.
Those are the catalytic lysine, the alphaC glutamate, the hinge alanine and the
DFG aspartate of AKT1, which is what a pose in the ATP pocket should touch. Full
list in `03_qc/contacts_within_4A.csv`.

## Three things that will break a naive submission

These are worth knowing before the files go anywhere, because each one is a
common reason a CHARMM36 or pdb2gmx preparation fails.

1. **Chain break at 307/309.** 4EKL has phospho-threonine at T308, deposited as
   the HETATM residue TPO. The docking preparation stripped all heteroatoms, so
   the phosphate is gone and residue 308 with it. The backbone now jumps from
   307 to 309. A preparation step will either break the chain there or rebuild
   the residue. Decide which you want and say so in the methods.
2. **Real disordered gap at 451/457.** Residues 452 to 456 are not in the
   crystal structure; the PDB header lists them as missing. Residues 140 to 143
   and 479 to 480 at the two termini are also missing. This is inherent to
   4EKL, not something the docking introduced, and it needs either loop
   rebuilding or an explicit statement that the gaps were left as chain breaks.
3. **Ligand naming and hydrogens.** The ligand is written as residue `UNL` on
   chain L in both files, and protonation is inconsistent: trifluoperazine has
   no explicit hydrogens, celecoxib has two. Most servers will re-protonate and
   may rename the residue, which is fine, but the file you upload and the ligand
   topology you end up simulating should be checked against each other before
   the run is trusted. The molecule itself is fixed by the docking inputs
   `06_docking/Trifluoperazine_3d.sdf` and `06_docking/Celecoxib_3d.sdf`, which
   are the structures the poses came from; parameterise against those, not
   against a residue name.

## To finish the stage

1. Upload `01_complexes/*.pdb` to whichever platform she is using, with the
   settings in `SETTINGS_molecular_dynamics.md`. Those settings are the ones in
   her plan.
2. When the runs come back, put the raw outputs in a new `04_results/` folder
   and the analysis plots beside them. The list of what each run should return
   is in the settings file.
3. Record the force field and simulation length the platform actually used. If
   it is not CHARMM36 at 100 ns, the methods section has to say what it was
   instead.
