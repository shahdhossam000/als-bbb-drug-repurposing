# Molecular dynamics: settings to request

This is the protocol from her plan, written out so the run she submits on a
platform can be reported accurately and reproduced. Nothing in this file has
been executed here.

## System

| Item | Value |
|---|---|
| Receptor | Human AKT1 kinase domain, PDB 4EKL chain A, residues 144-478 |
| Ligand 1 | Trifluoperazine, best docking pose, Vina -9.2 kcal/mol |
| Ligand 2 | Celecoxib, best docking pose, Vina -8.6 kcal/mol |
| Input files | `01_complexes/AKT1_4EKL_Trifluoperazine_pose-9.2_MDinput.pdb` and `AKT1_4EKL_Celecoxib_pose-8.6_MDinput.pdb` |
| Solvated size | about 44,000 atoms in a 7.0 x 7.4 x 8.4 nm box with 1.2 nm padding, estimate from the protein extents |

The size matters for one practical reason: WebGRO caps systems at 150,000 atoms,
so this complex fits with room to spare if that route ever reopens.

## Protocol as specified

| Stage | Setting |
|---|---|
| Force field | CHARMM36 for protein, CHARMM general force field for the ligand |
| Water | TIP3P |
| Ions | 0.15 M NaCl, neutralised |
| Energy minimisation | steepest descent then conjugate gradient, converged |
| Equilibration 1 | NVT, 310 K, position restraints on heavy atoms |
| Equilibration 2 | NPT, 1 bar, restraints released |
| Production | 100 ns, 310 K, 1 bar |
| Timestep | 2 fs with LINCS on hydrogen bonds |
| Electrostatics | PME, real-space cut-off 1.2 nm |
| Trajectory writing | every 10 ps, so 10,000 frames per 100 ns |

If the platform will not accept some of these, note which and what it used
instead. A methods section that says "100 ns, CHARMM36, 310 K, 1 bar, TIP3P,
0.15 M NaCl" has to be true of the run behind it.

## Analyses to collect from each complex

| Quantity | What it is for |
|---|---|
| Backbone RMSD | whether the kinase domain stays folded and when it plateaus |
| Ligand RMSD | whether the drug stays in the ATP pocket, the single most important plot here |
| RMSF per residue | which loops move, and whether the ATP-site residues are stable |
| Radius of gyration | overall compactness over time |
| Hydrogen bonds, protein to ligand | whether the contacts that docking found survive |
| MM-PBSA binding free energy | one number per complex, for ranking the two drugs |

## Reading the results when they arrive

Three checks decide whether a run is worth reporting.

1. **RMSD plateau.** Backbone RMSD should rise for the first few nanoseconds and
   then flatten. If it is still climbing at the end, the trajectory is not
   equilibrated and the last part should not be quoted as a stable structure.
2. **Ligand RMSD.** A drug that drifts out of the pocket has a large ligand RMSD
   and a meaningless MM-PBSA number. Say so rather than reporting the energy
   anyway.
3. **Contact survival.** Compare the hydrogen bonds in the trajectory against
   the contacts found by docking (Lys179, Glu228, Ala230, Asp292 for
   trifluoperazine; Gly159, Leu156, Glu234 for celecoxib). Contacts that persist
   are the real result; contacts that vanish in the first 5 ns were docking
   artefacts.

## MM-PBSA, and what it does not tell you

MM-PBSA here is a single-trajectory estimate: complex, receptor and ligand
snapshots all come from the same simulation, and the entropy term is normally
omitted. That is standard for ranking two compounds against each other and it is
not an experimental binding affinity. Two limits worth writing down:

- The absolute value carries a large uncertainty, often several kcal/mol. Only
  the difference between the two complexes should be interpreted.
- Charged ligands, and trifluoperazine carries a protonated piperazine nitrogen
  at physiological pH, have large cancelling electrostatic and polar solvation
  terms, which amplifies small errors. Check which protonation state the
  platform used for trifluoperazine before comparing it with celecoxib.

## What this stage cannot claim without the runs

No statement about complex stability, no claim that either drug forms a stable
complex with AKT1 over 100 ns, and no binding free energy. Until the trajectories
exist, the project can say the poses were prepared for MD and that the runs are
outstanding, and nothing more.
