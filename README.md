# Network-Based Hub Gene Discovery and Blood-Brain-Barrier-Aware Docking Prioritize Trifluoperazine and Celecoxib as Candidate AKT1 Inhibitors in Amyotrophic Lateral Sclerosis

Amyotrophic lateral sclerosis and neuroinflammation share a large part of their gene lists. This project asks which of those shared genes sit at the centre of the protein interaction network, and which FDA-approved drugs that already cross the blood-brain barrier act on them. Starting from the top 500 genes of each list, it narrows to 116 protein-coding genes shared by both, builds a STRING network of 800 interactions among 111 proteins with AKT1, NFKB1, STAT3, BCL2 and TNF as the hubs, screens the drugs that target those hubs for blood-brain barrier permeability, prepares and checks the docking inputs, and docks the permeable ones against AKT1. Seven of the ten drugs are predicted to cross the barrier, and the two best docking scores are trifluoperazine at -9.2 and celecoxib at -8.6 kcal/mol.

An advanced expansion then asks two harder questions. Does the same drug hold up across all five hubs rather than AKT1 alone, and are the five hubs actually differentially expressed in patient tissue? Six drugs were docked against all five hub proteins (30 runs), and the five hubs were tested in two public ALS datasets (whole blood and spinal cord). Trifluoperazine and celecoxib reach -8.0 kcal/mol or better on three of the five targets, and none of the five hubs passes a |log2FC| >= 1.0 threshold in either dataset.

Poster project for the 8th Egyptian Bioinformatics Workshop poster competition (deadline 13 December 2026).

## BioLens: the platform built from this work

This analysis has been implemented as **BioLens** (https://biolenss-ai.ai.studio), a disease-agnostic, browser-based workbench for computational drug repurposing, founded and developed by Shahd Hossam Helmy.

BioLens turns the six-step pipeline in this repository into one interactive, reproducible workflow that a researcher can point at any condition, not only ALS:

1. Dual-list gene intersection with KEGG and GO enrichment.
2. PPI network construction with MCC, Degree and Betweenness hub ranking.
3. Patient cohort validation against differential expression data (log2FC, adjusted p, volcano plots).
4. Drug mapping with ADMET properties and an optional CNS / blood-brain barrier permeability filter.
5. Multi-target docking matrix with molecular dynamics metrics and automatic force-field alerts, such as boron-containing ligands failing AutoDock Vina atom typing.
6. One-click scientific dossier export as a print-ready PDF.

What it changes for a researcher: a question that normally takes a stack of separate web tools, manual spreadsheet steps and hand-built figures becomes one pass through a single workspace, with the whole filtering cascade auditable from raw gene hits down to lead compounds. The analysis itself runs in the browser, so a lab's gene lists and screening tables are worked on locally rather than uploaded to a third-party analysis server.

The platform ships six preloaded demo domains, neurology, oncology, immunology, infectious disease, cardiology and metabolic, and the ALS and neuroinflammation study in this repository is its reference benchmark. Preset values in the platform are demonstration data, not new analyses; the numbers in this repository are the source of the ALS preset.

The repository holds the analysis behind the platform, not the platform's own source code.

## Key numbers

| Step | Result |
|---|---|
| GeneCards hits, "Amyotrophic Lateral Sclerosis" | 20,459 |
| GeneCards hits, "Neuroinflammation" | 5,611 |
| Genes kept per list, top by Relevance Score | 500 |
| Shared genes, Venny 2.1 intersection | 124 |
| Shared genes that are protein-coding, used for the network | 116 |
| STRING v12 interactions at minimum score 0.700 (high confidence) | 800 |
| Proteins in the network | 111 |
| Hub genes, CytoHubba MCC | AKT1, NFKB1, STAT3, BCL2, TNF |
| Candidate drugs screened for BBB permeability, ADMETlab 2.0 | 10 |
| Predicted BBB permeable, probability >= 0.5 | 7 of 10 |
| Best docking scores against AKT1 (PDB 4EKL, AutoDock Vina) | trifluoperazine -9.2, celecoxib -8.6 kcal/mol |
| Multi-target stage: drugs x hub proteins docked (CB-Dock3) | 6 x 5 = 30 runs, all completed |
| Drugs at -8.0 kcal/mol or better on three of the five hubs | trifluoperazine (AKT1, BCL2, TNF), celecoxib (AKT1, BCL2, TNF) |
| GEO datasets used to check the hubs | GSE112676 (blood, 233 ALS / 508 control), GSE153960 (spinal cord, 155 / 41) |
| Hub genes passing \|log2FC\| >= 1.0 and FDR < 0.05 | 0 of 5, in both datasets |

## How it was done

1. Pull the top 500 genes of the GeneCards "Amyotrophic Lateral Sclerosis" and "Neuroinflammation" searches, ranked by Relevance Score.
2. Intersect the two lists with Venny 2.1 and keep the protein-coding shared genes.
3. Build the STRING v12 network for those genes at a 0.700 confidence cut-off and rank hubs by CytoHubba MCC and degree.
4. Run Enrichr KEGG and GO enrichment on the shared genes.
5. Take the FDA-approved drugs targeting the five hubs from DGIdb, predict their BBB permeability with ADMETlab 2.0, and keep the permeable ones.
6. Prepare the five hub structures and the six drugs for docking, recording what each receptor file contains, what is stripped and what is kept, and redock each structure's own crystallised ligand to check that the engine reproduces a known pose before any drug is scored.
7. Dock each permeable drug against human AKT1 with CB-Dock3 (AutoDock Vina 1.2) and compare the scores.
8. Repeat the docking for every permeable drug against all five hub proteins (AKT1, NFKB1, STAT3, BCL2, TNF), 30 runs, and read the matrix for drugs that hold across targets.
9. Check which cavity each pose actually landed in against the reference inhibitor of each structure, so a score is not mistaken for a specific site.
10. Test the five hubs for differential expression in real ALS tissue: GSE112676 whole blood (microarray) and GSE153960 cervical spinal cord (RNA-seq).

## Figures

### STRING interaction network

![STRING v12 network of the 116 shared genes at 0.700 confidence](03_string_network/STRING_network_116genes_0700_print.svg)

STRING v12, Homo sapiens, 116 protein-coding genes at minimum interaction score 0.700: 800 interactions among 111 proteins. The other five genes have no interaction at that cut-off and do not appear. Vector export with live node labels.

### Shared genes

![Venn diagram of the two top-500 gene lists](02_venn_intersection/Venn_ALS_neuroinflammation.png)

Venny 2.1 intersection of the two top-500 lists: 376 ALS-only, 124 shared, 376 neuroinflammation-only. The original Venny screenshot is kept as `02_venn_intersection/Venny_screenshot_original.jpg`.

### Enrichment

![KEGG dot plot](04_enrichment/KEGG_dotplot.png)

Enrichr KEGG_2021_Human on the 116 shared genes. Top term: Pathways of neurodegeneration, adjusted p = 4.9e-32.

![GO biological process dot plot](04_enrichment/GO_BP_dotplot.png)

GO Biological Process 2023. Top term: Negative Regulation Of Apoptotic Process, adjusted p = 1.4e-20.

![GO molecular function dot plot](04_enrichment/GO_MF_dotplot.png)

GO Molecular Function 2023.

![GO cellular component dot plot](04_enrichment/GO_CC_dotplot.png)

GO Cellular Component 2023.

### Docking

![Docking pose in the AKT1 pocket and Vina score bar chart](06_docking/Fig_docking.png)

Best-scoring pose in the AKT1 ATP pocket, with the Vina scores of the six drugs that docked.

### Multi-target docking

![Heatmap of Vina scores for six drugs against five hub proteins](10_multitarget_docking/Fig_multitarget_heatmap.png)

CB-Dock3 blind docking, 6 drugs x 5 hub proteins, best score per target. Two drugs cross -8.0 kcal/mol on three targets: trifluoperazine (-9.2 AKT1, -8.2 BCL2, -8.9 TNF) and celecoxib (-8.6, -8.0, -8.0). Lenalidomide stays between -7.7 and -7.9 on four of the five.

### GEO validation of the hub genes

![Hub gene expression in ALS spinal cord](11_GEO_validation/GSE153960_hub_gene_boxplots.png)

![Volcano plot, ALS versus control spinal cord](11_GEO_validation/GSE153960_volcano.png)

None of the five hubs reaches |log2FC| >= 1.0 in blood or spinal cord. AKT1 is down and BCL2 is up in spinal cord by 15 to 22 percent at FDR < 1e-3, which is significant but small; NFKB1, STAT3 and TNF do not move. The hubs are hubs by network topology, not by large expression change.

## Folder map

- 01_gene_lists — GeneCards exports (ALS, Neuroinflammation) and the top-500 gene lists used.
- 02_venn_intersection — the 124 shared genes (116 protein-coding, used for the network).
- 03_string_network — STRING network edges (confidence 0.700, Homo sapiens), node degrees, top-5 hub genes.
- 04_enrichment — Enrichr KEGG and GO results (tables + dot plots).
- 05_drugs_BBB_screening — FDA-approved drugs from DGIdb for the hub genes, SMILES, ADMETlab 2.0 BBB calls.
- 05b_pre_docking_validation — the pre-docking record: what each receptor entry contains, the protein and ligand preparation, and a redocking control against each structure's own crystallised ligand, with the run logs, poses and the report (Pre-Docking_Preparation_and_Validation.pdf).
- 06_docking — 3D ligands, docking output against AKT1 (PDB 4EKL), Docking_results.csv and Fig_docking.png.
- 09_scripts — the two scripts that rebuild the Venn figure and the docking figure from the raw data.
- 10_multitarget_docking — the 30-run matrix: per-target folders with pose, complex and cavity table, cleaned receptors, master and cavity CSVs, the STAT3 SH2 pass, heatmap (PNG + PDF) and RESULTS_NOTE.md.
- 11_GEO_validation — the two differential expression analyses: hub-gene and full DE tables, sample maps, figures, README_GEO_validation.md and the six scripts that rebuild it.
- 12_molecular_dynamics — prepared MD inputs (two upload-ready complexes), separated ligands, pose QC, the protocol to request, and a README stating that no MD has been run yet.

## Methods (what was actually run)

1. GeneCards (accessed 11 Dec 2026): search "Amyotrophic Lateral Sclerosis" (20,459 hits) and "Neuroinflammation" (5,611 hits), ranked by Relevance Score, top 500 kept for each.
2. Venny 2.1 intersection of the two lists: 376 ALS-only, 376 neuroinflammation-only, 124 shared.
3. STRING v12, multiple proteins, Homo sapiens, minimum interaction score 0.700 (high confidence): 116 protein-coding shared genes in, 800 interactions, 111 proteins in the network. Hub genes ranked by CytoHubba MCC (maximal clique centrality) and by degree.
4. Enrichr (KEGG_2021_Human, GO_BP/MF/CC 2023) on the 116 shared genes, FDR-adjusted p-values.
5. DGIdb for FDA-approved drugs targeting the five hub proteins; canonical SMILES from PubChem; BBB permeability predicted with ADMETlab 2.0 (probability >= 0.5 = BBB+).
6. Molecular docking with CB-Dock3 (AutoDock Vina 1.2; CB-Dock2's upload endpoint was down, CB-Dock3 is the same lab's current server), blind docking of each BBB+ drug against human AKT1 (PDB 4EKL, 2.0 A, heteroatoms stripped), Vina scores compared. Bortezomib failed ligand preparation twice and has no score.
7. Multi-target docking, same server and settings: AKT1 4EKL, NFKB1 1NFK (p50 homodimer), STAT3 6NJS chain A, BCL2 6O0K, TNF 2AZ5 (all four protomers, as deposited). Waters, heteroatoms and non-standard residues stripped; five default cavities per target; best score per drug-target kept. The AKT1 column is the first stage's own result, and the AKT1 runs were repeated in the batch as a comparability check (scores moved 0.0 to 0.7 kcal/mol).
8. Cavity assignment by contact-residue overlap with each structure's reference inhibitor: AKT1 cavity 1 = ATP site (21/21 GDC0068 contacts), BCL2 cavity 2 = BH3 groove (15/22 venetoclax contacts), TNF cavities 3 and 5 = the SPD-304 subunit interfaces (20/40 each). STAT3's five default cavities are not the SH2 pocket, so a second pass requesting 20 cavities located it as cavities 11 and 15.
9. GEO validation. GSE112676 blood: series matrix already log2 and quantile normalised with the submitter's SVA correction, two-group comparison reproduced in Python as limma's model (empirical-Bayes moderation, prior df 2.19) plus a Welch cross-check, BH FDR. GSE153960 spinal cord: RSEM counts, DESeq2 via PyDESeq2 0.5.2 with `~ platform + group` so the two sequencing batches are a covariate. Thresholds in both: |log2FC| >= 1.0 and FDR < 0.05. As a positive control the spinal cord run recovers the expected motor neuron loss signature.

## Notes

- 6 of the 116 shared genes (GBA1, HEXB, PEX1, AQP4, ABCD1, GPX1) have no interactions at the 0.700 cut-off and do not appear in the network.
- PubChem has no 3D conformer for bortezomib; its 3D structure was generated from the SMILES with RDKit (ETKDG + MMFF).
- GeneCards free text and Neuroinflammation as a term are broad; the top-500 cut-off is the one stated in the project roadmap.
- The STAT3 column of the multi-target matrix is not a claim about the SH2 domain. Blind docking over the five default cavities lands on surface grooves of the coiled-coil and DNA-binding domains; the SH2 pocket is small and shallow in 6NJS and only appears when 20 cavities are requested, where the best score is lenalidomide -6.2 and trifluoperazine -6.0. Read strictly, none of the six drugs docks well into STAT3's SH2 site.
- Multi-target scores are Vina scoring-function estimates, not binding free energies; differences under about 1 kcal/mol are not meaningful. Receptors are rigid, waters are removed, and taking each drug's best score across five cavities favours it slightly compared with one fixed pocket. Nothing here is validated experimentally.
- The GEO result is a null at the project's fold-change threshold, and it is reported as such: the five hubs are hubs of the shared-gene network by topology, not genes with large expression change in patient tissue. Blood and spinal cord are different tissues from the same disease, and both datasets are bulk tissue, so cell-type loss can be diluted.
- No molecular dynamics has been run. 12_molecular_dynamics holds prepared inputs and the protocol; the run is done on a web server and the results are not in this repository yet.
- The printed A0 poster and the submitted abstract are not part of this repository.

## Figures in the project (and what each one is for)

| File | Made by | Purpose |
|---|---|---|
| 02_venn_intersection/Venn_ALS_neuroinflammation.png | redrawn here from the two 500-gene lists | clean poster version of the Venny 2.1 result (376 / 124 / 376) |
| 02_venn_intersection/Venny_screenshot_original.jpg | her screenshot | the original Venny 2.1 page, kept as evidence |
| 03_string_network/STRING_network_high_res.jpg | her STRING export | the original STRING network image (111 proteins, 0.700), kept as the first export |
| 03_string_network/STRING_network_116genes_0700_print.svg | STRING, re-exported at print resolution from the same 116 genes at 0.700 | the network used for the printed poster, kept in this folder as the vector version with live labels; the 4216 x 4016 px raster (424.9 ppi at 252 mm) is the one embedded in the poster PDF; same 800 interactions between 111 proteins |
| 03_string_network/string_interactions.tsv, string_node_degrees.tsv | her STRING exports | the raw network edges and node degrees behind the hub ranking |
| 04_enrichment/KEGG_dotplot.png, GO_BP_dotplot.png, GO_MF_dotplot.png, GO_CC_dotplot.png | Enrichr output | enrichment dot plots, one per library |
| 05_drugs_BBB_screening/ADMETlab2_results_page_10_molecules.png | ADMETlab 2.0 results page | shows the batch run scored 10 molecules with 0 invalid, the evidence behind the BBB table |
| 06_docking/Fig_docking.png | built here from the docked complex | poster figure: best pose in the ATP pocket + Vina score bar chart |

## Notes on what is and is not in the folder

- 05_drugs_BBB_screening: the ADMETlab 2.0 batch screening was re-run properly (ten SMILES, one per line, 10 molecules, 0 invalid) and the complete server export is saved as ADMETlab2_full_export_10drugs.csv (drug name added) and ADMETlab2_full_export_10drugs_raw.csv (untouched, 10 rows x 89 endpoints). ADMETlab2_BBB_table_10drugs.csv is the clean BBB table in input order and ADMETlab2_results_page_10_molecules.png is the results page. Every BBB probability reproduced the first run exactly; BBB_screening_results.csv keeps the hub-gene and PubChem CID columns and agrees with it.
- 06_docking holds, for each of the six drugs that scored, the ligand pose (.pdb and .mol2) and the full complex with 4EKL. Docking_results.csv is the master table (drug, hub gene, BBB, Vina score, cavity, pose and complex file names, status); Docking_cavity_details.csv is CB-Dock's own cavity report with the search box. Bortezomib has no pose and no score. Four attempts were made on the same receptor and settings: the original 3D SDF twice (server returned 'docking error!' with an empty result table), a rebuilt MOL2 and a rebuilt PDB with explicit elements (both rejected with 'failed to detect the number of rotatable bonds'), and the ligand drawn from SMILES directly on the server ('docking error!' again). The pattern points at the boronic acid: AutoDock Vina's atom typing has no boron type, so the ligand fails preparation or scoring. Other services were rejected as non-comparable (DockThor and SwissDock need sign-in and use their own scoring functions; MTiAutoDock reports AutoDock4 energy, not Vina). No boron was retyped as carbon and no substitute molecule was docked. Each pose .pdb holds nine ranked models (Vina's nine binding modes); MODEL 1 is the pose whose score is in the table, and the .mol2 is that same best pose on its own.
- 09_scripts holds the two scripts that rebuild the Venn figure and the docking figure from the raw data.

## Contact

Shahd Hossam Helmy
Department of Biotechnology and Genetic Engineering, Faculty of Science, Helwan National University
