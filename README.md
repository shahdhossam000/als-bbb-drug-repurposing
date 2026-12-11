# Machine Learning-Guided BBB Permeability Screening and Network Pharmacology for Drug Repurposing in ALS-Associated Neuroinflammation

Poster project for the 8th Egyptian Bioinformatics Workshop poster competition (deadline 13 December 2026).

## Folder map
- 01_gene_lists — GeneCards exports (ALS, Neuroinflammation) and the top-500 gene lists used.
- 02_venn_intersection — the 124 shared genes (116 protein-coding, used for the network).
- 03_string_network — STRING network edges (confidence 0.700, Homo sapiens), node degrees, top-5 hub genes.
- 04_enrichment — Enrichr KEGG and GO results (tables + dot plots).
- 05_drugs_BBB_screening — FDA-approved drugs from DGIdb for the hub genes, SMILES, ADMETlab 2.0 BBB calls.
- 06_docking — 3D ligands, docking output against AKT1 (PDB 4EKL), Docking_results.csv and Fig_docking.png.
- 07_poster — the final A0 poster: print PDF, screen preview and the editable PowerPoint.
- 08_abstract — the submitted abstract.

## Methods (what was actually run)
1. GeneCards (accessed 11 Dec 2026): search "Amyotrophic Lateral Sclerosis" (20,459 hits) and "Neuroinflammation" (5,611 hits), ranked by Relevance Score, top 500 kept for each.
2. Venny 2.1 intersection of the two lists: 376 ALS-only, 376 neuroinflammation-only, 124 shared.
3. STRING v12, multiple proteins, Homo sapiens, minimum interaction score 0.700 (high confidence): 116 protein-coding shared genes in, 800 interactions, 111 proteins in the network. Hub genes ranked by CytoHubba MCC (maximal clique centrality) and by degree.
4. Enrichr (KEGG_2021_Human, GO_BP/MF/CC 2023) on the 116 shared genes, FDR-adjusted p-values.
5. DGIdb for FDA-approved drugs targeting the five hub proteins; canonical SMILES from PubChem; BBB permeability predicted with ADMETlab 2.0 (probability >= 0.5 = BBB+).
6. Molecular docking with CB-Dock3 (AutoDock Vina 1.2; CB-Dock2's upload endpoint was down, CB-Dock3 is the same lab's current server), blind docking of each BBB+ drug against human AKT1 (PDB 4EKL, 2.0 A, heteroatoms stripped), Vina scores compared. Bortezomib failed ligand preparation twice and has no score.

## Notes
- 6 of the 116 shared genes (GBA1, HEXB, PEX1, AQP4, ABCD1, GPX1) have no interactions at the 0.700 cut-off and do not appear in the network.
- PubChem has no 3D conformer for bortezomib; its 3D structure was generated from the SMILES with RDKit (ETKDG + MMFF).
- GeneCards free text and Neuroinflammation as a term are broad; the top-500 cut-off is the one stated in the project roadmap.

## The poster (07_poster)
- ALS_A0_poster_print.pdf — the final A0 poster, 841 x 1189 mm portrait, print-ready.
- ALS_A0_poster_preview.png — 3000 x 4241 px preview of the same layout for screen review.
- ALS_A0_poster_editable.pptx — A0 portrait PowerPoint with every text block live and editable, the eight figures placed as images at print size, and the section pills, rules, tint panels and table rebuilt as native shapes (188 shapes, 138 editable text boxes). Fonts are Cambria and Calibri, the substitutes for the Caladea and Carlito used in the PDF, so text reflows slightly on a machine without those two.
- Design: white background with navy (#0B2545) and teal (#0E7C86), sections 1 Background, 2 Aim and objectives, 3 Materials and methods, 4 Results, 5 Conclusion, 6 Limitations in three columns over a references and workshop band.
- The STRING network on the poster is the re-exported 4216 x 4016 px version (424.9 ppi at 252 mm), not the 1216 x 1280 px first export, so the panel is sharp at A0.

## Figures in the project (and what each one is for)
| File | Made by | Purpose |
|---|---|---|
| 02_venn_intersection/Venn_ALS_neuroinflammation.png | redrawn here from the two 500-gene lists | clean poster version of the Venny 2.1 result (376 / 124 / 376) |
| 02_venn_intersection/Venny_screenshot_original.jpg | her screenshot | the original Venny 2.1 page, kept as evidence |
| 03_string_network/STRING_network_high_res.jpg | her STRING export | the original STRING network image (111 proteins, 0.700), kept as the first export |
| 03_string_network/STRING_network_116genes_0700_print.svg | STRING, re-exported at print resolution from the same 116 genes at 0.700 | the network used on the poster, kept in this folder as the vector version with live labels; the 4216 x 4016 px raster (424.9 ppi at 252 mm) is the one embedded in the poster PDF; same 800 interactions between 111 proteins |
| 03_string_network/string_interactions.tsv, string_node_degrees.tsv | her STRING exports | the raw network edges and node degrees behind the hub ranking |
| 04_enrichment/KEGG_dotplot.png, GO_BP_dotplot.png, GO_MF_dotplot.png, GO_CC_dotplot.png | Enrichr output | enrichment dot plots, one per library |
| 05_drugs_BBB_screening/ADMETlab2_results_page_10_molecules.png | ADMETlab 2.0 results page | shows the batch run scored 10 molecules with 0 invalid, the evidence behind the BBB table |
| 06_docking/Fig_docking.png | built here from the docked complex | poster figure: best pose in the ATP pocket + Vina score bar chart |

## Notes on what is and is not in the folder
- 05_drugs_BBB_screening: the ADMETlab 2.0 batch screening was re-run properly (ten SMILES, one per line, 10 molecules, 0 invalid) and the complete server export is saved as ADMETlab2_full_export_10drugs.csv (drug name added) and ADMETlab2_full_export_10drugs_raw.csv (untouched, 10 rows x 89 endpoints). ADMETlab2_BBB_table_10drugs.csv is the clean BBB table in input order and ADMETlab2_results_page_10_molecules.png is the results page. Every BBB probability reproduced the first run exactly; BBB_screening_results.csv keeps the hub-gene and PubChem CID columns and agrees with it.
- 06_docking holds, for each of the six drugs that scored, the ligand pose (.pdb and .mol2) and the full complex with 4EKL. Docking_results.csv is the master table (drug, hub gene, BBB, Vina score, cavity, pose and complex file names, status); Docking_cavity_details.csv is CB-Dock's own cavity report with the search box. Bortezomib has no pose and no score. Four attempts were made on the same receptor and settings: the original 3D SDF twice (server returned 'docking error!' with an empty result table), a rebuilt MOL2 and a rebuilt PDB with explicit elements (both rejected with 'failed to detect the number of rotatable bonds'), and the ligand drawn from SMILES directly on the server ('docking error!' again). The pattern points at the boronic acid: AutoDock Vina's atom typing has no boron type, so the ligand fails preparation or scoring. Other services were rejected as non-comparable (DockThor and SwissDock need sign-in and use their own scoring functions; MTiAutoDock reports AutoDock4 energy, not Vina). No boron was retyped as carbon and no substitute molecule was docked. Each pose .pdb holds nine ranked models (Vina's nine binding modes); MODEL 1 is the pose whose score is in the table, and the .mol2 is that same best pose on its own.
- 09_scripts holds the two scripts that rebuild the Venn figure and the docking figure from the raw data.
