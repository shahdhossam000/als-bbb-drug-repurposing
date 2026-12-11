# GEO validation of the five hub genes

Question: are AKT1, NFKB1, STAT3, BCL2 and TNF differentially expressed in real ALS
patient tissue compared with healthy controls, at the project's thresholds
(|log2FC| >= 1.0 and FDR-adjusted p < 0.05)?

Short answer: no, not at those thresholds, in either dataset. Two of the five move
slightly and significantly in spinal cord (AKT1 down, BCL2 up, both about 15 to 22
percent), the other three do not move. The hub genes are hubs of the shared-gene
network by topology; these data do not show them as large-fold differentially
expressed genes.

## Datasets

| Dataset | Tissue | Platform | ALS | Controls | Values used |
|---|---|---|---|---|---|
| GSE112676 (van Rheenen et al. 2018) | whole blood | GPL6947 Illumina HumanHT-12 v3 | 233 | 508 | series matrix, 29,830 autosomal probes |
| GSE153960 (NYGC ALS Consortium, Prudencio et al. 2020) | spinal cord, cervical segment | GPL16791 / GPL24676 RNA-seq | 155 | 41 | RSEM gene counts, 29,959 genes after filtering |

Both downloaded from the NCBI GEO FTP on 11 December 2026, no login needed:
`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112676/matrix/`
`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/suppl/`

GSE112676 was used as the primary blood dataset because it is the largest and its
processed matrix works end to end. GSE153960 was used instead of GSE124439 because
its processed counts come as one gene-level matrix (GSE124439 publishes only a
per-sample RAW.tar, which would need assembling before any statistics). Only the
cervical spinal cord was analysed, one sample per subject, so no subject appears
twice; the ALS group is the "ALS Spectrum MND" label and controls are
"Non-Neurological Control". Samples labelled with mixed diagnoses were excluded.

## Methods actually used

GSE112676 (microarray):
- Series matrix values are already log2 and quantile normalised, and the submitter
  states they carry an SVA correction (residual correction in a linear model) and
  autosomal probes only. No further normalisation was applied.
- Two-group comparison, ALS vs control. limma itself was not available in this
  environment (no R), so limma's two-group model was reproduced in Python: pooled
  variance per probe, empirical-Bayes variance moderation (fitFDist, prior df
  estimated at 2.19), moderated t statistic, Benjamini-Hochberg FDR. A Welch t-test
  was run in parallel as a cross-check; the two agree on 29,452 of 29,830 probes at
  FDR < 0.05.
- Genes with more than one probe: every probe was tested and the probe with the
  smallest adjusted p is the one reported. Probe counts per gene: AKT1 3, NFKB1 1,
  STAT3 3, BCL2 4, TNF 1.

GSE153960 (RNA-seq):
- RSEM expected counts rounded to integers, genes with total count >= 10 and
  detected in at least 20 percent of samples kept (29,959 genes).
- DESeq2 through PyDESeq2 0.5.2, design `~ platform + group`, so the two sequencing
  batches are a covariate. Wald test ALS vs control, Benjamini-Hochberg FDR.

Thresholds in both: |log2FC| >= 1.0 and FDR < 0.05.

## Results

| Gene | GSE112676 blood log2FC | FDR | GSE153960 cord log2FC | FDR | Passes |
|---|---|---|---|---|---|
| AKT1 | -0.12 | 1.6e-04 | -0.23 | 3.7e-04 | no |
| NFKB1 | +0.01 | 0.90 | +0.01 | 0.87 | no |
| STAT3 | +0.13 | 9.6e-04 | -0.04 | 0.64 | no |
| BCL2 | +0.05 | 0.32 | +0.29 | 4.6e-04 | no |
| TNF | +0.03 | 0.26 | -0.01 | 0.98 | no |

Context for the rest of each comparison:
- Blood: 10,571 probes at FDR < 0.05, none of them with |log2FC| >= 1. The largest
  fold change in the entire matrix is 0.90.
- Spinal cord: 8,556 genes at FDR < 0.05, 126 of them also with |log2FC| >= 1
  (so the threshold is reachable in this dataset).

Reading the two datasets together: AKT1 (down) and BCL2 (up) shift in the same
direction in both, NFKB1 is flat in both, and STAT3 and TNF are null in both with
opposite sign. AKT1 and BCL2 are the only two with a significant, consistent, but
small change.

## Positive control: the spinal cord analysis does detect known ALS biology

The same DESeq2 run gives the expected motor neuron loss signature, which is what
says the pipeline and the group labels are right:

| Gene | log2FC | FDR |
|---|---|---|
| MNX1 | -1.72 | 8.0e-06 |
| SLC18A3 | -1.31 | 5.1e-04 |
| CHAT | -1.07 | 3.6e-03 |
| ISL1 | -1.02 | 1.3e-02 |
| NEFH | -0.99 | 1.5e-03 |
| NEFL | -0.78 | 2.0e-02 |
| PRPH | -0.72 | 2.6e-03 |

Glial and inflammatory markers are weaker than expected: CD44 +0.46 (FDR 2.5e-03)
is the clearest, GFAP +0.12 and SLC1A2 +0.13 are not significant, CHIT1 +0.41 is not
significant and CHI3L1 is down -0.84 (FDR 9.8e-03). The dataset shows the neuron
loss side of ALS spinal cord clearly and the gliosis side weakly, so it is a fair
test of the hub genes but not a complete model of the disease tissue.

## Limitations to state on the poster

1. The blood matrix is not raw expression. It is SVA-corrected expression on
   autosomal probes, which flattens fold changes: the whole 29,830-probe matrix
   spans log2FC -0.90 to +0.90, so a |log2FC| >= 1 threshold cannot be met by any
   gene in it. The blood result is a statement about significance and direction, not
   about fold-change size.
2. Blood is not the tissue where motor neurons die. The spinal cord dataset is the
   closer test of the hypothesis and it is the one that carries the conclusion.
3. The spinal cord comparison has 41 controls against 155 ALS samples, from
   postmortem tissue. Age, sex, postmortem interval and RNA quality are not in the
   series matrix, so no covariate adjustment for them was possible; only sequencing
   platform was modelled.
4. TNF is barely expressed in spinal cord (baseMean 5.4), so its null result says
   little either way.
5. One dataset per tissue type, and no meta-analysis across the other GEO ALS
   cohorts. The blood cohort has no ALS-mimic group in the processed matrix, so the
   comparison is ALS against healthy controls only.
6. Microarray probes are not always gene-specific, and each gene here is represented
   by one to four probes; the reported value is the best-scoring probe.

## Files

- `GEO_hub_genes_summary.csv` - the five genes side by side in both datasets.
- `GSE112676_hub_genes_DE.csv` - blood, one row per gene, with the probe used and all probe FDRs.
- `GSE112676_all_probes_DE.csv` - blood, all 29,830 probes with log2FC, Welch and moderated t, both FDRs.
- `GSE112676_samples.csv` - sample to diagnosis and sex map used.
- `GSE112676_volcano.png`, `GSE112676_hub_gene_boxplots.png`
- `GSE153960_hub_genes_DE.csv` - spinal cord, one row per gene.
- `GSE153960_all_genes_DE.csv` - spinal cord, all 29,959 tested genes with DESeq2 statistics.
- `GSE153960_samples.csv` - sample to group, platform and tissue map used.
- `GSE153960_marker_check.csv` - the positive-control panel above.
- `GSE153960_volcano.png`, `GSE153960_hub_gene_boxplots.png`
- `scripts/` - the four scripts that rebuild every table and figure from the GEO files.
