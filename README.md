# CSF CD4+ T cells in MS: CITE-seq analysis of RUNX2 in Teff vs Treg

R/Seurat scripts for CITE-seq of cerebrospinal-fluid (CSF) CD4+ T cells from multiple sclerosis (MS) patients,
focused on RUNX2 in FOXP3- effector T cells (Teff) versus FOXP3+ regulatory T cells (Treg).

> Scripts only. No raw or processed data are included. See [Inputs](#inputs).

## Data

- GEO [GSE286068](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286068) (Nature Communications 2025, article 41467-2025-57002).
- Individual sorted-CD4+ CSF CITE-seq libraries `GSM8717331`-`GSM8717345` (RNA + ADT). Multiplexed pools (`GSM8717346` onwards) are excluded.
- MS donors (10): RR-MS `GSM8717334, 335, 339, 345`; PP-MS `GSM8717333, 336, 341, 342, 343`; SP-MS `GSM8717331`.
  PP-MS and SP-MS are pooled as "PP-MS (+ SP-MS)" in subgroup analyses.
- Clusters are referred to by their Seurat cluster number. In the final CD4 RNA clustering, cluster 5 is the FOXP3+ Treg
  cluster and all other clusters are Teff.

## Scripts

Run in order from the project root. Each script reads the output of earlier ones from `objects/`.

| Script | Step | What it does |
|---|---|---|
| `01_load_qc_individual_samples.R` | 1 | Reads the 10x RNA + ADT matrices, adds sample/patient metadata, QC (200-5000 genes, <=20% mito, >=5 ADT features) |
| `02_adt_clustering_identify_cd4.R` | 1 | CLR-normalises ADT, clusters on protein, uses lineage markers (high CD4; low CD8, CD14, CD19, CD56) to select the CD4 T cell clusters `0, 1, 3, 4, 6` |
| `03_rna_integration_clustering_markers.R` | 1 | On the CD4 subset: per-sample SCTransform v2, RPCA integration (12 PCs), clustering (res 0.4), RNA UMAP, cluster markers |
| `04_ms_subset_umap_teff_treg.R` | 1 | Subsets to MS donors; UMAPs of Teff vs Treg (FOXP3 status), RUNX2 and RORA |
| `05_pseudobulk_deseq2_treg_vs_teff.R` | 2 | Sums raw RNA counts per donor x {Teff, Treg} into pseudosamples, DESeq2 Treg vs Teff (positive log2FC = higher in Treg), volcano plot |
| `06_runx2_in_teff_by_rora_rorc_bhlhe40_cxcr6.R` | 3 | In MS Teff cells, gene+ (SCT > 0) vs gene- for RORA, RORC, BHLHE40, CXCR6: per-donor % RUNX2+ and mean RUNX2, paired dot plots, paired Wilcoxon signed-rank |
| `07_tf_runx2_tcpm_correlation_per_donor.R` | 4 | Per donor, TF+ and RUNX2+ cells for BATF, JUNB, TCF7: log1p(TCPM) TF vs RUNX2, Pearson r, R^2, p |
| `08_gsva_runx2_myc_ifn_all_clusters.R` | 5 | GSVA of RUNX2-activated, RUNX2-repressed, MYC-target and IFN-response sets across all clusters; correlation of gene-set scores across clusters |

Pseudobulk units differ between analyses:

- **DESeq2 (script 05):** raw RNA counts are summed per donor per compartment (e.g. `GSM8717333__Teff`).
- **GSVA (script 08):** log-normalised SCT expression is averaged per cluster, with MS donors pooled
  (one column per cluster, not per donor).

Notes on the individual analyses:

- Script 06: donor x gate groups need at least 5 cells; the paired test needs at least 3 donors with both groups.
  Subgroups are all MS, RR-MS and PP-MS (+ SP-MS).
- Script 07: TCPM = raw count / total UMI per cell x 1e6. Donors with fewer than 10 qualifying cells are skipped.
- Script 08: GSVA uses a Gaussian kernel on the genes x clusters matrix. Scores are relative between clusters.

## Inputs

Not included. Place in the project root (`CITESEQ_BASE_DIR`):

| File | Source |
|---|---|
| `GSM87173xx_LIB_*_{matrix.mtx,barcodes.tsv,features.tsv}.gz` | GEO GSE286068 |
| `GSE286068_GSM_to_condition_mapping.csv` | GEO GSE286068 |
| `41467_2025_57002_MOESM34_ESM.xlsx` | Supplementary table of the paper (donor metadata) |
| `Concordant_all_padj05.csv` | RUNX2 overexpression/knockdown bulk RNA-seq (separate repository), used by script 08. Needs columns `gene` and `concordance` (`OE_up_KD_down` = RUNX2-activated, `OE_down_KD_up` = RUNX2-repressed). Override the location with `RUNX2_SIGNATURE_CSV` |

`objects/` and `plots/` are created under the project root.

## Running

```r
Sys.setenv(CITESEQ_BASE_DIR = "path/to/project_root")                 # defaults to the working directory
Sys.setenv(RUNX2_SIGNATURE_CSV = "path/to/Concordant_all_padj05.csv") # optional, script 08
```

Scripts 04-08 each read `objects/seu_step3_CD4_merged.rds`, created by script 03.

## Requirements

R with `Seurat` (v5), `SeuratObject`, `dplyr`, `tibble`, `ggplot2`, `patchwork`, `cowplot`, `data.table`, `readr`, `readxl`,
`scales`, `RColorBrewer`, `Matrix`, `pheatmap`, `ggrepel`, `DESeq2` (Bioconductor), `GSVA` (Bioconductor, >= 1.50) and
optionally `msigdbr` (a curated MYC/IFN gene list is used if it is missing). The merged object is about 1 GB on disk, so
scripts 03-08 need substantial memory.
