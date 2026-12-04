---
name: csf-cd4-ms-runx2-analysis
description: Run, modify or explain the CSF CD4+ T cell CITE-seq (GSE286068) MS analysis of RUNX2 in Teff vs Treg: ADT-based CD4 identification, RNA clustering, pseudobulk DESeq2, RORA/RORC/BHLHE40/CXCR6 gating, TF-vs-RUNX2 TCPM correlation, and GSVA of RUNX2 gene sets across clusters. Use when working with the numbered R scripts in scripts/.
---

# CSF CD4+ T cell MS analysis (RUNX2)

Seurat v5 / R pipeline in `scripts/`, run in numeric order. Full description in the repo `README.md`.

## Ground rules

- Run from a project root set by `CITESEQ_BASE_DIR` (default: working directory). Scripts read and write `objects/` and
  `plots/` under it. Raw data are not in the repo (see README "Inputs").
- Scripts 04-08 load `objects/seu_step3_CD4_merged.rds`, created by script 03.
- This is CITE-seq: script 02 uses ADT (protein) clustering to identify CD4 T cells, and all later analysis is RNA only.
- **Treg = Seurat cluster 5 (FOXP3+); Teff = all other clusters.** Hard-coded as `seurat_clusters == "5"`.
  Re-verify if clustering is re-run. Clusters are kept as their numbers.
- **MS donors** = groups `RR-MS`, `PP-MS`, `SP-MS` (10 donors). PP-MS and SP-MS are pooled in subgroup analyses.
- When asked to "organise" or "run", point to the existing script. Do not change analysis logic.

## Scripts

| Script | Purpose | Key detail |
|---|---|---|
| `01_load_qc_individual_samples.R` | Load GSM8717331-345, QC | 200-5000 genes, <=20% mito, >=5 ADT features; saves `seu_step1_individual.rds` |
| `02_adt_clustering_identify_cd4.R` | ADT clustering, CD4 subset | CLR (margin 2), 12 PCs, res 0.4; CD4 ADT clusters `0,1,3,4,6`; saves `seu_step2_CD4_subset.rds` |
| `03_rna_integration_clustering_markers.R` | RNA clustering of CD4 cells | SCTransform v2 per sample, RPCA, 12 PCs, res 0.4, `FindAllMarkers`; saves `seu_step3_CD4_merged.rds` |
| `04_ms_subset_umap_teff_treg.R` | MS subset and UMAPs | FOXP3 status, RUNX2, RORA; Teff vs Treg UMAP |
| `05_pseudobulk_deseq2_treg_vs_teff.R` | Pseudobulk DESeq2 and volcano | Sum raw counts per donor x compartment; contrast Treg vs Teff |
| `06_runx2_in_teff_by_rora_rorc_bhlhe40_cxcr6.R` | RUNX2 by gene+/gene- in Teff | `run_gate_analysis()`; SCT > 0; paired Wilcoxon |
| `07_tf_runx2_tcpm_correlation_per_donor.R` | TF vs RUNX2 correlation | BATF, JUNB, TCF7; TF+ and RUNX2+ cells; Pearson |
| `08_gsva_runx2_myc_ifn_all_clusters.R` | GSVA across all clusters | Needs `Concordant_all_padj05.csv` (`RUNX2_SIGNATURE_CSV`) |

## Method facts to get right when describing results

- **DESeq2 pseudobulk:** raw counts from the `RNA` assay `counts` layer, **summed** (`Matrix::rowSums`) over all cells of a
  donor within a compartment. Pseudosample ID = `<GSM>__<Teff|Treg>` (up to 10 donors x 2). Genes with total count 0 are
  dropped, then genes with total < 10. Positive log2FC = higher in Treg. padj threshold 0.05.
- **Gating (script 06):** positive means SCT log-normalised expression > 0 (equivalent to raw count > 0). Donor x gate rows
  need >=5 cells; paired tests need >=3 donors with both groups. Test = paired Wilcoxon signed-rank (`exact = FALSE`).
  Metrics: % RUNX2+ cells and mean RUNX2 SCT expression, per donor.
- **TCPM correlation (script 07):** TCPM = raw count / total UMI per cell x 1e6, then `log1p`. Cells must be TF > 0 and
  RUNX2 > 0. Pearson via `cor.test`; donors with <10 qualifying cells are skipped.
- **GSVA (script 08):** input matrix is the **mean of SCT log-normalised expression across all cells in each cluster**
  (MS donors pooled), not summed or averaged raw counts. Four sets are scored separately: RUNX2-activated (OE up, KD down),
  RUNX2-repressed (OE down, KD up), Hallmark MYC targets V1, Hallmark IFN alpha + gamma. Each cluster is one "sample", so
  scores are relative between clusters and the heatmap is row z-scored. The cross-gene-set correlation is Pearson across
  clusters.

## Typical tasks

- **Re-run one step:** set `CITESEQ_BASE_DIR`, confirm `objects/seu_step3_CD4_merged.rds` exists, `source()` the script.
- **Add a gene to the gating analysis:** add a `run_gate_analysis(gate_gene = ..., pos_colour = ..., neg_colour = ...)`
  call at the bottom of script 06. The gene must exist in the SCT assay.
- **Change volcano labels:** edit `label_treg_genes` / `label_teff_genes` in script 05.
- **Change which TFs are correlated:** edit `tf_genes` near the top of script 07.

## Pitfalls

- The CD4 ADT clusters in script 02 were chosen by inspecting the ADT lineage dot plot (high CD4, low CD8/CD14/CD19/CD56).
  Do not assume they are right for new data.
- Script 08 requires the `GSVA` package and the RUNX2 concordant-gene CSV from the separate OE/KD repository.
- Large objects: script 03 raises `future.globals.maxSize` to 12 GiB.
