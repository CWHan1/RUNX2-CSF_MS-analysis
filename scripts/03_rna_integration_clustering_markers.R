# RNA analysis of the CD4+ T cell subset: per-sample SCTransform, RPCA integration, clustering, markers
#
# Starting from the CD4 T cells identified by ADT clustering, all downstream analysis is RNA only.
# Output cluster numbers are kept as Seurat cluster IDs; cluster 5 = FOXP3+ Treg, all other clusters = Teff.
#
# Input:  objects/seu_step2_CD4_subset.rds
# Output: objects/seu_step3_CD4_merged.rds, objects/CD4_cluster_markers_RNA.csv,
#         objects/CD4_top5_markers.csv, plots/rna_elbowplot.*, plots/rna_umap_overview.*

library(Seurat)
library(SeuratObject)
library(ggplot2)
library(patchwork)
library(dplyr)
library(data.table)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(objects_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)

options(future.globals.maxSize = 12 * 1024^3)  # 12 GiB - needed for large object

cd4_seu <- readRDS(file.path(objects_dir, "seu_step2_CD4_subset.rds"))
cat("CD4 subset loaded:", ncol(cd4_seu), "cells\n")

# ---- Split CD4 subset into per-sample list ----
# Required for per-sample SCTransform before integration
cat("\nSplitting CD4 subset by sample for SCTransform...\n")
cd4_list <- SplitObject(cd4_seu, split.by = "GSM_prefix")
cat("Samples in CD4 subset:", length(cd4_list), "\n")

# Remove samples with too few cells for SCTransform (minimum 50)
cell_counts_cd4 <- sapply(cd4_list, ncol)
cat("Cells per sample in CD4 subset:\n")
print(cell_counts_cd4)

low_samples <- names(cell_counts_cd4)[cell_counts_cd4 < 50]
if (length(low_samples) > 0) {
  cat("WARNING: Removing samples with <50 CD4 cells:",
      paste(low_samples, collapse = ", "), "\n")
  cd4_list <- cd4_list[!names(cd4_list) %in% low_samples]
}

# ---- SCTransform per sample ----
cat("\nRunning SCTransform (RNA) on each CD4 sample...\n")
cd4_list <- lapply(names(cd4_list), function(nm) {
  cat("  SCTransform:", nm, "(", ncol(cd4_list[[nm]]), "cells)\n")
  SCTransform(cd4_list[[nm]], assay = "RNA",
              vst.flavor = "v2", verbose = FALSE)
})
names(cd4_list) <- sapply(cd4_list, function(x) x$GSM_prefix[1])

# ---- Merge ----
cat("\nMerging CD4 SCT objects...\n")
cd4_merged <- merge(
  cd4_list[[1]],
  y            = cd4_list[-1],
  add.cell.ids = names(cd4_list),
  project      = "CSF_CD4_MS_RNA"
)
cat("CD4 merged:", ncol(cd4_merged), "cells\n")

# ---- RPCA integration ----
cat("\nSelecting SCT integration features...\n")
integration_features <- SelectIntegrationFeatures(
  object.list = cd4_list,
  nfeatures   = 3000
)

cat("Running RNA PCA...\n")
cd4_merged <- RunPCA(
  cd4_merged,
  assay          = "SCT",
  features       = integration_features,
  reduction.name = "pca",
  verbose        = FALSE
)

# Elbow plot used to choose n_rna_dims
p_elbow_rna <- ElbowPlot(cd4_merged, reduction = "pca", ndims = 50)
ggsave(file.path(plots_dir, "rna_elbowplot.pdf"),
       p_elbow_rna, width = 7, height = 4)
ggsave(file.path(plots_dir, "rna_elbowplot.png"),
       p_elbow_rna, width = 7, height = 4, dpi = 150)

n_rna_dims <- 12

cat("Integrating RNA with RPCA...\n")
cd4_merged <- IntegrateLayers(
  object               = cd4_merged,
  method               = RPCAIntegration,
  normalization.method = "SCT",
  features             = integration_features,
  orig.reduction       = "pca",
  new.reduction        = "integrated.rpca",
  k.weight             = 50,
  verbose              = TRUE
)

# ---- Clustering and UMAP ----
cat("Finding neighbours (RNA integrated.rpca, dims 1:", n_rna_dims, ")...\n")
cd4_merged <- FindNeighbors(
  cd4_merged,
  reduction = "integrated.rpca",
  dims      = 1:n_rna_dims,
  verbose   = FALSE
)

cat("Available graphs:", paste(names(cd4_merged@graphs), collapse = ", "), "\n")

cd4_merged <- FindClusters(
  cd4_merged,
  graph.name = "SCT_snn",   # RNA-based graph from integrated.rpca
  resolution = 0.4,
  verbose    = FALSE
)

cat("CD4 RNA clusters found:", length(levels(cd4_merged$seurat_clusters)), "\n")
print(table(cd4_merged$seurat_clusters))

cat("Running RNA UMAP...\n")
cd4_merged <- RunUMAP(
  cd4_merged,
  reduction      = "integrated.rpca",
  dims           = 1:n_rna_dims,
  reduction.name = "rna.umap",
  reduction.key  = "rnaUMAP_",
  verbose        = FALSE
)

# Overview UMAPs
p_cd4_clust <- DimPlot(cd4_merged, reduction = "rna.umap",
                       label = TRUE, label.size = 7, repel = TRUE, pt.size = 0.5) +
  ggtitle("CD4 RNA UMAP: clusters") + NoLegend()

p_cd4_group <- DimPlot(cd4_merged, reduction = "rna.umap",
                       group.by = "group", pt.size = 0.5) +
  ggtitle("CD4 RNA UMAP: MS group")

p_cd4_patient <- DimPlot(cd4_merged, reduction = "rna.umap",
                         group.by = "patient_label", pt.size = 0.5) +
  ggtitle("CD4 RNA UMAP: patient")

ggsave(file.path(plots_dir, "rna_umap_overview.pdf"),
       (p_cd4_clust | p_cd4_group | p_cd4_patient),
       width = 20, height = 6)
ggsave(file.path(plots_dir, "rna_umap_overview.png"),
       (p_cd4_clust | p_cd4_group | p_cd4_patient),
       width = 20, height = 6, dpi = 150)

cat("\nCluster x Group table:\n")
print(table(cd4_merged$seurat_clusters, cd4_merged$group))

cat("\nCluster x Patient table:\n")
print(table(cd4_merged$seurat_clusters, cd4_merged$patient_label))

# ---- Cluster markers ----
# PrepSCTFindMarkers is required after IntegrateLayers
cat("\nPreparing SCT for marker finding...\n")
cd4_merged <- PrepSCTFindMarkers(cd4_merged, assay = "SCT", verbose = TRUE)

saveRDS(cd4_merged, file.path(objects_dir, "seu_step3_CD4_merged.rds"))

cat("Finding RNA markers per cluster...\n")
rna_markers <- FindAllMarkers(
  cd4_merged,
  assay           = "SCT",
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25,
  verbose         = FALSE
)
fwrite(rna_markers, file.path(objects_dir, "CD4_cluster_markers_RNA.csv"))

top5_rna <- rna_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5) %>%
  ungroup()
fwrite(top5_rna, file.path(objects_dir, "CD4_top5_markers.csv"))

cat("\nTop 5 RNA markers per cluster:\n")
print(top5_rna[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])
