# ADT-based clustering to identify CD4+ T cells (CITE-seq)
#
# Protein (ADT) expression is used to confirm CD4 T cell identity and remove contaminating
# non-CD4 cells that passed sorting (CD8, B cells, monocytes, NK). ADT is normalised (CLR),
# clustered, and clusters with high CD4 and low CD8/CD14/CD19/CD56 are kept for RNA analysis.
#
# Input:  objects/seu_step1_individual.rds
# Output: objects/seu_step2_ADT_clustered.rds, objects/seu_step2_CD4_subset.rds,
#         plots/adt_elbowplot.*, plots/adt_dotplot_lineage.*, plots/adt_umap_overview.*

library(Seurat)
library(SeuratObject)
library(ggplot2)
library(patchwork)
library(cowplot)
library(dplyr)
library(data.table)
library(RColorBrewer)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(objects_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)

# ---- Load and merge ----
cat("Loading Step 1 objects...\n")
seu_list <- readRDS(file.path(objects_dir, "seu_step1_individual.rds"))
cat("Loaded:", length(seu_list), "samples\n")

# Resolve ADT panel inconsistency:
# GSM8717331-33 have 140 features; GSM8717334-45 have 79 features
# Subset all to common features and remove isotype controls
cat("\nResolving ADT panel inconsistency...\n")
adt_feature_lists <- lapply(seu_list, function(x) rownames(x[["ADT"]]))
common_adt        <- Reduce(intersect, adt_feature_lists)
isotype_features  <- grep("^Isotype", common_adt, value = TRUE)
common_adt_clean  <- setdiff(common_adt, isotype_features)

cat("Common ADT features:", length(common_adt_clean),
    "(removed", length(isotype_features), "isotype controls)\n")

seu_list <- lapply(seu_list, function(seu) {
  adt_counts <- GetAssayData(seu, assay = "ADT", layer = "counts")
  seu[["ADT"]] <- CreateAssayObject(
    counts = adt_counts[common_adt_clean, , drop = FALSE]
  )
  seu
})

# Merge all samples into one object
cat("\nMerging all samples...\n")
merged <- merge(
  seu_list[[1]],
  y            = seu_list[-1],
  add.cell.ids = names(seu_list),
  project      = "CSF_CD4_MS"
)
cat("Merged:", ncol(merged), "cells\n")

cat("\nCells per group:\n")
print(table(merged$group))
cat("\nCells per patient:\n")
print(table(merged$patient_label))

# ---- ADT normalisation ----
cat("\nNormalising ADT (CLR, margin=2)...\n")
merged <- NormalizeData(
  merged,
  assay                = "ADT",
  normalization.method = "CLR",
  margin               = 2      # margin=2 normalises across cells (correct for ADT)
)
merged <- ScaleData(merged, assay = "ADT", verbose = FALSE)

# ---- ADT PCA, clustering, UMAP ----
cat("Running PCA on ADT...\n")
merged <- RunPCA(
  merged,
  assay          = "ADT",
  features       = common_adt_clean,
  reduction.name = "apca",
  verbose        = FALSE
)

# Elbow plot used to choose n_adt_dims
p_elbow_adt <- ElbowPlot(merged, reduction = "apca", ndims = 30)
ggsave(file.path(plots_dir, "adt_elbowplot.pdf"),
       p_elbow_adt, width = 7, height = 4)
ggsave(file.path(plots_dir, "adt_elbowplot.png"),
       p_elbow_adt, width = 7, height = 4, dpi = 150)

n_adt_dims <- 12

cat("Finding neighbours on ADT (dims 1:", n_adt_dims, ")...\n")
merged <- FindNeighbors(
  merged,
  reduction = "apca",
  dims      = 1:n_adt_dims,
  verbose   = FALSE
)

# FindNeighbors with a custom reduction names the graph after the active assay,
# so "ADT_snn" is used explicitly in FindClusters
cat("Available graphs:", paste(names(merged@graphs), collapse = ", "), "\n")

cat("Finding clusters (ADT_snn graph, resolution=0.4)...\n")
merged <- FindClusters(
  merged,
  graph.name = "ADT_snn",
  resolution = 0.4,
  verbose    = FALSE
)

cat("ADT clusters found:", length(levels(merged$seurat_clusters)), "\n")
print(table(merged$seurat_clusters))

cat("Running UMAP on ADT...\n")
merged <- RunUMAP(
  merged,
  reduction      = "apca",
  dims           = 1:n_adt_dims,
  reduction.name = "adt.umap",
  reduction.key  = "adtUMAP_",
  verbose        = FALSE
)

# ---- Lineage marker dot plot ----
# CD4 T cell clusters: HIGH CD4, LOW CD8 / CD14 / CD19 / CD56
lineage_adt <- intersect(
  c(
    "Hu.CD4-RPA.T4",   # CD4 T cells
    "Hu.CD8",           # CD8 T cells
    "Hu.CD3-UCHT1",     # Pan T cell
    "Hu.CD19",          # B cells
    "Hu.CD14-M5E2",     # Monocytes
    "Hu.CD56",          # NK cells
    "Hu.CD45RA",        # Naive marker
    "Hu.CD45RO",        # Memory marker
    "Hu.CD62L",         # Naive / TCM
    "Hu.CD127",         # IL-7Ra
    "Hu.CD25",          # Treg / activated
    "Hu.CD161",
    "Hu.CD192",         # CCR2
    "Hu.CD196",         # CCR6
    "Hu.CD49d",         # ITGA4
    "Hu.CX3CR1"         # Th1 / effector
  ),
  rownames(merged[["ADT"]])
)

p_dot_lineage <- DotPlot(
  merged,
  assay    = "ADT",
  features = lineage_adt,
  dot.scale = 7
) +
  RotatedAxis() +
  scale_color_gradient2(low = "blue", mid = "white", high = "red") +
  ggtitle("ADT lineage markers per cluster\nIdentify CD4+ clusters (high CD4, low CD8/CD14/CD19/CD56)") +
  theme(axis.text.x = element_text(size = 9))

ggsave(file.path(plots_dir, "adt_dotplot_lineage.pdf"),
       p_dot_lineage, width = 14, height = 7)
ggsave(file.path(plots_dir, "adt_dotplot_lineage.png"),
       p_dot_lineage, width = 14, height = 7, dpi = 150)

# UMAP overview plots
p_umap_clust <- DimPlot(merged, reduction = "adt.umap",
                        label = TRUE, repel = TRUE, pt.size = 0.5) +
  ggtitle("ADT UMAP: clusters") + NoLegend()

p_umap_group <- DimPlot(merged, reduction = "adt.umap",
                        group.by = "group", pt.size = 0.5) +
  ggtitle("ADT UMAP: MS group")

p_umap_patient <- DimPlot(merged, reduction = "adt.umap",
                          group.by = "patient_label", pt.size = 0.5) +
  ggtitle("ADT UMAP: patient")

ggsave(file.path(plots_dir, "adt_umap_overview.pdf"),
       (p_umap_clust | p_umap_group | p_umap_patient),
       width = 20, height = 6)
ggsave(file.path(plots_dir, "adt_umap_overview.png"),
       (p_umap_clust | p_umap_group | p_umap_patient),
       width = 20, height = 6, dpi = 150)

cat("\nCluster x Group table:\n")
print(table(merged$seurat_clusters, merged$group))

saveRDS(merged, file.path(objects_dir, "seu_step2_ADT_clustered.rds"))

# ---- Subset CD4 T cells ----
# ADT clusters with high CD4 and low CD8/CD14/CD19/CD56 (see adt_dotplot_lineage)
cd4_clusters <- c("0", "1", "3", "4", "6")

cat("Subsetting to CD4 clusters:", paste(cd4_clusters, collapse = ", "), "\n")
Idents(merged) <- "seurat_clusters"
cd4_seu <- subset(merged, idents = cd4_clusters)
cat("CD4 subset:", ncol(cd4_seu), "cells retained\n")

cat("\nCD4 subset - cells per patient and group:\n")
print(table(cd4_seu$patient_label, cd4_seu$group))

saveRDS(cd4_seu, file.path(objects_dir, "seu_step2_CD4_subset.rds"))
