# MS-only subset and UMAP of Teff vs Treg
#
# Subsets the integrated CD4+ T cell object to MS donors (RR-MS, PP-MS, SP-MS) and plots the RNA UMAP
# coloured by FOXP3 status (cluster 5 = FOXP3+ Treg, all other clusters = Teff), alongside RUNX2 and RORA expression.
#
# Input:  objects/seu_step3_CD4_merged.rds
# Output: plots/umap_FOXP3status_RUNX2_RORA_MSonly.{pdf,png}, plots/umap_Teff_Treg_AllMS.pdf

library(Seurat)
library(SeuratObject)
library(ggplot2)
library(patchwork)
library(dplyr)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

cd4_merged <- readRDS(file.path(objects_dir, "seu_step3_CD4_merged.rds"))
cat("Loaded:", ncol(cd4_merged), "cells,",
    length(levels(cd4_merged$seurat_clusters)), "clusters\n")

# ---- FOXP3 status (cluster 5 = Treg) ----
cd4_merged$foxp3_status <- ifelse(
  cd4_merged$seurat_clusters == "5",
  "FOXP3+ (Treg)",
  "FOXP3- (CD4 effector)"
)
cat("\nFOXP3 status breakdown:\n")
print(table(cd4_merged$foxp3_status))

# ---- Subset to MS patients only ----
cd4_ms <- subset(cd4_merged, group %in% c("RR-MS", "PP-MS", "SP-MS"))
cd4_ms$group <- factor(cd4_ms$group, levels = c("RR-MS", "PP-MS", "SP-MS"))
cd4_ms$foxp3_status <- ifelse(
  cd4_ms$seurat_clusters == "5",
  "FOXP3+ (Treg)",
  "FOXP3- (CD4 effector)"
)
DefaultAssay(cd4_ms) <- "SCT"
Idents(cd4_ms) <- "seurat_clusters"

cat("\nMS-only subset:", ncol(cd4_ms), "cells\n")
cat("Clusters present:\n")
print(table(cd4_ms$seurat_clusters))

# ============================================================
# UMAP triptych: FOXP3 status | RUNX2 | RORA (MS only)
# ============================================================
for (g in c("RUNX2", "RORA")) {
  if (g %in% rownames(cd4_ms[["SCT"]])) {
    cat(g, ": FOUND in SCT assay\n")
  } else {
    cat("WARNING:", g, "NOT found in SCT assay — panel will be blank\n")
  }
}

# Panel 1: FOXP3- Teff vs FOXP3+ Treg
p_foxp3 <- DimPlot(
  cd4_ms,
  reduction  = "rna.umap",
  group.by   = "foxp3_status",
  pt.size    = 0.5,
  cols       = c(
    "FOXP3- (CD4 effector)" = "#F08080",
    "FOXP3+ (Treg)"         = "#40B0A6"
  )
) +
  ggtitle("Clusters (MS only)") +
  theme(
    axis.title       = element_blank(),
    plot.title       = element_text(size = 12, face = "bold"),
    legend.text      = element_text(size = 9),
    legend.key.size  = unit(0.4, "cm")
  )

# Panel 2: RUNX2 expression
if ("RUNX2" %in% rownames(cd4_ms[["SCT"]])) {
  p_runx2 <- FeaturePlot(
    cd4_ms,
    features   = "RUNX2",
    reduction  = "rna.umap",
    min.cutoff = "q5",
    max.cutoff = "q95",
    pt.size    = 0.5,
    cols       = c("lightgrey", "darkred")
  ) +
    ggtitle("RUNX2 expression (MS only)") +
    theme(
      axis.title = element_blank(),
      plot.title = element_text(size = 12, face = "italic")
    )
} else {
  p_runx2 <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "RUNX2\nnot detected",
             size = 5, colour = "grey50") +
    theme_void() +
    ggtitle("RUNX2 expression (MS only)")
}

# Panel 3: RORA expression
if ("RORA" %in% rownames(cd4_ms[["SCT"]])) {
  p_rora <- FeaturePlot(
    cd4_ms,
    features   = "RORA",
    reduction  = "rna.umap",
    min.cutoff = "q5",
    max.cutoff = "q95",
    pt.size    = 0.5,
    cols       = c("lightgrey", "darkblue")
  ) +
    ggtitle("RORA expression (MS only)") +
    theme(
      axis.title = element_blank(),
      plot.title = element_text(size = 12, face = "italic")
    )
} else {
  p_rora <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "RORA\nnot detected",
             size = 5, colour = "grey50") +
    theme_void() +
    ggtitle("RORA expression (MS only)")
}

p_triptych <- p_foxp3 | p_runx2 | p_rora

ggsave(file.path(plots_dir, "umap_FOXP3status_RUNX2_RORA_MSonly.pdf"),
       p_triptych, width = 18, height = 6)
ggsave(file.path(plots_dir, "umap_FOXP3status_RUNX2_RORA_MSonly.png"),
       p_triptych, width = 18, height = 6, dpi = 150)

# ============================================================
# UMAP: Teff vs Treg clusters, all MS combined
# ============================================================
# Relabel foxp3_status for this plot (Teff / Treg display labels)
cd4_ms$foxp3_status <- factor(
  ifelse(as.character(cd4_ms$seurat_clusters) == "5",
         "FOXP3+ (Treg)", "FOXP3- (Teff)"),
  levels = c("FOXP3- (Teff)", "FOXP3+ (Treg)")
)

p_t5_umap <- DimPlot(
  cd4_ms,
  reduction  = "rna.umap",
  group.by   = "foxp3_status",
  pt.size    = 0.8,
  cols       = c(
    "FOXP3- (Teff)" = "#E07B54",
    "FOXP3+ (Treg)" = "#40B0A6"
  )
) +
  labs(
    title    = "CD4 T cell clusters — All MS",
    subtitle = "RR-MS + PP-MS + SP-MS | Coloured by FOXP3 status (cluster 5 = Treg)",
    colour   = NULL
  ) +
  theme(
    axis.title       = element_blank(),
    axis.text        = element_blank(),
    axis.ticks       = element_blank(),
    axis.line        = element_blank(),
    plot.title       = element_text(size = 13, face = "bold"),
    plot.subtitle    = element_text(size = 9, colour = "grey40"),
    legend.text      = element_text(size = 10),
    legend.key.size  = unit(0.5, "cm")
  )

out_pdf_t5 <- file.path(plots_dir, "umap_Teff_Treg_AllMS.pdf")
ggsave(out_pdf_t5, p_t5_umap, width = 6, height = 5)
cat("Saved:", out_pdf_t5, "\n")
