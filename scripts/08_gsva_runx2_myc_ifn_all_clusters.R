# GSVA of RUNX2-activated, RUNX2-repressed, MYC-target and IFN-response gene sets across all CD4+ T cell clusters (MS donors)
#
# Pseudobulk profile per cluster = mean SCT (log-normalised) expression across all cells in the cluster
# (MS donors pooled). GSVA (Gaussian kernel) scores the four gene sets on the genes x clusters matrix,
# then gene-set scores are correlated across clusters.
#
# RUNX2-activated / RUNX2-repressed: concordant genes from bulk RUNX2 overexpression (OE) and knockdown (KD)
#   (OE_up_KD_down = activated, OE_down_KD_up = repressed).
# MYC targets / IFN response: MSigDB Hallmark MYC_TARGETS_V1 and INTERFERON_ALPHA + GAMMA_RESPONSE
#   (curated fallback lists if msigdbr is not installed).
#
# Input:  objects/seu_step3_CD4_merged.rds, Concordant_all_padj05.csv (path via RUNX2_SIGNATURE_CSV)
# Output: objects/GSVA_RUNX2_MYC_IFN_by_cluster.csv, objects/GSVA_cross_geneset_correlation.csv,
#         plots/heatmap_GSVA_RUNX2_MYC_IFN_ALLclusters.pdf, plots/heatmap_GSVA_cross_geneset_correlation.pdf

library(Seurat)
library(dplyr)
library(tibble)
library(pheatmap)

if (!requireNamespace("GSVA", quietly = TRUE)) stop("GSVA package is required")

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(objects_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)
sig_csv     <- Sys.getenv("RUNX2_SIGNATURE_CSV",
                          unset = file.path(BASE_DIR, "Concordant_all_padj05.csv"))

cat("Loading Seurat object...\n")
cd4_merged <- readRDS(file.path(objects_dir, "seu_step3_CD4_merged.rds"))

# MS-only
cd4_ms <- subset(cd4_merged, group %in% c("RR-MS", "PP-MS", "SP-MS"))
rm(cd4_merged); gc()
DefaultAssay(cd4_ms) <- "SCT"
sct_genes <- rownames(cd4_ms[["SCT"]])

# ============================================================
# Gene sets
# ============================================================
sig_df    <- read.csv(sig_csv, stringsAsFactors = FALSE)
activated <- sig_df %>% filter(concordance == "OE_up_KD_down") %>% pull(gene)
repressed <- sig_df %>% filter(concordance == "OE_down_KD_up") %>% pull(gene)
act_use   <- intersect(activated, sct_genes)
rep_use   <- intersect(repressed, sct_genes)
cat("RUNX2-activated genes in SCT assay:", length(act_use),
    "| RUNX2-repressed:", length(rep_use), "\n")

get_hallmark_sets <- function() {
  tryCatch({
    if (!requireNamespace("msigdbr", quietly = TRUE)) stop("msigdbr not installed")
    cat("Fetching MSigDB Hallmark gene sets via msigdbr...\n")
    h <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
    myc <- h %>% filter(gs_name == "HALLMARK_MYC_TARGETS_V1") %>% pull(gene_symbol) %>% unique()
    ifn <- h %>% filter(gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE",
                                        "HALLMARK_INTERFERON_GAMMA_RESPONSE")) %>%
                 pull(gene_symbol) %>% unique()
    cat("msigdbr: MYC_TARGETS_V1 =", length(myc), "genes | IFN_ALPHA+GAMMA =", length(ifn), "genes\n")
    list(myc = myc, ifn = ifn, source = "msigdbr Hallmark")
  }, error = function(e) {
    cat("msigdbr unavailable (", conditionMessage(e), ") — using curated fallback gene lists\n")
    myc_curated <- c(
      "MYC", "NPM1", "NCL", "CDK4", "ODC1", "EIF4E", "LDHA", "CAD", "SRM",
      "PCNA", "RPL3", "RPL11", "RPS3", "NOP56", "NOLC1", "FBL", "DDX21",
      "MCM2", "MCM4", "MCM7", "PA2G4", "TFRC", "HSPD1", "HSPE1", "SLC25A3",
      "C1QBP", "ILF2", "SNRPD1", "PABPC1", "EIF2S1", "NME1", "PPRC1",
      "SRSF1", "SRSF3", "HNRNPA1", "HNRNPD", "PTGES3", "EIF4A1", "SSB",
      "RRM1", "TYMS", "CCT2", "CCT3", "CCT7"
    )
    ifn_curated <- c(
      "STAT1", "STAT2", "IRF1", "IRF7", "IRF9", "ISG15", "IFI6", "IFI27",
      "IFI44", "IFI44L", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM2",
      "IFITM3", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "RSAD2",
      "USP18", "XAF1", "GBP1", "GBP2", "GBP4", "CXCL10", "IRF2", "TAP1",
      "PSMB9", "PSMB8", "B2M", "HLA-A", "HLA-B", "HLA-C", "SOCS1", "SOCS3"
    )
    list(myc = myc_curated, ifn = ifn_curated, source = "curated fallback (MSigDB unavailable)")
  })
}

gene_sets <- get_hallmark_sets()
cat("Gene set source:", gene_sets$source, "\n")

myc_use <- intersect(gene_sets$myc, sct_genes)
ifn_use <- intersect(gene_sets$ifn, sct_genes)
cat("MYC genes in SCT assay:", length(myc_use), "| IFN genes in SCT assay:", length(ifn_use), "\n")

if (length(myc_use) < 5 || length(ifn_use) < 5)
  stop("Too few MYC/IFN genes found in SCT assay")

# ============================================================
# Pseudobulk: mean SCT expression per cluster (genes x clusters)
# ============================================================
cluster_levels <- levels(cd4_ms$seurat_clusters)

expr_mat <- GetAssayData(cd4_ms, assay = "SCT", layer = "data")
cluster_vec <- as.character(cd4_ms$seurat_clusters)

pseudobulk <- sapply(cluster_levels, function(cl) {
  Matrix::rowMeans(expr_mat[, cluster_vec == cl, drop = FALSE])
})
colnames(pseudobulk) <- paste0("Cluster_", cluster_levels)
cat("Pseudobulk matrix:", nrow(pseudobulk), "genes x", ncol(pseudobulk), "clusters\n")

gsea_sets <- list(
  RUNX2_activated = act_use,
  RUNX2_repressed = rep_use,
  MYC_targets     = myc_use,
  IFN_response    = ifn_use
)

# ============================================================
# GSVA
# ============================================================
cat("Running GSVA::gsva() on pseudobulk matrix...\n")
gsva_par    <- GSVA::gsvaParam(as.matrix(pseudobulk), gsea_sets, kcdf = "Gaussian")
gsva_scores <- GSVA::gsva(gsva_par)
cat("GSVA complete.\n")
print(round(gsva_scores, 3))

out_csv8 <- file.path(objects_dir, "GSVA_RUNX2_MYC_IFN_by_cluster.csv")
write.csv(as.data.frame(gsva_scores) %>% rownames_to_column("gene_set"),
          out_csv8, row.names = FALSE)
cat("Saved:", out_csv8, "\n")

# ---- Heatmap: all clusters ----
out_pdf8_all <- file.path(plots_dir, "heatmap_GSVA_RUNX2_MYC_IFN_ALLclusters.pdf")
pheatmap::pheatmap(
  gsva_scores,
  scale             = "row",
  cluster_rows      = TRUE,
  cluster_cols      = TRUE,
  color             = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  main              = paste0("GSVA: RUNX2-activated / RUNX2-repressed / MYC / IFN\n",
                             "All clusters\n",
                             "(GSVA on pseudobulk | row z-score)"),
  fontsize          = 9,
  filename          = out_pdf8_all,
  width             = 8,
  height            = 4
)
cat("Saved:", out_pdf8_all, "\n")

# ---- Cross gene-set correlation across clusters ----
cross_cor <- cor(t(gsva_scores), method = "pearson")
cat("\nCross gene-set correlation across clusters:\n")
print(round(cross_cor, 3))

out_csv8b <- file.path(objects_dir, "GSVA_cross_geneset_correlation.csv")
write.csv(as.data.frame(cross_cor) %>% rownames_to_column("gene_set"),
          out_csv8b, row.names = FALSE)
cat("Saved:", out_csv8b, "\n")

out_pdf8b <- file.path(plots_dir, "heatmap_GSVA_cross_geneset_correlation.pdf")
pheatmap::pheatmap(
  cross_cor,
  cluster_rows = TRUE, cluster_cols = TRUE,
  color        = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks       = seq(-1, 1, length.out = 101),
  display_numbers = TRUE,
  main         = "Correlation between gene-set scores across clusters",
  fontsize     = 9,
  filename     = out_pdf8b,
  width        = 5.5,
  height       = 5
)
cat("Saved:", out_pdf8b, "\n")
