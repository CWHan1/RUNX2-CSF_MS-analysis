# Pseudobulk DESeq2: Treg vs Teff, all MS donors, with volcano plot
#
# Treg = FOXP3+ cluster 5, Teff = all other clusters. Raw RNA counts are SUMMED per donor within each
# compartment to form pseudosamples (e.g. GSM8717333__Teff); DESeq2 treats pseudosamples as the unit of observation.
# Contrast: Treg vs Teff (positive log2FC = higher in Treg).
#
# Input:  objects/seu_step3_CD4_merged.rds
# Output: objects/DE_Treg_vs_Teff_AllMS.csv, objects/DE_Treg_vs_Teff_AllMS_significant.csv,
#         plots/volcano_Teff_vs_Treg_AllMS.pdf

library(Seurat)
library(SeuratObject)
library(dplyr)
library(Matrix)
library(ggplot2)

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("DESeq2")
}
library(DESeq2)

if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(objects_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)

cd4_merged <- readRDS(file.path(objects_dir, "seu_step3_CD4_merged.rds"))
cd4_ms <- subset(cd4_merged, group %in% c("RR-MS", "PP-MS", "SP-MS"))

# Treg = cluster 5
cd4_ms$compartment_de <- factor(
  ifelse(as.character(cd4_ms$seurat_clusters) == "5", "Treg", "Teff"),
  levels = c("Teff", "Treg")
)
DefaultAssay(cd4_ms) <- "RNA"

cat("Cells:", ncol(cd4_ms), "\n")
cat("Compartment breakdown:\n")
print(table(cd4_ms$compartment_de))

# ---- Aggregate raw counts per donor x compartment ----
raw_t4  <- GetAssayData(cd4_ms, assay = "RNA", layer = "counts")
meta_t4 <- cd4_ms@meta.data[, c("GSM_prefix", "compartment_de")]
meta_t4$pseudo_id <- paste(meta_t4$GSM_prefix, meta_t4$compartment_de, sep = "__")

unique_ids_t4 <- unique(meta_t4$pseudo_id)
cat("Pseudo-samples:", length(unique_ids_t4), "\n")
print(sort(unique_ids_t4))

pb_t4 <- sapply(unique_ids_t4, function(pid) {
  cells <- rownames(meta_t4)[meta_t4$pseudo_id == pid]
  if (length(cells) == 1) as.numeric(raw_t4[, cells])
  else Matrix::rowSums(raw_t4[, cells])
})
rownames(pb_t4) <- rownames(raw_t4)

col_t4 <- data.frame(
  pseudo_id      = unique_ids_t4,
  GSM_prefix     = sub("__.*", "", unique_ids_t4),
  compartment_de = factor(sub(".*__", "", unique_ids_t4),
                            levels = c("Teff", "Treg")),
  row.names      = unique_ids_t4,
  stringsAsFactors = FALSE
)

grp_t4 <- table(col_t4$compartment_de)
cat("Pseudo-samples per group:\n")
print(grp_t4)
if (any(grp_t4 < 2))
  stop(paste("Insufficient pseudo-samples:",
             paste(names(grp_t4), grp_t4, sep = "=", collapse = ", ")))

pb_t4 <- pb_t4[rowSums(pb_t4) > 0, ]

# ---- DESeq2 ----
dds_t4 <- DESeqDataSetFromMatrix(
  countData = round(pb_t4),
  colData   = col_t4,
  design    = ~ compartment_de
)
dds_t4 <- dds_t4[rowSums(counts(dds_t4)) >= 10, ]
cat("Genes after count filter (>=10):", nrow(dds_t4), "\n")

cat("Running DESeq2 ...\n")
dds_t4 <- DESeq(dds_t4, quiet = FALSE)

res_allms <- results(dds_t4,
                      contrast = c("compartment_de", "Treg", "Teff"),
                      alpha    = 0.05)

res_allms_df <- as.data.frame(res_allms) %>%
  tibble::rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(
    direction = case_when(
      padj < 0.05 & log2FoldChange > 0 ~ "Higher in Treg",
      padj < 0.05 & log2FoldChange < 0 ~ "Higher in Teff",
      TRUE                              ~ "NS"
    )
  )

cat("\nDE summary — Treg vs Teff (All MS):\n")
print(table(res_allms_df$direction))

runx2_t4 <- res_allms_df %>% filter(gene == "RUNX2")
if (nrow(runx2_t4) > 0)
  cat("RUNX2:", sprintf("log2FC=%.3f  padj=%.4f  direction=%s\n",
                         runx2_t4$log2FoldChange,
                         ifelse(is.na(runx2_t4$padj), NA, runx2_t4$padj),
                         runx2_t4$direction))

out_allms_full <- file.path(objects_dir, "DE_Treg_vs_Teff_AllMS.csv")
out_allms_sig  <- file.path(objects_dir, "DE_Treg_vs_Teff_AllMS_significant.csv")
write.csv(res_allms_df, out_allms_full, row.names = FALSE)
write.csv(res_allms_df %>% filter(!is.na(padj), padj < 0.05),
          out_allms_sig, row.names = FALSE)
cat("Saved:", out_allms_full, "\n")
cat("Saved:", out_allms_sig, "\n")
cat("Significant genes:", sum(!is.na(res_allms_df$padj) & res_allms_df$padj < 0.05), "\n")

# ============================================================
# Volcano plot: Teff vs Treg DE, all MS combined
# ============================================================
# Genes to highlight on the volcano
label_treg_genes <- c(
  "IL2RA",
  "FOXP3",
  "TIGIT",
  "CTLA4",
  "IL10RA",
  "IL2RB",
  "ID3"
)

label_teff_genes <- c(
  "BHLHE40",
  "NKG7",
  "CCR2",
  "IFNGR1",
  "RUNX2",
  "ID2",
  "TBX21",
  "ZEB2",
  "IFNG"
)

label_genes_t4 <- c(label_treg_genes, label_teff_genes)

fc_thresh_t4   <- 0.5
padj_thresh_t4 <- 0.05

volc_t4 <- res_allms_df %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(
    neg_log10_padj = -log10(padj),
    category = case_when(
      gene %in% label_genes_t4 & padj < padj_thresh_t4 & log2FoldChange >  fc_thresh_t4 ~ "Higher in Treg",
      gene %in% label_genes_t4 & padj < padj_thresh_t4 & log2FoldChange < -fc_thresh_t4 ~ "Higher in Teff",
      TRUE                                                                                 ~ "NS"
    ),
    label = ifelse(gene %in% label_genes_t4 & category != "NS",
                   gene, NA_character_)
  )

cat("Volcano categories:\n")
print(table(volc_t4$category))
cat("Labelled genes found:",
    paste(sort(na.omit(volc_t4$label)), collapse = ", "), "\n")

volc_cols_t4 <- c(
  "Higher in Treg" = "#8B1A1A",
  "Higher in Teff" = "#1A3A6B",
  "NS"             = "grey75"
)
volc_alpha_t4 <- c("Higher in Treg" = 0.85, "Higher in Teff" = 0.85, "NS" = 0.25)
volc_size_t4  <- c("Higher in Treg" = 2.0,  "Higher in Teff" = 2.0,  "NS" = 0.8)

volc_t4$category <- factor(volc_t4$category,
                             levels = c("NS", "Higher in Teff", "Higher in Treg"))
y_ceil_t4 <- 20
volc_t4$neg_log10_padj_plot <- pmin(volc_t4$neg_log10_padj, y_ceil_t4)

p_t4_volc <- ggplot(volc_t4,
                     aes(x = log2FoldChange,
                         y = neg_log10_padj_plot,
                         colour = category,
                         alpha  = category,
                         size   = category)) +
  geom_point() +
  geom_hline(yintercept = -log10(padj_thresh_t4),
             linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = c(-fc_thresh_t4, fc_thresh_t4),
             linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  ggrepel::geom_text_repel(
    aes(label = label),
    na.rm          = TRUE,
    size           = 3.2,
    fontface       = "italic",
    colour         = "grey10",
    box.padding    = 0.4,
    point.padding  = 0.3,
    max.overlaps   = 30,
    segment.colour = "grey60",
    segment.size   = 0.3
  ) +
  scale_colour_manual(values = volc_cols_t4, name = NULL) +
  scale_alpha_manual(values  = volc_alpha_t4, name = NULL) +
  scale_size_manual(values   = volc_size_t4,  name = NULL) +
  scale_x_continuous(limits = c(-4, 4), oob = scales::squish) +
  scale_y_continuous(limits = c(0, y_ceil_t4), oob = scales::squish) +
  labs(
    title    = "Teff vs Treg \u2014 Differential Expression (All MS)",
    subtitle = paste0("RR-MS + PP-MS + SP-MS | Pseudobulk DESeq2 | Positive log\u2082FC = higher in Treg\n",
                      "Dashed lines: |log\u2082FC| = ", fc_thresh_t4,
                      ", padj = ", padj_thresh_t4,
                      " | Labelled: selected genes of interest"),
    x        = expression(log[2] ~ "Fold Change (Treg vs Teff)"),
    y        = expression(-log[10] ~ "(adjusted p-value)")
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position  = "top",
    legend.text      = element_text(size = 9),
    plot.title       = element_text(size = 12, face = "bold"),
    plot.subtitle    = element_text(size = 8.5, colour = "grey40",
                                     lineheight = 1.4),
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
    plot.margin      = margin(10, 10, 10, 10)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))

out_pdf_t4v <- file.path(plots_dir, "volcano_Teff_vs_Treg_AllMS.pdf")
ggsave(out_pdf_t4v, p_t4_volc, width = 8, height = 7)
cat("Saved:", out_pdf_t4v, "\n")
