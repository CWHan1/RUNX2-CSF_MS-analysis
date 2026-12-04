# Per-donor correlation of TF vs RUNX2 expression (TCPM) in MS CD4+ T cells
#
# For each TF (BATF, JUNB, TCF7) and each MS donor:
#   - keep cells that are TF+ AND RUNX2+ (raw count > 0 for both)
#   - TCPM = raw count / total UMI x 1,000,000 per cell
#   - scatter of TF log1p(TCPM) vs RUNX2 log1p(TCPM), one point per cell, all donors in one multi-panel PDF
#   - Pearson r, R^2 and p-value (donors with <10 qualifying cells are skipped)
#
# Input:  objects/seu_step3_CD4_merged.rds
# Output: plots/persample_corr_RUNX2_{TF}_MSonly_RUNXpos.pdf, objects/persample_corr_summary_RUNXpos.csv

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading data...\n")
cd4_merged <- readRDS(file.path(objects_dir, "seu_step3_CD4_merged.rds"))
cd4_ms     <- subset(cd4_merged, group %in% c("RR-MS", "PP-MS", "SP-MS"))
DefaultAssay(cd4_ms) <- "RNA"

# Donor metadata
cell_meta <- cd4_ms@meta.data[, c("GSM_prefix", "group")]
donors    <- sort(unique(cell_meta$GSM_prefix))
cat("Donors (n =", length(donors), "):", paste(donors, collapse = ", "), "\n")

# TFs to analyse
tf_genes <- c("BATF", "JUNB", "TCF7")

# Extract raw counts for needed genes only (memory efficient)
raw          <- GetAssayData(cd4_ms, assay = "RNA", layer = "counts")
lib_size     <- Matrix::colSums(raw)
genes_needed <- intersect(c("RUNX2", tf_genes), rownames(raw))
tf_genes     <- intersect(tf_genes, rownames(raw))

missing_genes <- setdiff(c("RUNX2", tf_genes), rownames(raw))
if (length(missing_genes) > 0)
  cat("Genes not found in RNA assay:", paste(missing_genes, collapse = ", "), "\n")
if (!"RUNX2" %in% rownames(raw))
  stop("RUNX2 not found in RNA assay")

# Small dense submatrix: only genes needed
raw_sub  <- as.matrix(raw[genes_needed, ])
# TCPM: scale each cell by its total library size
tcpm_sub <- sweep(raw_sub, 2, lib_size / 1e6, FUN = "/")

cat("TCPM matrix computed:", nrow(tcpm_sub), "genes x", ncol(tcpm_sub), "cells\n")
rm(raw, raw_sub); gc()

# ============================================================
# Per-TF loop - TF+ AND RUNX2+ cells only
# ============================================================
summary_rows <- list()

for (tf in tf_genes) {
  cat("\n--- TF:", tf, "---\n")
  donor_plots <- list()

  for (donor in donors) {
    cells_d <- rownames(cell_meta)[cell_meta$GSM_prefix == donor]
    grp     <- unique(cell_meta[cells_d, "group"])

    tf_tcpm    <- tcpm_sub[tf,     cells_d]
    runx2_tcpm <- tcpm_sub["RUNX2", cells_d]

    # Keep only TF+ AND RUNX2+ cells (both > 0)
    keep     <- (tf_tcpm > 0) & (runx2_tcpm > 0)
    n_total  <- length(tf_tcpm)
    n_keep   <- sum(keep)
    cat(sprintf("  %s (%s) — total: %d | TF+ RUNX2+: %d\n", donor, grp, n_total, n_keep))

    # Short label for plot title
    donor_short <- sub("_LIB.*", "", donor)

    if (n_keep < 10) {
      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        donor = donor_short, group = grp, tf = tf,
        n_cells_total = n_total, n_tf_runx2_pos = n_keep,
        pearson_r = NA, r_squared = NA, p_value = NA
      )
      donor_plots[[donor]] <- ggplot() +
        annotate("text", x = 0.5, y = 0.5, size = 3.5, colour = "grey50",
                 label = paste0(donor_short, "\n(", grp, ")\nn = ", n_keep,
                                " TF+ RUNX2+ cells\n(< 10, skipped)")) +
        theme_void() +
        theme(plot.margin = margin(5, 5, 5, 5))
      next
    }

    df_d <- data.frame(
      TF_tcpm    = tf_tcpm[keep],
      RUNX2_tcpm = runx2_tcpm[keep]
    ) %>%
      mutate(
        TF_log    = log1p(TF_tcpm),
        RUNX2_log = log1p(RUNX2_tcpm)
      )

    ct <- cor.test(df_d$TF_log, df_d$RUNX2_log, method = "pearson")
    r  <- as.numeric(ct$estimate)
    r2 <- r^2
    pv <- ct$p.value

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      donor = donor_short, group = grp, tf = tf,
      n_cells_total = n_total, n_tf_runx2_pos = n_keep,
      pearson_r = round(r, 4), r_squared = round(r2, 4), p_value = pv
    )

    cat(sprintf("    r = %.3f  R² = %.3f  p = %.2e\n", r, r2, pv))

    p_lbl <- ifelse(pv < 0.001, "p < 0.001",
             ifelse(pv < 0.01,  sprintf("p = %.4f", pv),
                                sprintf("p = %.3f",  pv)))
    ann <- sprintf("r = %.3f\nR² = %.3f\n%s\nn = %d cells",
                   r, r2, p_lbl, n_keep)

    donor_plots[[donor]] <- ggplot(df_d, aes(x = TF_log, y = RUNX2_log)) +
      geom_point(alpha = 0.25, size = 0.7, colour = "#E74C3C") +
      geom_smooth(method = "lm", se = TRUE,
                  colour = "grey10", fill = "grey75", linewidth = 0.7) +
      annotate("text", x = Inf, y = Inf, label = ann,
               hjust = 1.08, vjust = 1.15, size = 2.8, lineheight = 1.35) +
      labs(title    = paste0(donor_short, "  (", grp, ")"),
           x        = paste0(tf, "  log\u2081\u209a(TCPM)"),
           y        = "RUNX2  log\u2081\u209a(TCPM)") +
      theme_classic(base_size = 9) +
      theme(plot.title  = element_text(size = 8.5, face = "bold"),
            axis.title  = element_text(size = 7.5),
            plot.margin = margin(6, 10, 6, 6))
  }

  # Multi-panel PDF: all donors in one figure
  n_d    <- length(donor_plots)
  n_cols <- min(5, n_d)
  n_rows <- ceiling(n_d / n_cols)

  p_all <- wrap_plots(donor_plots, ncol = n_cols) +
    plot_annotation(
      title    = paste0(tf, " vs RUNX2 \u2014 per-sample correlation (RUNX2+ cells only)"),
      subtitle = paste0(
        "MS patients | ", tf, "+ AND RUNX2+ cells only (both TCPM > 0) | ",
        "log\u2081\u209a(TCPM) | Pearson r and R\u00b2 shown per donor"
      ),
      theme = theme(
        plot.title    = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 9, colour = "grey40")
      )
    )

  out_pdf <- file.path(plots_dir,
    paste0("persample_corr_RUNX2_", tf, "_MSonly_RUNXpos.pdf"))
  ggsave(out_pdf, p_all, width = n_cols * 4.5, height = n_rows * 4.5)
  cat("Saved:", out_pdf, "\n")
}

# ============================================================
# Summary CSV
# ============================================================
summary_df <- bind_rows(summary_rows) %>%
  arrange(tf, group, donor)

out_csv <- file.path(objects_dir, "persample_corr_summary_RUNXpos.csv")
write.csv(summary_df, out_csv, row.names = FALSE)
cat("\nSaved summary:", out_csv, "\n")

cat("\nSummary of correlations (TF+ RUNX2+ co-expressing cells):\n")
print(summary_df %>% select(tf, donor, group, n_tf_runx2_pos, pearson_r, r_squared, p_value))
