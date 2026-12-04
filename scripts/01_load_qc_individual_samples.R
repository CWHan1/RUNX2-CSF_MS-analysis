# Load and QC the individual sorted CSF CD4+ T cell CITE-seq samples (GSE286068)
#
# Reads the 10x matrices (RNA + ADT) for GSM8717331-GSM8717345, attaches sample and
# patient metadata, and applies QC filters. Multiplexed CITE-seq pools (GSM8717346+)
# are excluded.
#
# Input:  *_matrix.mtx.gz, *_barcodes.tsv.gz, *_features.tsv.gz,
#         GSE286068_GSM_to_condition_mapping.csv, 41467_2025_57002_MOESM34_ESM.xlsx
# Output: objects/seu_step1_individual.rds, plots/<sample>_QC_prefilter.{pdf,png}

BASE_DIR <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
setwd(BASE_DIR)

library(Seurat)
library(SeuratObject)
library(ggplot2)
library(dplyr)
library(readr)
library(readxl)
library(patchwork)
library(cowplot)
library(scales)
library(RColorBrewer)
library(data.table)

dir.create(file.path(BASE_DIR, "plots"),   showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(BASE_DIR, "objects"), showWarnings = FALSE, recursive = TRUE)

# Build file paths for a given prefix
get_paths <- function(prefix) {
  list(
    matrix   = file.path(BASE_DIR, paste0(prefix, "_matrix.mtx.gz")),
    barcodes = file.path(BASE_DIR, paste0(prefix, "_barcodes.tsv.gz")),
    features = file.path(BASE_DIR, paste0(prefix, "_features.tsv.gz"))
  )
}

# --- QC thresholds ---
min_RNA_features <- 200
max_RNA_features <- 5000
max_percent_mt   <- 20
min_ADT_features <- 5    # only applied if ADT present

# ---- Load and parse GSM mapping CSV ----
message("Loading GSM mapping CSV...")
gsm_raw <- readLines(file.path(BASE_DIR, "GSE286068_GSM_to_condition_mapping.csv"))

gsm_map <- do.call(rbind, lapply(gsm_raw[-1], function(line) {
  parts <- strsplit(line, ",")[[1]]
  data.frame(
    GSM_ID      = trimws(parts[1]),
    File_Prefix = trimws(parts[2]),
    Condition   = trimws(paste(parts[3:length(parts)], collapse = ",")),
    stringsAsFactors = FALSE
  )
}))

# ---- Select ONLY individual (non-multiplexed) samples ----
# GSM8717331-GSM8717345: individual sorted CSF CD4+ T cell scRNA-seq
# GSM8717346+: multiplexed CITE-seq pools - excluded
individual_rows <- gsm_map[!grepl("multiplexed", gsm_map$Condition,
                                  ignore.case = TRUE), ]

cat("Individual CSF scRNA-seq samples identified:", nrow(individual_rows), "\n\n")
print(individual_rows[, c("GSM_ID", "File_Prefix", "Condition")])

# Condition format: "CSF cells, XX-MSY" or "CSF cells, HDY" or "CSF cells, NINDY"
individual_rows$patient_label <- trimws(
  gsub("CSF cells,", "", individual_rows$Condition)
)

individual_rows$group <- dplyr::case_when(
  grepl("^RR",   individual_rows$patient_label) ~ "RR-MS",
  grepl("^PP",   individual_rows$patient_label) ~ "PP-MS",
  grepl("^SP",   individual_rows$patient_label) ~ "SP-MS",
  grepl("^HD",   individual_rows$patient_label) ~ "HD",
  grepl("^NIND", individual_rows$patient_label) ~ "NIND",
  TRUE ~ "Unknown"
)

cat("\nGroup distribution:\n")
print(table(individual_rows$group))

# ---- Load patient metadata from Excel ----
message("\nLoading patient metadata...")
meta_xlsx    <- file.path(BASE_DIR, "41467_2025_57002_MOESM34_ESM.xlsx")
patient_meta <- tryCatch(
  read_excel(meta_xlsx, sheet = 1),
  error = function(e) {
    message("Failed to load patient_meta: ", conditionMessage(e))
    NULL
  }
)
if (!is.null(patient_meta)) {
  cat("Patient metadata loaded:", nrow(patient_meta), "rows\n")
  cat("Columns:", paste(colnames(patient_meta), collapse = ", "), "\n")
}

# ---- Confirm all files present on disk ----
gsms_individual <- individual_rows$File_Prefix

file_check <- sapply(gsms_individual, function(prefix) {
  paths <- get_paths(prefix)
  all(file.exists(unlist(paths)))
})

cat("\nAll 3 files present per sample:\n")
print(file_check)

if (!all(file_check)) {
  stop("Missing files: ", paste(names(file_check)[!file_check], collapse = ", "))
}

# ---- Load each individual sample ----
seu_list <- list()

for (prefix in gsms_individual) {
  tryCatch({
    message("\n--- Loading: ", prefix, " ---")

    paths <- get_paths(prefix)

    # Read features to identify feature types
    feats <- read.table(
      gzfile(paths$features),
      sep       = "\t",
      header    = FALSE,
      col.names = c("id", "name", "type")
    )
    cat("  Feature types:", paste(
      paste0(names(table(feats$type)), "=", table(feats$type)),
      collapse = " | "), "\n")

    # Load sparse matrix with ReadMtx
    raw_mat <- ReadMtx(
      mtx            = paths$matrix,
      cells          = paths$barcodes,
      features       = paths$features,
      feature.column = 2,
      mtx.transpose  = FALSE
    )

    # Split by feature type
    rna_names <- make.unique(feats$name[feats$type == "Gene Expression"])
    adt_names <- make.unique(feats$name[feats$type == "Antibody Capture"])

    rna_counts <- raw_mat[rownames(raw_mat) %in% rna_names, , drop = FALSE]
    adt_counts <- raw_mat[rownames(raw_mat) %in% adt_names, , drop = FALSE]

    cat("  RNA:", nrow(rna_counts), "features |",
        "ADT:", nrow(adt_counts), "features |",
        "Raw barcodes:", ncol(rna_counts), "\n")

    # Create Seurat object - min.features drops empty droplets
    seu <- CreateSeuratObject(
      counts       = rna_counts,
      project      = prefix,
      min.cells    = 3,
      min.features = min_RNA_features
    )
    cat("  Cells after empty-droplet filter:", ncol(seu), "\n")

    # Add ADT assay if present
    if (nrow(adt_counts) > 0) {
      adt_sub <- adt_counts[, colnames(seu), drop = FALSE]
      seu[["ADT"]] <- CreateAssayObject(counts = adt_sub)
      cat("  ADT assay added\n")
    }

    # Sample-level metadata
    row_info <- individual_rows[individual_rows$File_Prefix == prefix, ]
    seu$GSM_prefix    <- prefix
    seu$GSM_ID        <- row_info$GSM_ID
    seu$condition     <- row_info$Condition
    seu$patient_label <- row_info$patient_label
    seu$group         <- row_info$group

    # Join patient metadata by patient label
    if (!is.null(patient_meta)) {
      pt_match <- patient_meta[
        trimws(patient_meta$SampleName..RML.) == trimws(row_info$patient_label), ]
      if (nrow(pt_match) == 1) {
        seu$batch     <- pt_match$Batch
        seu$gender    <- pt_match$Gender
        seu$type      <- pt_match$type
        seu$diagnosis <- pt_match$Diagnosis
        seu$EDSS      <- pt_match$EDSS
        cat("  Patient metadata joined\n")
      } else {
        cat("  WARNING: No metadata match for patient label:",
            row_info$patient_label, "\n")
      }
    }

    # Mitochondrial percentage
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

    # QC violin plots BEFORE filtering
    plot_feats <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
    if ("ADT" %in% Assays(seu)) {
      plot_feats <- c(plot_feats, "nFeature_ADT", "nCount_ADT")
    }
    p_qc <- VlnPlot(seu, features = plot_feats,
                    ncol = length(plot_feats), pt.size = 0) &
      theme(axis.text.x = element_blank())
    p_qc <- p_qc + plot_annotation(
      title    = paste0(prefix, " (", row_info$patient_label, " | ",
                        row_info$group, ")"),
      subtitle = paste0("Cells before QC filter: ", ncol(seu))
    )
    ggsave(file.path(BASE_DIR, "plots", paste0(prefix, "_QC_prefilter.pdf")),
           p_qc, width = 14, height = 4)
    ggsave(file.path(BASE_DIR, "plots", paste0(prefix, "_QC_prefilter.png")),
           p_qc, width = 14, height = 4, dpi = 150)

    message("  Cells BEFORE QC filter: ", ncol(seu))

    # Apply QC filters
    qc_filter <- seu$nFeature_RNA <= max_RNA_features &
      seu$percent.mt   <= max_percent_mt
    if ("ADT" %in% Assays(seu) && nrow(adt_counts) > 0) {
      qc_filter <- qc_filter & seu$nFeature_ADT >= min_ADT_features
    }
    seu <- seu[, qc_filter]

    message("  Cells AFTER QC filter:  ", ncol(seu))

    seu_list[[prefix]] <- seu
    gc()

  }, error = function(e) {
    message("!!! ERROR loading ", prefix, ": ", conditionMessage(e))
  })
}

# ---- Summary ----
cat("Samples loaded:", length(seu_list), "/", length(gsms_individual), "\n\n")

summary_df <- data.frame(
  Prefix       = names(seu_list),
  Patient      = sapply(seu_list, function(x) x$patient_label[1]),
  Group        = sapply(seu_list, function(x) x$group[1]),
  Diagnosis    = sapply(seu_list, function(x) {
    if ("diagnosis" %in% colnames(x@meta.data)) x$diagnosis[1] else NA
  }),
  Has_ADT      = sapply(seu_list, function(x) "ADT" %in% Assays(x)),
  Cells_postQC = sapply(seu_list, ncol)
)
print(summary_df)
cat("\nTotal cells:", sum(summary_df$Cells_postQC), "\n")

cat("\nCells by group:\n")
print(tapply(summary_df$Cells_postQC, summary_df$Group, sum))

saveRDS(seu_list, file.path(BASE_DIR, "objects", "seu_step1_individual.rds"))
message("\nseu_step1_individual.rds saved to objects/")
