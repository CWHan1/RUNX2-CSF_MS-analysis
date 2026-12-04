# RUNX2 in Teff cells by RORA / RORC / BHLHE40 / CXCR6 status (MS donors)
#
# Within MS Teff cells (non-cluster 5), a cell is gene+ if SCT log-normalised expression > 0
# (equivalent to raw count > 0). For each donor, % RUNX2+ cells (SCT > 0) and mean RUNX2 SCT expression
# are compared between gene+ and gene- cells. Paired dot plots (one point per donor, lines join donors)
# with paired Wilcoxon signed-rank tests. Subgroups: all MS | RR-MS | PP-MS (SP-MS pooled).
# Donor x gate groups with <5 cells are dropped; tests need >=3 donors with both groups.
#
# Input:  objects/seu_step3_CD4_merged.rds
# Output: plots/pct_RUNX2pos_{GENE}pos_vs_neg_{allMS,RRMS,PPMS}.pdf,
#         plots/mean_RUNX2_{GENE}pos_vs_neg_{allMS,RRMS,PPMS}.pdf,
#         objects/RUNX2_{GENE}pos_vs_neg_by_donor.csv

library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)

BASE_DIR    <- Sys.getenv("CITESEQ_BASE_DIR", unset = getwd())
objects_dir <- file.path(BASE_DIR, "objects")
plots_dir   <- file.path(BASE_DIR, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

cd4_merged <- readRDS(file.path(objects_dir, "seu_step3_CD4_merged.rds"))

cd4_merged$foxp3_status <- factor(
  ifelse(as.character(cd4_merged$seurat_clusters) == "5",
         "FOXP3+ (Treg)", "FOXP3- (Teff)"),
  levels = c("FOXP3- (Teff)", "FOXP3+ (Treg)")
)

# Drop scale.data (large dense matrices, unused downstream) before subsetting
cd4_merged <- DietSeurat(cd4_merged, assays = c("RNA", "SCT"),
                          dimreducs = "rna.umap")
gc()

cd4_teff_ms <- subset(
  cd4_merged,
  group %in% c("RR-MS", "PP-MS", "SP-MS") & foxp3_status == "FOXP3- (Teff)"
)
DefaultAssay(cd4_teff_ms) <- "SCT"
gc()

# ============================================================
# Gate analysis: gene+ vs gene- within Teff, % RUNX2+ and mean RUNX2
# ============================================================
run_gate_analysis <- function(gate_gene, pos_colour, neg_colour,
                               cd4_teff_ms, objects_dir, plots_dir) {
  pos_label <- paste0(gate_gene, "+")
  neg_label <- paste0(gate_gene, "-")
  gate_col  <- paste0(tolower(gate_gene), "_group")

  expr_g <- FetchData(
    cd4_teff_ms,
    vars  = c(gate_gene, "RUNX2", "GSM_prefix", "group"),
    assay = "SCT"
  )

  expr_g <- expr_g %>%
    mutate(
      !!gate_col := factor(
        ifelse(.data[[gate_gene]] > 0, pos_label, neg_label),
        levels = c(neg_label, pos_label)
      ),
      ms_group = case_when(
        group == "RR-MS"                ~ "RR-MS",
        group %in% c("PP-MS", "SP-MS") ~ "PP-MS",
        TRUE                            ~ group
      )
    )

  cat(gate_gene, "gate breakdown:\n")
  print(table(expr_g[[gate_col]], expr_g$group))

  donor_g <- expr_g %>%
    group_by(GSM_prefix, group, ms_group, !!sym(gate_col)) %>%
    summarise(
      n_cells   = n(),
      pct_pos   = mean(RUNX2 > 0) * 100,
      mean_expr = mean(RUNX2),
      .groups   = "drop"
    ) %>%
    filter(n_cells >= 5)

  cat("\nPer-donor summary:\n")
  print(donor_g %>% arrange(group, GSM_prefix, !!sym(gate_col)))

  out_csv_g <- file.path(objects_dir,
    paste0("RUNX2_", gate_gene, "pos_vs_neg_by_donor.csv"))
  write.csv(as.data.frame(donor_g), out_csv_g, row.names = FALSE)
  cat("Saved donor table:", out_csv_g, "\n")

  run_paired_gene <- function(df, subgroup, metric) {
    sub <- if (is.null(subgroup)) df else df %>% filter(ms_group == subgroup)
    paired <- sub %>%
      group_by(GSM_prefix) %>%
      filter(n_distinct(!!sym(gate_col)) == 2) %>%
      ungroup()
    n <- n_distinct(paired$GSM_prefix)
    label_grp <- ifelse(is.null(subgroup), "All MS", subgroup)
    cat(label_grp, "/", metric, "— paired donors:", n, "\n")
    if (n < 3) {
      return(list(label = paste0("n=", n, " (insufficient)"),
                  note  = "insufficient paired donors", n = n))
    }
    neg_v <- paired %>% filter(!!sym(gate_col) == neg_label) %>%
      arrange(GSM_prefix) %>% pull(!!sym(metric))
    pos_v <- paired %>% filter(!!sym(gate_col) == pos_label) %>%
      arrange(GSM_prefix) %>% pull(!!sym(metric))
    wt <- wilcox.test(pos_v, neg_v, paired = TRUE, exact = FALSE)
    lbl <- ifelse(wt$p.value < 0.001, "p < 0.001",
           ifelse(wt$p.value < 0.01,  "p < 0.01",
           ifelse(wt$p.value < 0.05,
                  sprintf("p = %.3f", wt$p.value),
                  sprintf("p = %.3f (ns)", wt$p.value))))
    cat("  p =", wt$p.value, "\n")
    list(label = lbl,
         note  = paste0("Paired Wilcoxon signed-rank (n=", n, " donors)"),
         n     = n)
  }

  col_map_g <- setNames(c(neg_colour, pos_colour), c(neg_label, pos_label))

  make_gene_plot <- function(df, yvar, ylabel, title_suffix, stats) {
    y_max   <- max(df[[yvar]], na.rm = TRUE)
    bar_y   <- y_max * 1.12
    tip_y   <- y_max * 1.07
    label_y <- y_max * 1.20

    ggplot(df, aes(x = !!sym(gate_col), y = .data[[yvar]])) +
      geom_line(aes(group = GSM_prefix),
                colour = "grey60", linewidth = 0.6, alpha = 0.8) +
      geom_point(aes(fill = !!sym(gate_col)),
                 shape = 21, size = 3.5,
                 colour = "grey20", stroke = 0.5) +
      annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y,
               linewidth = 0.4, colour = "grey20") +
      annotate("segment", x = 1, xend = 1, y = bar_y, yend = tip_y,
               linewidth = 0.4, colour = "grey20") +
      annotate("segment", x = 2, xend = 2, y = bar_y, yend = tip_y,
               linewidth = 0.4, colour = "grey20") +
      annotate("text", x = 1.5, y = label_y,
               label = stats$label, size = 3.5) +
      scale_fill_manual(values = col_map_g) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.30)),
                         limits = c(0, NA)) +
      labs(
        title    = paste0(ylabel, ": ", gate_gene, "+ vs ", gate_gene,
                          "- Teff\n", title_suffix),
        subtitle = paste0("Gate: ", gate_gene, " (SCT > 0) | Teff cells only\n",
                          "Each point = one donor | Lines connect paired donors\n",
                          stats$note),
        x        = NULL,
        y        = ylabel
      ) +
      theme_classic(base_size = 11) +
      theme(
        legend.position = "none",
        axis.text.x     = element_text(size = 11, colour = "grey10"),
        axis.text.y     = element_text(size = 10),
        plot.title      = element_text(size = 11, face = "bold", lineheight = 1.3),
        plot.subtitle   = element_text(size = 8, colour = "grey40", lineheight = 1.4),
        plot.margin     = margin(10, 15, 10, 10)
      )
  }

  subgroups_g <- list(
    list(label = NULL,    tag = "allMS", title = "All MS"),
    list(label = "RR-MS", tag = "RRMS",  title = "RR-MS only"),
    list(label = "PP-MS", tag = "PPMS",  title = "PP-MS (+ SP-MS)")
  )

  for (sg in subgroups_g) {
    sub_df <- if (is.null(sg$label)) donor_g else
      donor_g %>% filter(ms_group == sg$label)

    st_pct  <- run_paired_gene(donor_g, sg$label, "pct_pos")
    p_pct   <- make_gene_plot(sub_df, "pct_pos",
                               "% RUNX2+ cells", sg$title, st_pct)
    out_pct <- file.path(plots_dir,
      paste0("pct_RUNX2pos_", gate_gene, "pos_vs_neg_", sg$tag, ".pdf"))
    ggsave(out_pct, p_pct, width = 4.5, height = 6.5)
    cat("Saved:", out_pct, "\n")

    st_mean  <- run_paired_gene(donor_g, sg$label, "mean_expr")
    p_mean   <- make_gene_plot(sub_df, "mean_expr",
                                "Mean RUNX2 expression (SCT)", sg$title, st_mean)
    out_mean <- file.path(plots_dir,
      paste0("mean_RUNX2_", gate_gene, "pos_vs_neg_", sg$tag, ".pdf"))
    ggsave(out_mean, p_mean, width = 4.5, height = 6.5)
    cat("Saved:", out_mean, "\n")
  }
}

# ============================================================
# Genes
# ============================================================
run_gate_analysis(
  gate_gene   = "RORA",
  pos_colour  = "#756BB1",
  neg_colour  = "#BCBDDC",
  cd4_teff_ms = cd4_teff_ms,
  objects_dir = objects_dir,
  plots_dir   = plots_dir
)

run_gate_analysis(
  gate_gene   = "RORC",
  pos_colour  = "#E6550D",
  neg_colour  = "#9ECAE1",
  cd4_teff_ms = cd4_teff_ms,
  objects_dir = objects_dir,
  plots_dir   = plots_dir
)

run_gate_analysis(
  gate_gene   = "BHLHE40",
  pos_colour  = "#E6550D",
  neg_colour  = "#9ECAE1",
  cd4_teff_ms = cd4_teff_ms,
  objects_dir = objects_dir,
  plots_dir   = plots_dir
)

run_gate_analysis(
  gate_gene   = "CXCR6",
  pos_colour  = "#31A354",
  neg_colour  = "#A1D99B",
  cd4_teff_ms = cd4_teff_ms,
  objects_dir = objects_dir,
  plots_dir   = plots_dir
)
