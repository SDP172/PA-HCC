# =============================================================================
# PA metabolism genes in liver cancer (TCGA-LIHC, GSE76427, GSE54236)
# Stable and restart-safe version
# =============================================================================

options(stringsAsFactors = FALSE)

get_script_dir <- function() {
  # Rscript mode
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  }
  # source() mode (common)
  if (!is.null(sys.frames()[[1]]$ofile) && nzchar(sys.frames()[[1]]$ofile)) {
    return(dirname(normalizePath(sys.frames()[[1]]$ofile, winslash = "/", mustWork = FALSE)))
  }
  # source() mode (scan call stack)
  calls <- sys.calls()
  for (i in rev(seq_along(calls))) {
    cl <- calls[[i]]
    if (!is.call(cl)) next
    fn <- as.character(cl[[1]])[1]
    if (identical(fn, "source")) {
      f <- NULL
      if ("file" %in% names(as.list(cl))) {
        f <- tryCatch(eval(cl$file, envir = sys.frame(i)), error = function(e) NULL)
      } else if (length(cl) >= 2) {
        f <- tryCatch(eval(cl[[2]], envir = sys.frame(i)), error = function(e) NULL)
      }
      if (!is.null(f) && length(f) == 1 && nzchar(as.character(f))) {
        return(dirname(normalizePath(as.character(f), winslash = "/", mustWork = FALSE)))
      }
    }
  }
  # RStudio interactive: current active editor file
  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(p)) {
      return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
    }
  }
  # fallback
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

required_pkgs <- c(
  "TCGAbiolinks", "SummarizedExperiment", "edgeR", "limma", "GEOquery",
  "AnnotationDbi", "stringr", "dplyr", "readr", "tibble",
  "ggplot2", "pheatmap", "tidyr", "gtable"
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Please install them once before running this script."
  )
}

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(edgeR)
  library(limma)
  library(GEOquery)
  library(AnnotationDbi)
  library(stringr)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(tidyr)
  library(gtable)
})

# ------------------------------ config ------------------------------

PA_GENES <- c(
  "DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
  "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
  "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
  "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2"
)

BASE_DIR <- get_script_dir()
OUT_DIR <- file.path(BASE_DIR, "results_pa")
CACHE_DIR <- file.path(BASE_DIR, "cache_pa")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n")

save_csv_rds <- function(df, name) {
  readr::write_csv(df, file.path(OUT_DIR, paste0(name, ".csv")))
  saveRDS(df, file.path(OUT_DIR, paste0(name, ".rds")))
}

safe_run <- function(tag, expr) {
  log_msg("Start:", tag)
  out <- tryCatch(expr, error = function(e) {
    log_msg("Failed:", tag, "|", conditionMessage(e))
    NULL
  })
  if (!is.null(out)) log_msg("Done:", tag)
  out
}

load_local_csv_or_rds <- function(paths) {
  for (p in paths) {
    if (!file.exists(p)) next
    x <- tryCatch({
      if (grepl("\\.rds$", p, ignore.case = TRUE)) readRDS(p) else read.csv(p, check.names = FALSE)
    }, error = function(e) NULL)
    if (!is.null(x)) {
      log_msg("Local fallback loaded:", p)
      return(as_tibble(x))
    }
  }
  NULL
}

normalize_tcga <- function(df) {
  if (is.null(df) || !nrow(df) || !all(c("gene", "logFC") %in% colnames(df))) return(NULL)
  if (!"FDR" %in% colnames(df)) {
    if ("adj.P.Val" %in% colnames(df)) {
      df$FDR <- df$adj.P.Val
    } else if ("PValue" %in% colnames(df)) {
      df$FDR <- p.adjust(df$PValue, method = "BH")
    } else {
      return(NULL)
    }
  }
  if (!"regulation" %in% colnames(df)) {
    df$regulation <- classify_reg(df$logFC, df$FDR)
  }
  as_tibble(df)
}

normalize_geo <- function(df) {
  if (is.null(df) || !nrow(df) || !all(c("gene", "logFC") %in% colnames(df))) return(NULL)
  if (!"adj.P.Val" %in% colnames(df)) {
    if ("FDR" %in% colnames(df)) {
      df$adj.P.Val <- df$FDR
    } else if ("P.Value" %in% colnames(df)) {
      df$adj.P.Val <- p.adjust(df$P.Value, method = "BH")
    } else {
      return(NULL)
    }
  }
  if (!"regulation" %in% colnames(df)) {
    df$regulation <- classify_reg(df$logFC, df$adj.P.Val)
  }
  as_tibble(df)
}

load_local_tcga <- function() {
  normalize_tcga(load_local_csv_or_rds(c(
    file.path(CACHE_DIR, "tcga_pa_results.rds"),
    file.path(OUT_DIR, "TCGA_PA_results.rds"),
    file.path(OUT_DIR, "TCGA_PA_results.csv"),
    file.path(BASE_DIR, "TCGA_PA_results.csv"),
    file.path(getwd(), "TCGA_PA_results.csv")
  )))
}

load_local_gse76427 <- function() {
  normalize_geo(load_local_csv_or_rds(c(
    file.path(CACHE_DIR, "gse76427_pa_results.rds"),
    file.path(OUT_DIR, "GSE76427_PA_results.rds"),
    file.path(OUT_DIR, "GSE76427_PA_results.csv"),
    file.path(BASE_DIR, "GSE76427_results.csv"),
    file.path(BASE_DIR, "GSE76427_PA_results_corrected.csv"),
    file.path(getwd(), "GSE76427_results.csv"),
    file.path(getwd(), "GSE76427_PA_results_corrected.csv")
  )))
}

load_local_gse54236 <- function() {
  normalize_geo(load_local_csv_or_rds(c(
    file.path(CACHE_DIR, "gse54236_pa_results.rds"),
    file.path(OUT_DIR, "GSE54236_PA_results.rds"),
    file.path(OUT_DIR, "GSE54236_PA_results.csv"),
    file.path(BASE_DIR, "GSE54236_results.csv"),
    file.path(BASE_DIR, "GSE54236_PA_results.csv"),
    file.path(getwd(), "GSE54236_results.csv"),
    file.path(getwd(), "GSE54236_PA_results.csv")
  )))
}

dedup_by_pvalue <- function(df, p_col) {
  if (!nrow(df)) return(df)
  df %>%
    arrange(.data[[p_col]]) %>%
    distinct(gene, .keep_all = TRUE)
}

classify_reg <- function(logfc, p) {
  ifelse(logfc > 0 & p < 0.05, "Up",
    ifelse(logfc < 0 & p < 0.05, "Down", "Not Significant")
  )
}

consistent_label <- function(a, b) {
  if (is.na(a) || is.na(b)) return("Missing")
  if (a == b) return("Consistent")
  if (a == "Not Significant" || b == "Not Significant") return("Partially Consistent")
  "Inconsistent"
}

# ------------------------------ TCGA ------------------------------

run_tcga <- function() {
  cache_file <- file.path(CACHE_DIR, "tcga_pa_results.rds")
  if (file.exists(cache_file)) {
    log_msg("Load cache:", cache_file)
    return(readRDS(cache_file))
  }

  query <- GDCquery(
    project = "TCGA-LIHC",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )

  GDCdownload(query, directory = CACHE_DIR)
  se <- GDCprepare(query, directory = CACHE_DIR)

  expr <- assay(se)
  sample_info <- as.data.frame(colData(se))
  group <- ifelse(sample_info$definition == "Solid Tissue Normal", "Normal", "Tumor")
  group <- factor(group, levels = c("Normal", "Tumor"))

  gene_anno <- as.data.frame(rowData(se))[, c("gene_id", "gene_name")]
  gene_anno <- gene_anno[!is.na(gene_anno$gene_name) & gene_anno$gene_name != "", ]
  gene_anno$gene_id_clean <- str_replace(gene_anno$gene_id, "\\..*$", "")
  map_id2symbol <- setNames(gene_anno$gene_name, gene_anno$gene_id)

  common_ids <- intersect(rownames(expr), names(map_id2symbol))
  expr_symbol <- expr[common_ids, , drop = FALSE]
  rownames(expr_symbol) <- map_id2symbol[common_ids]
  expr_symbol <- rowsum(expr_symbol, group = rownames(expr_symbol))

  design <- model.matrix(~ group)
  y <- DGEList(counts = expr_symbol, group = group)
  keep <- filterByExpr(y, design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  saveRDS(as_tibble(res), file.path(CACHE_DIR, "tcga_all_results.rds"))

  pa_res <- res %>%
    filter(gene %in% PA_GENES) %>%
    mutate(
      regulation = classify_reg(logFC, FDR)
    ) %>%
    as_tibble()

  # Save log2 expression matrix for PA genes (used in correlation heatmap).
  pa_expr_log2 <- log2(expr_symbol[intersect(PA_GENES, rownames(expr_symbol)), , drop = FALSE] + 1)
  saveRDS(pa_expr_log2, file.path(CACHE_DIR, "tcga_pa_expr_log2.rds"))
  saveRDS(pa_res, cache_file)
  rm(se, expr, expr_symbol, y, fit, qlf, res)
  gc()
  pa_res
}

# ------------------------------ GEO generic ------------------------------

extract_symbol_map_from_fdata <- function(eset) {
  fd <- fData(eset)
  if (is.null(fd) || !nrow(fd)) return(NULL)

  gene_col_idx <- grep("symbol|gene[ _]?symbol|gene assignment", colnames(fd), ignore.case = TRUE)
  if (!length(gene_col_idx)) return(NULL)

  gene_col <- colnames(fd)[gene_col_idx[1]]
  map <- tibble(
    PROBEID = rownames(fd),
    SYMBOL = as.character(fd[[gene_col]])
  ) %>%
    mutate(
      SYMBOL = str_split(SYMBOL, "///|//|;|,") |> vapply(function(x) trimws(x[1]), character(1)),
      SYMBOL = toupper(SYMBOL)
    ) %>%
    filter(!is.na(SYMBOL), SYMBOL != "", SYMBOL != "---") %>%
    distinct(PROBEID, .keep_all = TRUE)

  map
}

build_group_from_pheno <- function(pheno, candidate_cols, tumor_patterns, normal_patterns) {
  col <- candidate_cols[candidate_cols %in% colnames(pheno)][1]
  if (is.na(col)) stop("No phenotype column found for grouping.")

  txt <- tolower(as.character(pheno[[col]]))
  is_normal <- grepl(normal_patterns, txt, perl = TRUE)
  is_tumor <- grepl(tumor_patterns, txt, perl = TRUE) & !is_normal

  group <- ifelse(is_normal, "Normal", ifelse(is_tumor, "Tumor", NA_character_))
  group <- factor(group, levels = c("Normal", "Tumor"))
  group
}

run_geo <- function(gse_id, group_builder, cache_name) {
  cache_file <- file.path(CACHE_DIR, paste0(cache_name, ".rds"))
  if (file.exists(cache_file)) {
    log_msg("Load cache:", cache_file)
    return(readRDS(cache_file))
  }

  eset <- getGEO(gse_id, GSEMatrix = TRUE)[[1]]
  expr <- exprs(eset)
  pheno <- pData(eset)
  group <- group_builder(pheno)
  keep_samples <- !is.na(group)
  if (!all(keep_samples)) {
    log_msg("Drop unclassified samples:", sum(!keep_samples), "from", gse_id)
  }
  expr <- expr[, keep_samples, drop = FALSE]
  group <- droplevels(group[keep_samples])
  group_counts <- table(group)
  log_msg(gse_id, "group counts:", paste(names(group_counts), as.integer(group_counts), collapse = ", "))
  if (length(group_counts) < 2 || any(group_counts < 2)) {
    stop("Insufficient sample count per group in ", gse_id, ": ", paste(names(group_counts), group_counts, collapse = ", "))
  }

  probe2gene <- extract_symbol_map_from_fdata(eset)
  if (is.null(probe2gene) || !nrow(probe2gene)) {
    stop("No usable probe-to-gene mapping found in fData for ", gse_id)
  }

  pa_probes <- probe2gene %>%
    filter(SYMBOL %in% PA_GENES) %>%
    distinct(SYMBOL, .keep_all = TRUE)

  if (!nrow(pa_probes)) stop("No PA genes found in platform annotation for ", gse_id)

  m <- expr[pa_probes$PROBEID, , drop = FALSE]
  rownames(m) <- pa_probes$SYMBOL[match(rownames(m), pa_probes$PROBEID)]

  design <- model.matrix(~ group)
  fit <- lmFit(m, design)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  res <- topTable(fit, coef = 2, number = Inf)
  res$gene <- rownames(res)
  res$regulation <- classify_reg(res$logFC, res$adj.P.Val)
  res <- as_tibble(res)

  saveRDS(res, cache_file)
  rm(eset, expr, pheno, m, fit)
  gc()
  res
}

# ------------------------------ merge ------------------------------

merge_three <- function(tcga, gse76427, gse54236) {
  tcga_clean <- tcga %>%
    transmute(
      gene = toupper(trimws(gene)),
      logFC_TCGA = logFC,
      P_TCGA = FDR,
      reg_TCGA = regulation
    )

  gse76427_clean <- gse76427 %>%
    transmute(
      gene = toupper(trimws(gene)),
      logFC_GSE76427 = logFC,
      P_GSE76427 = adj.P.Val,
      reg_GSE76427 = regulation
    )

  gse54236_clean <- gse54236 %>%
    transmute(
      gene = toupper(trimws(gene)),
      logFC_GSE54236 = logFC,
      P_GSE54236 = adj.P.Val,
      reg_GSE54236 = regulation
    )

  merged <- tcga_clean %>%
    full_join(gse76427_clean, by = "gene") %>%
    full_join(gse54236_clean, by = "gene") %>%
    filter(gene %in% PA_GENES)

  merged <- dedup_by_pvalue(merged, "P_TCGA")

  merged$consist_TCGA_GSE76427 <- mapply(consistent_label, merged$reg_TCGA, merged$reg_GSE76427)
  merged$consist_TCGA_GSE54236 <- mapply(consistent_label, merged$reg_TCGA, merged$reg_GSE54236)

  merged$consistent_count <- apply(
    merged[, c("reg_TCGA", "reg_GSE76427", "reg_GSE54236"), drop = FALSE],
    1,
    function(x) {
      regs <- x[!is.na(x) & x != "Not Significant"]
      if (length(regs) >= 2 && length(unique(regs)) == 1) 1 else 0
    }
  )

  merged
}

# ------------------------------ plotting ------------------------------

load_tcga_all_results <- function() {
  paths <- c(
    file.path(CACHE_DIR, "tcga_all_results.rds"),
    file.path(OUT_DIR, "TCGA_all_results.rds"),
    file.path(BASE_DIR, "TCGA_all_results.rds")
  )
  for (p in paths) {
    if (file.exists(p)) {
      x <- tryCatch(readRDS(p), error = function(e) NULL)
      if (!is.null(x) && all(c("gene", "logFC") %in% colnames(x))) return(as_tibble(x))
    }
  }
  rdata_file <- file.path(BASE_DIR, ".RData")
  if (file.exists(rdata_file)) {
    e <- new.env(parent = emptyenv())
    tryCatch(load(rdata_file, envir = e), error = function(err) NULL)
    if (exists("results_tcga", envir = e, inherits = FALSE)) {
      x <- get("results_tcga", envir = e, inherits = FALSE)
      if (all(c("gene", "logFC") %in% colnames(x))) return(as_tibble(x))
    }
  }
  NULL
}

load_tcga_pa_expr_log2 <- function() {
  p <- file.path(CACHE_DIR, "tcga_pa_expr_log2.rds")
  if (file.exists(p)) return(readRDS(p))

  rdata_file <- file.path(BASE_DIR, ".RData")
  if (!file.exists(rdata_file)) return(NULL)
  e <- new.env(parent = emptyenv())
  tryCatch(load(rdata_file, envir = e), error = function(err) NULL)
  if (exists("expr_matrix_symbol", envir = e, inherits = FALSE)) {
    m <- get("expr_matrix_symbol", envir = e, inherits = FALSE)
    m <- as.matrix(m)
    return(log2(m[intersect(PA_GENES, rownames(m)), , drop = FALSE] + 1))
  }
  NULL
}

get_core_genes <- function(merged_pa, n = 5) {
  z <- merged_pa %>%
    mutate(
      score = rowMeans(abs(cbind(logFC_TCGA, logFC_GSE76427, logFC_GSE54236)), na.rm = TRUE)
    ) %>%
    arrange(desc(consistent_count), desc(score))
  unique(head(z$gene, n))
}

plot_core_bar <- function(merged_pa, core_genes) {
  df <- merged_pa %>%
    filter(gene %in% core_genes) %>%
    select(gene, logFC_TCGA, logFC_GSE76427, logFC_GSE54236) %>%
    pivot_longer(cols = starts_with("logFC_"), names_to = "dataset", values_to = "logFC") %>%
    mutate(
      dataset = factor(dataset, levels = c("logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236"),
                       labels = c("TCGA-LIHC", "GSE76427", "GSE54236")),
      gene = factor(gene, levels = core_genes)
    )

  p <- ggplot(df, aes(x = gene, y = logFC, fill = dataset)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray45") +
    scale_fill_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
    theme_bw(base_size = 13) +
    labs(
      title = "PA Core Genes Across Three Datasets",
      x = "Gene", y = "log2 Fold Change", fill = "Dataset"
    ) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  ggsave(file.path(OUT_DIR, "PA_core_genes_barplot.png"), p, width = 10, height = 5, dpi = 320)
}

plot_tcga_volcano <- function(tcga_all, core_genes) {
  if (is.null(tcga_all)) {
    log_msg("Skip volcano: tcga_all_results not available.")
    return(invisible(NULL))
  }
  if (!"FDR" %in% colnames(tcga_all) && "adj.P.Val" %in% colnames(tcga_all)) tcga_all$FDR <- tcga_all$adj.P.Val
  if (!"FDR" %in% colnames(tcga_all)) {
    log_msg("Skip volcano: no FDR/adj.P.Val column found.")
    return(invisible(NULL))
  }

  df <- tcga_all %>%
    filter(!is.na(logFC), !is.na(FDR), FDR > 0) %>%
    mutate(
      is_pa = ifelse(gene %in% PA_GENES, "PA genes", "Other genes"),
      label = ifelse(gene %in% core_genes, gene, "")
    )

  # Significance cutoffs
  fc_cut <- 1
  fdr_cut <- 0.05

  p <- ggplot(df, aes(x = logFC, y = -log10(FDR))) +
    geom_point(aes(color = is_pa), alpha = 0.35, size = 1.1) +
    # Emphasize PA genes on top
    geom_point(
      data = df[df$is_pa == "PA genes", ],
      color = "#C00000",
      fill = "#C00000",
      shape = 21,
      size = 2.2,
      alpha = 0.9,
      stroke = 0.2
    ) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "gray40") +
    geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "gray40") +
    scale_color_manual(values = c("PA genes" = "#C00000", "Other genes" = "gray75")) +
    theme_bw(base_size = 13) +
    labs(
      title = "TCGA-LIHC Volcano Plot: PA-Related Genes Highlighted",
      x = "log2 Fold Change",
      y = "-log10(FDR)",
      color = NULL
    )

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(aes(label = label), size = 3, max.overlaps = 20, box.padding = 0.35)
  } else {
    p <- p + geom_text(data = df[df$label != "", ], aes(label = label), vjust = -0.7, size = 3, check_overlap = TRUE)
  }
  ggsave(file.path(OUT_DIR, "TCGA_PA_volcano.png"), p, width = 9, height = 6.5, dpi = 320)
}

plot_cross_dataset_heatmap <- function(merged_pa) {
  mat <- merged_pa %>%
    select(gene, logFC_TCGA, logFC_GSE76427, logFC_GSE54236) %>%
    as.data.frame()
  rownames(mat) <- mat$gene
  mat <- as.matrix(mat[, -1, drop = FALSE])
  colnames(mat) <- c("TCGA-LIHC", "GSE76427", "GSE54236")
  mat <- mat[apply(mat, 1, function(x) any(!is.na(x))), , drop = FALSE]
  # Clustering on correlation cannot handle NA; keep complete cases for clarity.
  mat <- mat[complete.cases(mat), , drop = FALSE]

  # Keep the original title text for consistency.
  main_title <- "PA Genes Expression Pattern Across Datasets"
  ph <- pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "average",
    treeheight_row = 120,
    treeheight_col = 40,
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(120),
    border_color = "#DDDDDD",
    fontsize = 12,
    fontsize_row = 10,
    fontsize_col = 12,
    main = main_title,
    filename = NA,
    silent = TRUE
  )

  # Keep the dendrogram readable without taking excessive space.
  if ("tree_row" %in% ph$gtable$layout$name) {
    ph$gtable$widths[ph$gtable$layout$name == "tree_row"] <- grid::unit(2.4, "in")
  }
  if ("matrix" %in% ph$gtable$layout$name) {
    ph$gtable$widths[ph$gtable$layout$name == "matrix"] <- grid::unit(6.0, "in")
  }

  out_png <- file.path(OUT_DIR, "PA_genes_cross_dataset_heatmap.png")
  # Match PA_genes_logFC_heatmap.png size (1800x1200).
  png(out_png, width = 1800, height = 1200, units = "px", res = 150)
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
}

plot_cross_dataset_heatmap_smalltree <- function(merged_pa) {
  mat <- merged_pa %>%
    select(gene, logFC_TCGA, logFC_GSE76427, logFC_GSE54236) %>%
    as.data.frame()
  rownames(mat) <- mat$gene
  mat <- as.matrix(mat[, -1, drop = FALSE])
  colnames(mat) <- c("TCGA-LIHC", "GSE76427", "GSE54236")
  mat <- mat[apply(mat, 1, function(x) any(!is.na(x))), , drop = FALSE]
  mat <- mat[complete.cases(mat), , drop = FALSE]

  main_title <- "PA Genes Expression Pattern Across Datasets"
  ph <- pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "average",
    treeheight_row = 80,
    treeheight_col = 25,
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(120),
    border_color = "#DDDDDD",
    fontsize = 12,
    fontsize_row = 10,
    fontsize_col = 12,
    main = main_title,
    filename = NA,
    silent = TRUE
  )

  # Smaller dendrogram share to emphasize the heatmap.
  if ("tree_row" %in% ph$gtable$layout$name) {
    ph$gtable$widths[ph$gtable$layout$name == "tree_row"] <- grid::unit(1.6, "in")
  }
  if ("matrix" %in% ph$gtable$layout$name) {
    ph$gtable$widths[ph$gtable$layout$name == "matrix"] <- grid::unit(6.6, "in")
  }

  out_png <- file.path(OUT_DIR, "PA_genes_cross_dataset_heatmap_smalltree.png")
  png(out_png, width = 1800, height = 1200, units = "px", res = 150)
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
}

plot_tcga_pa_correlation <- function() {
  pa_expr_log2 <- load_tcga_pa_expr_log2()
  if (is.null(pa_expr_log2) || nrow(pa_expr_log2) < 2) {
    log_msg("Skip TCGA PA correlation heatmap: no PA expression matrix available.")
    return(invisible(NULL))
  }
  cor_mat <- cor(t(pa_expr_log2), method = "spearman", use = "pairwise.complete.obs")
  write.csv(cor_mat, file.path(OUT_DIR, "TCGA_PA_gene_correlation_matrix.csv"))

  pheatmap(
    cor_mat,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    display_numbers = TRUE,
    number_format = "%.2f",
    fontsize_number = 8,
    color = colorRampPalette(c("#2C7BB6", "#FFFFBF", "#D7191C"))(120),
    main = "TCGA-LIHC: PA Gene Correlation (Spearman)",
    filename = file.path(OUT_DIR, "TCGA_PA_gene_correlation_heatmap.png"),
    width = 11,
    height = 10
  )
}

# ------------------------------ main ------------------------------

set.seed(123)
log_msg("Pipeline start")
log_msg("Base dir:", BASE_DIR)
log_msg("Output dir:", OUT_DIR)
log_msg("Cache dir:", CACHE_DIR)

tcga_res <- safe_run("TCGA-LIHC", run_tcga())
if (is.null(tcga_res)) tcga_res <- safe_run("TCGA-LIHC local fallback", load_local_tcga())

gse76427_res <- safe_run(
  "GSE76427",
  run_geo(
    gse_id = "GSE76427",
    group_builder = function(pheno) {
      build_group_from_pheno(
        pheno = pheno,
        candidate_cols = c("source_name_ch1", "title", "characteristics_ch1"),
        tumor_patterns = "tumou?r|carcinoma|hcc|cancer",
        normal_patterns = "normal|non[- ]?tumou?r|adjacent"
      )
    },
    cache_name = "gse76427_pa_results"
  )
)
if (is.null(gse76427_res)) gse76427_res <- safe_run("GSE76427 local fallback", load_local_gse76427())

gse54236_res <- safe_run(
  "GSE54236",
  run_geo(
    gse_id = "GSE54236",
    group_builder = function(pheno) {
      build_group_from_pheno(
        pheno = pheno,
        candidate_cols = c("source_name_ch1", "title", "characteristics_ch1"),
        tumor_patterns = "tumou?r|carcinoma|hcc|cancer|biopsy of tumor tissue",
        normal_patterns = "normal|non[- ]?tumou?r|adjacent"
      )
    },
    cache_name = "gse54236_pa_results"
  )
)
if (is.null(gse54236_res)) gse54236_res <- safe_run("GSE54236 local fallback", load_local_gse54236())

if (is.null(tcga_res) || is.null(gse76427_res) || is.null(gse54236_res)) {
  stop("At least one dataset failed both online and local fallback. Check network or local result files.")
}

save_csv_rds(tcga_res, "TCGA_PA_results")
save_csv_rds(gse76427_res, "GSE76427_PA_results")
save_csv_rds(gse54236_res, "GSE54236_PA_results")

merged_pa <- merge_three(tcga_res, gse76427_res, gse54236_res)
save_csv_rds(merged_pa, "PA_genes_three_datasets_merged")

core_2 <- merged_pa %>%
  filter(consistent_count == 1) %>%
  arrange(gene)
save_csv_rds(core_2, "core_genes_at_least_2_datasets")

core_3 <- merged_pa %>%
  filter(
    reg_TCGA %in% c("Up", "Down"),
    reg_TCGA == reg_GSE76427,
    reg_TCGA == reg_GSE54236
  ) %>%
  arrange(gene)
save_csv_rds(core_3, "core_genes_3_datasets")

core_genes_plot <- get_core_genes(merged_pa, n = 5)
tcga_all_res <- load_tcga_all_results()

safe_run("Plot: PA core barplot", plot_core_bar(merged_pa, core_genes_plot))
safe_run("Plot: TCGA volcano", plot_tcga_volcano(tcga_all_res, core_genes_plot))
safe_run("Plot: Cross-dataset heatmap", plot_cross_dataset_heatmap(merged_pa))
safe_run("Plot: TCGA PA correlation heatmap", plot_tcga_pa_correlation())

log_msg("Pipeline finished. Outputs in:", OUT_DIR)
