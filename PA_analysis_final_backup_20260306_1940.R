# =============================================================================
# PA metabolism genes in liver cancer (TCGA-LIHC, GSE76427, GSE54236)
# Stable and restart-safe version
# =============================================================================

options(stringsAsFactors = FALSE)

required_pkgs <- c(
  "TCGAbiolinks", "SummarizedExperiment", "edgeR", "limma", "GEOquery",
  "AnnotationDbi", "stringr", "dplyr", "readr", "tibble"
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
})

# ------------------------------ config ------------------------------

PA_GENES <- c(
  "DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
  "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
  "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
  "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2"
)

OUT_DIR <- file.path(getwd(), "results_pa")
CACHE_DIR <- file.path(getwd(), "cache_pa")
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

  pa_res <- res %>%
    filter(gene %in% PA_GENES) %>%
    mutate(
      regulation = classify_reg(logFC, FDR)
    ) %>%
    as_tibble()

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
  is_tumor <- grepl(tumor_patterns, txt, perl = TRUE)
  is_normal <- grepl(normal_patterns, txt, perl = TRUE)

  group <- ifelse(is_tumor, "Tumor", ifelse(is_normal, "Normal", NA_character_))
  if (any(is.na(group))) stop("Cannot classify all samples using column: ", col)
  factor(group, levels = c("Normal", "Tumor"))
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
  fit <- eBayes(fit)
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

# ------------------------------ main ------------------------------

set.seed(123)
log_msg("Pipeline start")

tcga_res <- safe_run("TCGA-LIHC", run_tcga())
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

if (is.null(tcga_res) || is.null(gse76427_res) || is.null(gse54236_res)) {
  stop("At least one dataset failed. Check logs and cache, then rerun.")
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

log_msg("Pipeline finished. Outputs in:", OUT_DIR)
