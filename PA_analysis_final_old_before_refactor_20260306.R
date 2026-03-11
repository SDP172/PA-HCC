# =============================================================================
# 纾疯剛閰革紙PA锛変唬璋㈢浉鍏冲熀鍥犲湪鑲濈檶涓殑琛ㄨ揪楠岃瘉
# 鏁版嵁闆嗭細TCGA-LIHC, GSE76427, GSE54236
# =============================================================================

# 璁剧疆宸ヤ綔鐩綍锛堣鏍规嵁瀹為檯鎯呭喌淇敼锛?
setwd("D:/R-4.5.2/涓村簥鏁版嵁鍒嗘瀽")

# ------------------------------ 鍔犺浇鍖?------------------------------
install.packages(c("reshape2", "ggplot2"))  # 濡傛灉鏈畨瑁卛nstall.packages("Hmisc")           # 鐢ㄤ簬璁＄畻鐩稿叧绯绘暟鍜孭鍊肩煩闃?
install.packages("pheatmap")         # 鐢ㄤ簬缁樺埗鐑浘锛堣嫢灏氭湭瀹夎锛?
# 1. 鍔犺浇鎵€闇€鍖?
library(pheatmap)          # 缁樺埗鐑浘
library(Hmisc)              # 鐢ㄤ簬璁＄畻鐩稿叧绯绘暟鍙奝鍊肩煩闃碉紙rcorr锛?
library(corrplot)           # 鍙€夛紝鐢ㄤ簬鏇寸編瑙傜殑鐩稿叧鍥?

library(TCGAbiolinks)
library(edgeR)
library(limma)
library(GEOquery)
library(SummarizedExperiment)
library(hgu133plus2.db)          # 鐢ㄤ簬GSE76427锛圙PL570锛?
library(stringr)
library(ggplot2)
library(pheatmap)

# 瀹夎骞跺姞杞藉繀瑕佺殑鍖?

library(reshape2)
library(ggplot2)

library(tidyr)   # pivot_longer 鎵€鍦ㄥ寘
library(ggplot2)

# ------------------------------ 1. TCGA-LIHC 鍒嗘瀽 ------------------------------
cat("========== 寮€濮嬪鐞?TCGA-LIHC ==========\n")

# 涓嬭浇鏁版嵁锛堝鏋滃凡缁忎笅杞借繃锛屽彲璺宠繃涓嬭浇锛岀洿鎺ヤ娇鐢ㄥ凡鏈?data 瀵硅薄锛?
query <- GDCquery(
  project = "TCGA-LIHC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query)
data <- GDCprepare(query)

# 鑾峰彇琛ㄨ揪鐭╅樀鍜屾牱鏈俊鎭?
expr_matrix <- assay(data)
sample_info <- colData(data)
table(sample_info$definition)   # 鏌ョ湅鏍锋湰绫诲瀷
group <- ifelse(sample_info$definition == "Solid Tissue Normal", "Normal", "Tumor")

# 鍩哄洜娉ㄩ噴锛氬皢 Ensembl ID 杞崲涓?gene symbol
gene_anno <- as.data.frame(rowData(data))[, c("gene_id", "gene_name")]
gene_anno <- gene_anno[!is.na(gene_anno$gene_name) & gene_anno$gene_name != "", ]
# 鍘婚櫎 Ensembl ID 鐨勭増鏈彿
gene_anno$gene_id_clean <- str_replace(gene_anno$gene_id, "\\..*$", "")
# 鍒涘缓鏄犲皠锛堝甫鐗堟湰鍙风殑 ID -> gene symbol锛?
map_id2symbol <- setNames(gene_anno$gene_name, gene_anno$gene_id)

# 灏嗚〃杈剧煩闃电殑琛屽悕鏀逛负 gene symbol锛堝涓帰閽堝搴斿悓涓€鍩哄洜鏃跺彇涓綅鏁帮級
common_ids <- intersect(rownames(expr_matrix), names(map_id2symbol))
expr_symbol <- expr_matrix[common_ids, ]
rownames(expr_symbol) <- map_id2symbol[common_ids]
# 鍚堝苟閲嶅鍩哄洜锛堝彇涓綅鏁帮級
expr_symbol <- as.data.frame(expr_symbol)
expr_symbol <- aggregate(. ~ rownames(expr_symbol), data = expr_symbol, FUN = median)
rownames(expr_symbol) <- expr_symbol[, 1]
expr_symbol <- as.matrix(expr_symbol[, -1])

# 宸紓鍒嗘瀽锛坋dgeR锛?
design <- model.matrix(~ group)
y <- DGEList(counts = expr_symbol, group = group)
keep <- filterByExpr(y, design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
results_tcga <- topTags(qlf, n = Inf)$table
results_tcga$gene <- rownames(results_tcga)   # 姝ゆ椂 gene 鍒楀凡缁忔槸 gene symbol

# 绛涢€?PA 鍩哄洜
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")
pa_results_tcga <- results_tcga[results_tcga$gene %in% pa_genes, ]
pa_results_tcga$regulation <- ifelse(pa_results_tcga$logFC > 0 & pa_results_tcga$FDR < 0.05, "Up",
                                     ifelse(pa_results_tcga$logFC < 0 & pa_results_tcga$FDR < 0.05, "Down", "Not Significant"))

# 淇濆瓨 TCGA 缁撴灉
save(pa_results_tcga, file = "TCGA_PA_results.RData")
write.csv(pa_results_tcga, "TCGA_PA_results.csv", row.names = FALSE)






# ========== GSE76427 澶勭悊锛堝钩鍙?GPL10558锛?==========
cat("\n========== 澶勭悊 GSE76427 (GPL10558) ==========\n")

# 鍔犺浇蹇呰鐨勫寘
library(GEOquery)
library(limma)
library(illuminaHumanv4.db)  # 鐢ㄤ簬鎺㈤拡娉ㄩ噴锛堝鐢級

# 涓嬭浇鏁版嵁锛堝鏋滀箣鍓嶅凡涓嬭浇杩囷紝鍙烦杩囷級
gse76427 <- getGEO("GSE76427", GSEMatrix = TRUE)[[1]]
expr_gse76427 <- exprs(gse76427)
pheno_gse76427 <- pData(gse76427)

# 鏋勫缓鍒嗙粍锛堟牴鎹?source_name_ch1锛?
table(pheno_gse76427$source_name_ch1)
group_gse76427 <- ifelse(pheno_gse76427$source_name_ch1 == "hepatocellular carcinoma tumor tissue", 
                         "Tumor", "Normal")
cat("鍒嗙粍鎯呭喌锛歕n")
print(table(group_gse76427))

# ---------- 鎺㈤拡娉ㄩ噴锛氫紭鍏堜娇鐢?illuminaHumanv4.db ----------
# 妫€鏌ョ涓€涓帰閽?ID 鏄惁鑳借 illuminaHumanv4.db 璇嗗埆
test_probe <- head(rownames(expr_gse76427), 1)
valid_keys <- tryCatch({
  test_probe %in% keys(illuminaHumanv4.db, keytype = "PROBEID")
}, error = function(e) FALSE)

if (valid_keys) {
  cat("浣跨敤 illuminaHumanv4.db 杩涜娉ㄩ噴...\n")
  probe2gene <- select(illuminaHumanv4.db, 
                       keys = rownames(expr_gse76427), 
                       columns = "SYMBOL", 
                       keytype = "PROBEID")
  probe2gene <- probe2gene[!duplicated(probe2gene$PROBEID), ]
} else {
  cat("illuminaHumanv4.db 鏃犳硶鍖归厤鎺㈤拡锛屽皾璇曡鍙栨湰鍦?GPL10558 骞冲彴鏂囦欢...\n")
  
  # 瀹氫箟鏈湴鏂囦欢鍚嶏紙涓庝綘淇濆瓨鐨勬枃浠跺悕涓€鑷达級
  local_file <- "GPL10558.soft.txt"
  
  if (!file.exists(local_file)) {
    stop("鏈湴鏂囦欢 '", local_file, "' 涓嶅瓨鍦ㄤ簬宸ヤ綔鐩綍: ", getwd())
  }
  
  # 璇诲彇鏈湴 SOFT 鏂囦欢
  gpl <- getGEO(filename = local_file)
  gpl_table <- Table(gpl)
  
  # 鏌ユ壘鍩哄洜绗﹀彿鍒楋紙閫氬父涓?"GENE_SYMBOL" 鎴?"Symbol"锛?
  symbol_col <- grep("GENE_SYMBOL|Symbol|gene", colnames(gpl_table), value = TRUE, ignore.case = TRUE)
  if (length(symbol_col) == 0) {
    stop("鏈壘鍒板熀鍥犵鍙峰垪锛岃妫€鏌?gpl_table 鐨勫垪鍚嶏細", paste(colnames(gpl_table), collapse = ", "))
  }
  symbol_col <- symbol_col[1]
  cat("浣跨敤鍩哄洜绗﹀彿鍒楋細", symbol_col, "\n")
  
  probe2gene <- gpl_table[, c("ID", symbol_col)]
  colnames(probe2gene) <- c("PROBEID", "SYMBOL")
  probe2gene <- probe2gene[probe2gene$SYMBOL != "" & !is.na(probe2gene$SYMBOL), ]
  probe2gene <- probe2gene[!duplicated(probe2gene$PROBEID), ]
}

# ---------- 鎻愬彇 PA 鍩哄洜鐨勮〃杈?----------
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")

pa_probes <- probe2gene[probe2gene$SYMBOL %in% pa_genes, ]
if (nrow(pa_probes) == 0) {
  warning("鏈壘鍒颁换浣?PA 鍩哄洜鐨勬帰閽堬紝璇锋鏌ュ熀鍥犲悕鏄惁鎷煎啓姝ｇ‘鎴栧钩鍙版槸鍚﹀寘鍚繖浜涘熀鍥犮€?)
} else {
  # 姣忎釜鍩哄洜淇濈暀涓€涓帰閽堬紙鍙栫涓€涓級
  pa_probes <- pa_probes[!duplicated(pa_probes$SYMBOL), ]
  rownames(pa_probes) <- pa_probes$PROBEID
  
  pa_expr_gse76427 <- expr_gse76427[rownames(pa_probes), , drop = FALSE]
  rownames(pa_expr_gse76427) <- pa_probes[rownames(pa_expr_gse76427), "SYMBOL"]
  
  cat("PA 鍩哄洜琛ㄨ揪鐭╅樀缁村害锛?, dim(pa_expr_gse76427), "\n")
  
  # ---------- 宸紓鍒嗘瀽 ----------
  design <- model.matrix(~ group_gse76427)
  fit <- lmFit(pa_expr_gse76427, design)
  fit <- eBayes(fit)
  results_gse76427 <- topTable(fit, coef = 2, number = Inf)
  results_gse76427$gene <- rownames(results_gse76427)
  results_gse76427$regulation <- ifelse(results_gse76427$logFC > 0 & results_gse76427$adj.P.Val < 0.05, "Up",
                                        ifelse(results_gse76427$logFC < 0 & results_gse76427$adj.P.Val < 0.05, "Down", "Not Significant"))
  
  # 鏄剧ず鏄捐憲宸紓鐨?PA 鍩哄洜
  significant <- results_gse76427[results_gse76427$regulation != "Not Significant", ]
  cat("\nGSE76427 涓樉钁楀樊寮傜殑 PA 鍩哄洜锛歕n")
  print(significant[, c("gene", "logFC", "adj.P.Val", "regulation")])
  
  # 淇濆瓨缁撴灉
  save(results_gse76427, file = "GSE76427_results.RData")
  write.csv(results_gse76427, "GSE76427_results.csv", row.names = FALSE)
  cat("GSE76427 缁撴灉宸蹭繚瀛樸€俓n")
}

# ------------------------------ 3. GSE54236 鍒嗘瀽 ------------------------------
cat("========== 寮€濮嬪鐞?GSE54236 ==========\n")

gse54236 <- getGEO("GSE54236", GSEMatrix = TRUE)[[1]]
expr_gse54236 <- exprs(gse54236)
pheno_gse54236 <- pData(gse54236)

# 鏋勫缓鍒嗙粍
table(pheno_gse54236$source_name_ch1)
group_gse54236 <- ifelse(pheno_gse54236$source_name_ch1 == "Biopsy of tumor tissue", "Tumor", "Normal")

# 鑾峰彇骞冲彴娉ㄩ噴
platform_id <- annotation(gse54236)
gpl <- getGEO(platform_id, destdir = ".")
gpl_table <- Table(gpl)
# 鎵惧埌鍩哄洜绗﹀彿鍒楋紙姝ゅ鍋囪鍒楀悕涓?"GENE_SYMBOL"锛岃鏍规嵁瀹為檯鎯呭喌淇敼锛?
gene_col <- grep("GENE_SYMBOL|Symbol|gene symbol", colnames(gpl_table), value = TRUE, ignore.case = TRUE)[1]
if (is.na(gene_col)) stop("鏈壘鍒板熀鍥犵鍙峰垪锛岃妫€鏌?gpl_table 鍒楀悕")
probe2gene <- gpl_table[, c("ID", gene_col)]
colnames(probe2gene) <- c("ID", "SYMBOL")
probe2gene <- probe2gene[probe2gene$SYMBOL != "", ]
probe2gene <- probe2gene[!duplicated(probe2gene$ID), ]

# 鎻愬彇 PA 鍩哄洜琛ㄨ揪
pa_probes <- probe2gene[probe2gene$SYMBOL %in% pa_genes, ]
pa_probes <- pa_probes[!duplicated(pa_probes$SYMBOL), ]
rownames(pa_probes) <- pa_probes$ID

pa_expr_gse54236 <- expr_gse54236[rownames(pa_probes), , drop = FALSE]
rownames(pa_expr_gse54236) <- pa_probes[rownames(pa_expr_gse54236), "SYMBOL"]

# 宸紓鍒嗘瀽
design <- model.matrix(~ group_gse54236)
fit <- lmFit(pa_expr_gse54236, design)
fit <- eBayes(fit)
results_gse54236 <- topTable(fit, coef = 2, number = Inf)
results_gse54236$gene <- rownames(results_gse54236)
results_gse54236$regulation <- ifelse(results_gse54236$logFC > 0 & results_gse54236$adj.P.Val < 0.05, "Up",
                                      ifelse(results_gse54236$logFC < 0 & results_gse54236$adj.P.Val < 0.05, "Down", "Not Significant"))

# 淇濆瓨 GSE54236 缁撴灉
save(results_gse54236, file = "GSE54236_results.RData")
write.csv(results_gse54236, "GSE54236_results.csv", row.names = FALSE)

# ------------------------------ 4. 鍚堝苟涓変釜鏁版嵁闆嗙殑缁撴灉 ------------------------------
cat("========== 寮€濮嬪悎骞剁粨鏋?==========\n")

# 娓呯悊 TCGA 缁撴灉
tcga_clean <- pa_results_tcga[, c("gene", "logFC", "FDR", "regulation")]
colnames(tcga_clean) <- c("gene", "logFC_TCGA", "P_TCGA", "reg_TCGA")

# 娓呯悊 GSE76427 缁撴灉
gse76427_clean <- results_gse76427[, c("gene", "logFC", "adj.P.Val", "regulation")]
colnames(gse76427_clean) <- c("gene", "logFC_GSE76427", "P_GSE76427", "reg_GSE76427")

# 娓呯悊 GSE54236 缁撴灉
gse54236_clean <- results_gse54236[, c("gene", "logFC", "adj.P.Val", "regulation")]
colnames(gse54236_clean) <- c("gene", "logFC_GSE54236", "P_GSE54236", "reg_GSE54236")

# 缁熶竴鍩哄洜鍚嶅ぇ灏忓啓
tcga_clean$gene <- toupper(trimws(tcga_clean$gene))
gse76427_clean$gene <- toupper(trimws(gse76427_clean$gene))
gse54236_clean$gene <- toupper(trimws(gse54236_clean$gene))

# 鍚堝苟
merged_df <- merge(tcga_clean, gse76427_clean, by = "gene", all = TRUE)
merged_df <- merge(merged_df, gse54236_clean, by = "gene", all = TRUE)

# 绛涢€?PA 鍩哄洜锛堢‘淇濆彧淇濈暀杩欎簺鍩哄洜锛?
merged_df_pa <- merged_df[merged_df$gene %in% pa_genes, ]

# 娣诲姞瓒嬪娍涓€鑷存€у垽鏂嚱鏁?
consistent <- function(reg1, reg2) {
  if (is.na(reg1) | is.na(reg2)) return("鏁版嵁缂哄け")
  if (reg1 == reg2) return("涓€鑷?)
  if (reg1 == "Not Significant" | reg2 == "Not Significant") return("閮ㄥ垎涓€鑷?)
  return("涓嶄竴鑷?)
}

merged_df_pa$consist_TCGA_GSE76427 <- mapply(consistent, merged_df_pa$reg_TCGA, merged_df_pa$reg_GSE76427)
merged_df_pa$consist_TCGA_GSE54236 <- mapply(consistent, merged_df_pa$reg_TCGA, merged_df_pa$reg_GSE54236)

# 淇濆瓨鏈€缁堝悎骞剁粨鏋?
write.csv(merged_df_pa, "PA_genes_three_datasets_merged.csv", row.names = FALSE)
save(merged_df_pa, file = "PA_genes_three_datasets_merged.RData")

cat("========== 鍏ㄩ儴瀹屾垚锛佸悎骞剁粨鏋滃凡淇濆瓨涓?PA_genes_three_datasets_merged.csv ==========\n")




# 鍔犺浇鏁版嵁锛堝鏋滆繕娌″姞杞斤級
merged_df_pa <- read.csv("PA_genes_three_datasets_merged.csv", stringsAsFactors = FALSE)

# 绛涢€夎嚦灏戝湪涓や釜鏁版嵁闆嗕腑鏄捐憲涓旀柟鍚戜竴鑷寸殑鍩哄洜
# 鍏堟坊鍔犱竴鍒楄褰曟樉钁楁柟鍚戠殑鏁伴噺
merged_df_pa$consistent_count <- apply(merged_df_pa[, c("reg_TCGA", "reg_GSE76427", "reg_GSE54236")], 1, function(x) {
  regs <- x[!is.na(x) & x != "Not Significant"]
  if (length(regs) >= 2 && length(unique(regs)) == 1) {
    return(1)  # 鑷冲皯涓や釜鏄捐憲涓旀柟鍚戜竴鑷?
  } else {
    return(0)
  }
})

# 鏌ョ湅绗﹀悎鏉′欢鐨勭粨鏋?
core_genes <- merged_df_pa[merged_df_pa$consistent_count == 1, ]
print(core_genes[, c("gene", "logFC_TCGA", "reg_TCGA", "logFC_GSE76427", "reg_GSE76427", "logFC_GSE54236", "reg_GSE54236")])

# 涔熷彲浠ョ瓫閫夋墍鏈変笁涓兘鏄捐憲涓斾竴鑷寸殑
three_consistent <- merged_df_pa[merged_df_pa$reg_TCGA == merged_df_pa$reg_GSE76427 & 
                                   merged_df_pa$reg_TCGA == merged_df_pa$reg_GSE54236 &
                                   merged_df_pa$reg_TCGA %in% c("Up", "Down"), ]
print(three_consistent[, c("gene", "logFC_TCGA", "reg_TCGA", "logFC_GSE76427", "reg_GSE76427", "logFC_GSE54236", "reg_GSE54236")])


# 鍋囪浣犲凡缁忔湁浜?merged_df_pa
library(ggplot2)

# 鎻愬彇 DGKH 鐨勬暟鎹?
dgkh_data <- merged_df_pa[merged_df_pa$gene == "DGKH", c("logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]
dgkh_data <- as.data.frame(t(dgkh_data))
colnames(dgkh_data) <- "logFC"
dgkh_data$dataset <- rownames(dgkh_data)

ggplot(dgkh_data, aes(x = dataset, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  labs(title = "DGKH expression change across three datasets", y = "log2 Fold Change") +
  geom_hline(yintercept = 0, linetype = "dashed")



# 閫夋嫨鍑犱釜鏍稿績鍩哄洜
core_genes_list <- c("DGKH", "AGPAT1", "PLD1", "LPIN1")
core_data <- merged_df_pa[merged_df_pa$gene %in% core_genes_list, 
                          c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]
rownames(core_data) <- core_data$gene
core_data <- core_data[, -1]

# 杞崲涓虹煩闃靛苟缁樺埗鐑浘
library(pheatmap)
pheatmap(core_data, 
         cluster_rows = FALSE, cluster_cols = FALSE,
         display_numbers = TRUE,
         main = "LogFC of PA genes in three datasets")


install.packages("knitr")

# 鍋囪 merged_df 鍖呭惈 gene, logFC_TCGA, logFC_GSE76427, logFC_GSE54236
library(reshape2)
library(ggplot2)

# 閫夋嫨鏍稿績鍩哄洜锛堝彲鏍规嵁 P 鍊肩瓫閫夛級
core_genes <- c("AGPAT1", "AGPAT2", "PLD1", "DGKH", "PLD4")
plot_df <- merged_df[merged_df$gene %in% core_genes, 
                     c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]
plot_df_melt <- melt(plot_df, id.vars = "gene", 
                     variable.name = "dataset", value.name = "logFC")

ggplot(plot_df_melt, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  theme_bw() +
  labs(title = "PA鏍稿績鍩哄洜璺ㄦ暟鎹泦琛ㄨ揪鍙樺寲瀵规瘮", y = "log2 Fold Change") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


install.packages("ggrepel")


# 鍋囪 results_tcga 鍖呭惈鎵€鏈夊熀鍥犵殑 logFC 鍜?FDR
library(ggplot2)
library(ggrepel)

# 鏍囪 PA 鍩哄洜
results_tcga$is_pa <- ifelse(results_tcga$gene %in% pa_genes, "Yes", "No")
results_tcga$label <- ifelse(results_tcga$gene %in% core_genes, results_tcga$gene, "")

ggplot(results_tcga, aes(x = logFC, y = -log10(FDR), color = is_pa)) +
  geom_point(alpha = 0.5) +
  scale_color_manual(values = c("Yes" = "red", "No" = "gray")) +
  geom_text_repel(aes(label = label), max.overlaps = 15) +
  theme_bw() +
  labs(title = "TCGA-LIHC 涓?PA 浠ｈ阿鍩哄洜琛ㄨ揪鐏北鍥?,
       x = "log2 Fold Change", y = "-log10(FDR)")




# 閫夋嫨鏍稿績鍩哄洜
core_genes <- c("AGPAT1", "AGPAT2", "PLD1")  # 鏍规嵁浣犵殑闇€瑕佽皟鏁?

# 鎻愬彇鏁版嵁
plot_df <- merged_df[merged_df$gene %in% core_genes, 
                     c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]

# 浣跨敤 pivot_longer 杞崲闀挎牸寮?
plot_df_long <- plot_df %>%
  pivot_longer(cols = starts_with("logFC"),
               names_to = "dataset",
               values_to = "logFC")

# 缁樺浘
ggplot(plot_df_long, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("logFC_TCGA" = "#E69F00", 
                               "logFC_GSE76427" = "#56B4E9", 
                               "logFC_GSE54236" = "#009E73"),
                    labels = c("TCGA", "GSE76427", "GSE54236")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  theme_bw(base_size = 14) +
  labs(title = "PA鏍稿績鍩哄洜璺ㄦ暟鎹泦琛ㄨ揪鍙樺寲瀵规瘮",
       x = "鍩哄洜", y = "log2 Fold Change", fill = "鏁版嵁闆?) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# 鍋囪 expr_matrix_symbol 鏄凡杞崲涓哄熀鍥犵鍙风殑 TCGA 琛ㄨ揪鐭╅樀锛堝凡杩囨护锛?
pa_expr_tcga <- expr_matrix_symbol[rownames(expr_matrix_symbol) %in% pa_genes, ]
pa_expr_tcga <- t(pa_expr_tcga)  # 杞疆涓?鏍锋湰脳鍩哄洜

cor_matrix <- cor(pa_expr_tcga, method = "spearman")

library(pheatmap)
pheatmap(cor_matrix, 
         display_numbers = TRUE, 
         main = "PA浠ｈ阿鐩稿叧鍩哄洜琛ㄨ揪鐩稿叧鎬?(TCGA)")

# ====================================================
# 鏍稿績鍩哄洜绛涢€変笌琛ㄦ牸鐢熸垚锛堟渶缁堢増锛?
# ====================================================

# 1. 璇诲彇鍚堝苟缁撴灉鏂囦欢
merged_df <- read.csv("PA_genes_three_datasets_merged.csv", stringsAsFactors = FALSE)

# 2. 鏌ョ湅鍒楀悕锛岀‘璁や笌鎻愪緵鐨勫垪鍚嶄竴鑷?
print(colnames(merged_df))

# 3. 澶勭悊閲嶅鍩哄洜锛堜緥濡?DGKB 鏈変袱琛岋級鈥斺€旀寜 TCGA P 鍊煎崌搴忔帓鍒楋紝姣忎釜鍩哄洜淇濈暀绗竴琛?
merged_df <- merged_df[order(merged_df$P_TCGA), ]            # 鎸?P_TCGA 浠庡皬鍒板ぇ鎺掑簭
merged_df <- merged_df[!duplicated(merged_df$gene), ]        # 姣忎釜鍩哄洜淇濈暀鏈€灏?P 鍊肩殑閭ｈ

# 4. 瀹氫箟鏄捐憲鎬ч槇鍊?
alpha <- 0.05

# 5. 杈呭姪鍑芥暟锛氬垽鏂竴琛屼腑鍝簺鏁版嵁闆嗘樉钁椾笖鏂瑰悜涓€鑷?
#    杩斿洖涓€涓垪琛紝鍖呭惈鏄捐憲鐨勬暟鎹泦鏁伴噺銆佸畠浠殑鏂瑰悜锛堝鏋滀竴鑷达級锛屽惁鍒?NA
get_significant_info <- function(row) {
  datasets <- c("TCGA", "GSE76427", "GSE54236")
  p_values <- c(row$P_TCGA, row$P_GSE76427, row$P_GSE54236)
  regs <- c(row$reg_TCGA, row$reg_GSE76427, row$reg_GSE54236)
  
  # 鏍囪鏄捐憲锛圥 < alpha 涓?regulation 涓?Up 鎴?Down锛?
  sig_idx <- which(p_values < alpha & regs %in% c("Up", "Down"))
  sig_regs <- regs[sig_idx]
  sig_count <- length(sig_idx)
  
  if (sig_count >= 2 && length(unique(sig_regs)) == 1) {
    # 鑷冲皯涓や釜鏄捐憲涓旀柟鍚戜竴鑷?
    direction <- unique(sig_regs)[1]
    return(list(count = sig_count, direction = direction, consistent = TRUE))
  } else if (sig_count == 3 && length(unique(sig_regs)) == 1) {
    # 涓変釜閮芥樉钁椾笖鏂瑰悜涓€鑷?
    direction <- unique(sig_regs)[1]
    return(list(count = sig_count, direction = direction, consistent = TRUE))
  } else {
    return(list(count = sig_count, direction = NA, consistent = FALSE))
  }
}

# 搴旂敤鍑芥暟鍒版瘡涓€琛?
info_list <- apply(merged_df, 1, function(r) {
  get_significant_info(as.list(r))
})
merged_df$sig_count <- sapply(info_list, function(x) x$count)
merged_df$consistent_dir <- sapply(info_list, function(x) x$direction)
merged_df$consistent <- sapply(info_list, function(x) x$consistent)

# 6. 绛涢€変笁涓暟鎹泦鍧囨樉钁椾笖鏂瑰悜涓€鑷寸殑鍩哄洜
three_consistent <- merged_df[merged_df$consistent & merged_df$sig_count == 3, ]

# 7. 绛涢€夎嚦灏戜袱涓暟鎹泦鏄捐憲涓旀柟鍚戜竴鑷寸殑鍩哄洜
two_consistent <- merged_df[merged_df$consistent & merged_df$sig_count >= 2, ]

# 8. 鏁寸悊杈撳嚭琛ㄦ牸锛堥€夋嫨闇€瑕佺殑鍒楋級
cols_to_keep <- c("gene",
                  "logFC_TCGA", "P_TCGA", "reg_TCGA",
                  "logFC_GSE76427", "P_GSE76427", "reg_GSE76427",
                  "logFC_GSE54236", "P_GSE54236", "reg_GSE54236")

if (nrow(three_consistent) > 0) {
  core_3 <- three_consistent[, cols_to_keep]
  write.csv(core_3, "core_genes_3_datasets.csv", row.names = FALSE)
  cat("\n涓変釜鏁版嵁闆嗗潎鏄捐憲涓旀柟鍚戜竴鑷寸殑鍩哄洜宸蹭繚瀛樿嚦 core_genes_3_datasets.csv\n")
  print(core_3)
} else {
  cat("\n娌℃湁鎵惧埌涓変釜鏁版嵁闆嗗潎鏄捐憲涓旀柟鍚戜竴鑷寸殑鍩哄洜銆俓n")
}

if (nrow(two_consistent) > 0) {
  core_2 <- two_consistent[, cols_to_keep]
  # 鎸夊熀鍥犲悕瀛楁瘝鎺掑簭
  core_2 <- core_2[order(core_2$gene), ]
  write.csv(core_2, "core_genes_at_least_2_datasets.csv", row.names = FALSE)
  cat("\n鑷冲皯涓や釜鏁版嵁闆嗘樉钁椾笖鏂瑰悜涓€鑷寸殑鍩哄洜宸蹭繚瀛樿嚦 core_genes_at_least_2_datasets.csv\n")
  print(core_2)
} else {
  cat("\n娌℃湁鎵惧埌鑷冲皯涓や釜鏁版嵁闆嗘樉钁椾笖鏂瑰悜涓€鑷寸殑鍩哄洜銆俓n")
}

# 9. 鍙€夛細鐢熸垚 Markdown 鏍煎紡琛ㄦ牸锛堜究浜庣洿鎺ュ鍒跺埌鐢虫姤涔︼級
cat("\n\n===== 鏍稿績鍩哄洜琛ㄦ牸锛圡arkdown鏍煎紡锛?====\n")
if (nrow(two_consistent) > 0) {
  # 閫夋嫨閮ㄥ垎鍏抽敭鍒楃敤浜庡睍绀?
  md_table <- two_consistent[, c("gene", "logFC_TCGA", "P_TCGA", "reg_TCGA",
                                 "logFC_GSE76427", "P_GSE76427", "reg_GSE76427",
                                 "logFC_GSE54236", "P_GSE54236", "reg_GSE54236")]
  # 鏍煎紡鍖?P 鍊硷紙绉戝璁℃暟娉曚繚鐣欎笁浣嶆湁鏁堟暟瀛楋級
  md_table$P_TCGA <- formatC(md_table$P_TCGA, format = "e", digits = 2)
  md_table$P_GSE76427 <- formatC(md_table$P_GSE76427, format = "e", digits = 2)
  md_table$P_GSE54236 <- formatC(md_table$P_GSE54236, format = "e", digits = 2)
  # logFC 淇濈暀涓や綅灏忔暟
  md_table$logFC_TCGA <- round(md_table$logFC_TCGA, 2)
  md_table$logFC_GSE76427 <- round(md_table$logFC_GSE76427, 2)
  md_table$logFC_GSE54236 <- round(md_table$logFC_GSE54236, 2)
  
  # 鎵撳嵃 Markdown 琛ㄦ牸
  library(knitr)
  kable(md_table, format = "markdown", align = "c")
}


# 璇诲彇鍚堝苟缁撴灉
merged_df <- read.csv("PA_genes_three_datasets_merged.csv", stringsAsFactors = FALSE)

# 閫夋嫨鏍稿績鍩哄洜锛堝彲鏍规嵁鏄捐憲鎬х瓫閫夛紝渚嬪鑷冲皯涓や釜鏁版嵁闆嗘樉钁楋級
core_genes <- c("AGPAT1", "AGPAT2", "PLD1", "DGKH", "PLD4")
plot_df <- merged_df[merged_df$gene %in% core_genes, 
                     c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]

# 杞崲涓洪暱鏍煎紡
library(reshape2)
plot_df_melt <- melt(plot_df, id.vars = "gene", 
                     variable.name = "dataset", value.name = "logFC")

# 缁樺埗鏌辩姸鍥?
library(ggplot2)
ggplot(plot_df_melt, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  theme_bw() +
  labs(title = "PA鏍稿績鍩哄洜璺ㄦ暟鎹泦琛ㄨ揪鍙樺寲瀵规瘮", y = "log2 Fold Change") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# 璇诲彇鍚堝苟缁撴灉
merged_df <- read.csv("PA_genes_three_datasets_merged.csv", stringsAsFactors = FALSE)

# 瀹氫箟鏍稿績鍩哄洜锛堢敤姝ｇ‘鐨勬嫾鍐欙級
core_genes <- c("AGPAT1", "AGPAT2", "PLD1", "DGKH", "PLD4")

# 鎻愬彇闇€瑕佺殑鍒楋紙纭繚鍒楀悕瀛樺湪锛?
# 鍏堟煡鐪嬪垪鍚?
colnames(merged_df)

# 鍋囪鍒楀悕濡備笅锛堟牴鎹綘鐨勬枃浠惰皟鏁达級锛?
# "gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236"
plot_df <- merged_df[merged_df$gene %in% core_genes, 
                     c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]

# 妫€鏌ユ彁鍙栫殑鏁版嵁妗?
print(plot_df)


library(reshape2)
library(ggplot2)

# 杞崲涓洪暱鏍煎紡
plot_df_melt <- melt(plot_df, id.vars = "gene", 
                     variable.name = "dataset", value.name = "logFC")

# 鏌ョ湅闀挎牸寮忔暟鎹紙姝ゆ椂搴旇鏁撮綈浜嗭級
head(plot_df_melt)

ggplot(plot_df_melt, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  theme_bw() +
  labs(title = "PA鏍稿績鍩哄洜璺ㄦ暟鎹泦琛ㄨ揪鍙樺寲瀵规瘮", 
       x = "鍩哄洜", y = "log2 Fold Change") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("logFC_TCGA" = "#E69F00", 
                               "logFC_GSE76427" = "#56B4E9", 
                               "logFC_GSE54236" = "#009E73"),
                    labels = c("TCGA", "GSE76427", "GSE54236"))


library(ggplot2)
library(reshape2)

# 纭繚 plot_df_melt 瀛樺湪涓旀纭?
plot_df_melt <- melt(plot_df, id.vars = "gene", 
                     variable.name = "dataset", value.name = "logFC")

# 缁樺浘
p <- ggplot(plot_df_melt, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge()) +  # 鍏抽敭锛歞odge 骞舵帓
  theme_bw() +
  labs(title = "PA鏍稿績鍩哄洜璺ㄦ暟鎹泦琛ㄨ揪鍙樺寲瀵规瘮", 
       x = "鍩哄洜", y = "log2 Fold Change") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)  # 鏄惧紡鎵撳嵃


library(ggplot2)
library(reshape2)

# 鍑嗗鏁版嵁锛堢‘淇?plot_df 鍖呭惈闇€瑕佺殑鍩哄洜锛?
core_genes <- c("AGPAT1", "AGPAT2", "PLD1", "DGKH", "PLD4")  # 鍙皟鏁?
plot_df <- merged_df[merged_df$gene %in% core_genes, 
                     c("gene", "logFC_TCGA", "logFC_GSE76427", "logFC_GSE54236")]

# 杞崲闀挎牸寮?
plot_df_melt <- melt(plot_df, id.vars = "gene", 
                     variable.name = "dataset", value.name = "logFC")

# 缁樺埗鍒嗛潰鏌辩姸鍥?
p_facet <- ggplot(plot_df_melt, aes(x = gene, y = logFC, fill = dataset)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ dataset, scales = "free_y", nrow = 1) +  # 涓€琛屼笁涓瓙鍥?
  theme_bw() +
  labs(title = "PA鏍稿績鍩哄洜鍦ㄥ悇鏁版嵁闆嗕腑鐨勮〃杈惧彉鍖?, 
       x = "鍩哄洜", y = "log2 Fold Change") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")  # 鍥句緥宸茬敱鍒嗛潰鏍囬璇存槑锛屽彲闅愯棌

print(p_facet)

# 淇濆瓨鍥剧墖
ggsave("PA_gene_expression_facet.png", p_facet, width = 10, height = 4, dpi = 300)


# ============================================================================
# 3.1.4 鍩哄洜鍏辫〃杈剧綉缁滃垎鏋愶細PA浠ｈ阿鐩稿叧鍩哄洜琛ㄨ揪鐩稿叧鎬х儹鍥?
# ============================================================================


# 2. 鍑嗗PA鍩哄洜鍒楄〃锛堜笌鍓嶆湡鍒嗘瀽涓€鑷达級
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")

# 3. 鑾峰彇TCGA琛ㄨ揪鐭╅樀锛堣鏍规嵁瀹為檯鎯呭喌淇敼鍙橀噺鍚嶏級
# 鍋囪浣犲凡缁忔湁涓€涓悕涓?expr_tcga 鐨勭煩闃碉紝琛屽悕涓哄熀鍥犵鍙凤紝鍒楀悕涓烘牱鏈琁D
# 濡傛灉鍙橀噺鍚嶄笉鍚岋紝璇峰湪姝ゅ淇敼
expr_tcga <- expr_matrix_symbol  # 绀轰緥锛氫箣鍓嶅垎鏋愪腑寰楀埌鐨勫熀鍥犵鍙疯〃杈剧煩闃?

# 4. 鎻愬彇PA鍩哄洜鐨勮〃杈惧瓙闆?
# 纭繚鎵€鏈塒A鍩哄洜閮藉湪琛ㄨ揪鐭╅樀涓?
pa_genes_present <- pa_genes[pa_genes %in% rownames(expr_tcga)]
if (length(pa_genes_present) < length(pa_genes)) {
  cat("浠ヤ笅PA鍩哄洜鍦ㄨ〃杈剧煩闃典腑鏈壘鍒帮細", 
      setdiff(pa_genes, pa_genes_present), "\n")
}

# 鎻愬彇琛ㄨ揪鐭╅樀瀛愰泦锛堣浆缃负 鏍锋湰脳鍩哄洜 鏍煎紡锛屼究浜庤绠楀熀鍥犻棿鐩稿叧锛?
pa_expr <- t(expr_tcga[pa_genes_present, ])  # 琛岋細鏍锋湰锛屽垪锛氬熀鍥?

# 5. 璁＄畻Spearman鐩稿叧绯绘暟鐭╅樀鍙奝鍊?
# 浣跨敤rcorr鍑芥暟锛堣繑鍥炵浉鍏崇郴鏁板拰P鍊硷級
cor_res <- rcorr(as.matrix(pa_expr), type = "spearman")
cor_matrix <- cor_res$r          # 鐩稿叧绯绘暟鐭╅樀
p_matrix   <- cor_res$P           # P鍊肩煩闃?

# 6. 缁樺埗鐑浘锛堜娇鐢╬heatmap锛?
# 璁剧疆鏄捐憲鎬ф爣璁帮細浠呭湪P < 0.05鐨勬牸瀛愪腑鏄剧ず鐩稿叧绯绘暟
# 鐢熸垚鏄剧ず鏂囨湰鐭╅樀锛氳嫢P < 0.05锛屾樉绀轰繚鐣欎袱浣嶅皬鏁扮殑鐩稿叧绯绘暟锛涘惁鍒欎笉鏄剧ず
display_numbers <- matrix(ifelse(p_matrix < 0.05, sprintf("%.2f", cor_matrix), ""), 
                          nrow = nrow(cor_matrix))
rownames(display_numbers) <- rownames(cor_matrix)
colnames(display_numbers) <- colnames(cor_matrix)

# 缁樺埗鐑浘
pheatmap(cor_matrix,
         display_numbers = display_numbers,   # 鏄剧ず鏈夋樉钁楁€х殑鐩稿叧绯绘暟
         number_color = "black",
         color = colorRampPalette(c("blue", "white", "red"))(100),  # 钃?鐧?绾㈡笎鍙?
         main = "PA浠ｈ阿鐩稿叧鍩哄洜琛ㄨ揪鐩稿叧鎬х儹鍥?(TCGA, Spearman)",
         fontsize_row = 10,
         fontsize_col = 10,
         angle_col = 45,                      # 鍒楀悕鍊炬枩45搴?
         cluster_rows = TRUE,                  # 琛岃仛绫?
         cluster_cols = TRUE,                   # 鍒楄仛绫?
         width = 10, height = 8)                # 鍙皟鏁村浘鐗囧昂瀵?

# 7. 鍙€夛細浣跨敤corrplot缁樺埗鏇寸編瑙傜殑鐩稿叧鍥撅紙闇€瑕佸厛鍔犺浇corrplot锛?
# library(corrplot)
# corrplot(cor_matrix, method = "color", type = "upper", 
#          order = "hclust", tl.cex = 0.8, tl.col = "black",
#          p.mat = p_matrix, sig.level = 0.05, insig = "blank",
#          diag = FALSE, main = "PA浠ｈ阿鐩稿叧鍩哄洜琛ㄨ揪鐩稿叧鎬?)

# 8. 淇濆瓨缁撴灉锛堝彲閫夛級
# 淇濆瓨鐩稿叧绯绘暟鐭╅樀
write.csv(cor_matrix, "PA_genes_correlation_matrix.csv")
# 淇濆瓨鐑浘涓烘枃浠讹紙pheatmap浼氳嚜鍔ㄥ脊鍑哄浘褰㈢獥鍙ｏ紝涔熷彲鐢ㄤ互涓嬩唬鐮佷繚瀛橈級
# pheatmap(cor_matrix, display_numbers = display_numbers, 
#          filename = "PA_genes_correlation_heatmap.png", width = 10, height = 8)
