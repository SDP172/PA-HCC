setwd("D:/R-4.5.2/临床数据分析") 
library(TCGAbiolinks)
library(edgeR)
library(ggplot2)
library(pheatmap)
library(GEOquery) 
# 下载LIHC（肝细胞癌）的RNA-seq数据
query <- GDCquery(
  project = "TCGA-LIHC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query)
data <- GDCprepare(query)
# 获取表达矩阵（raw count）
library(SummarizedExperiment)
expr_matrix <- assay(data)  # 行是基因，列是样本
# 获取样本信息（哪些是肿瘤，哪些是正常）
sample_info <- colData(data)
table(sample_info$definition)  # 查看样本类型分布
group <- ifelse(sample_info$definition == "Solid Tissue Normal", "Normal", "Tumor")

# 下载GSE76427（肝细胞癌数据集）
gse76427 <- getGEO("GSE76427", GSEMatrix = TRUE)
# 提取表达矩阵和分组信息
expr_gse76427 <- exprs(gse76427[[1]])  # 表达矩阵
pheno_gse76427 <- pData(phenoData(gse76427[[1]]))  # 样本信息
# 查看分组信息（不同数据集的分组列名不同，需要查看后确定）
head(pheno_gse76427[, 1:5])
# 同理下载GSE54236
colnames(pheno_gse76427)




gse54236 <- getGEO("GSE54236", GSEMatrix = TRUE)
table(pheno_gse76427$source_name_ch1)
expr_gse76427 <- exprs(gse76427[[1]])
dim(expr_gse76427)  
group_gse <- ifelse(pheno_gse76427$source_name_ch1 == "hepatocellular carcinoma tumor tissue", "Tumor", "Normal")
table(group_gse)  # 应该看到 Tumor: 115, Normal: 52
all(colnames(expr_gse76427) == rownames(pheno_gse76427))  # 应为 TRUE
platform_id <- gse76427[[1]]@annotation
print(platform_id)  # 很可能是 "GPL570"（Affymetrix Human Genome U133 Plus 2.0）

ensembl <- useMart(host = "https://asia.ensembl.org", 
                   biomart = "ENSEMBL_MART_ENSEMBL", 
                   dataset = "hsapiens_gene_ensembl")
library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
probe2gene <- getBM(attributes = c("affy_hg_u133_plus_2", "hgnc_symbol"),
                    filters = "affy_hg_u133_plus_2",
                    values = rownames(expr_gse76427),
                    mart = ensembl)
# 同样去重
probe2gene <- probe2gene[!duplicated(probe2gene$affy_hg_u133_plus_2), ]
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")
pa_probes <- probe2gene[probe2gene$SYMBOL %in% pa_genes, ]
# 如果同一个基因有多个探针，可以取中位数或平均值，这里简单取第一个
pa_probes <- pa_probes[!duplicated(pa_probes$SYMBOL), ]
rownames(pa_probes) <- pa_probes$PROBEID

# 从表达矩阵中提取这些探针的表达
pa_expr_gse <- expr_gse76427[rownames(pa_probes), ]
rownames(pa_expr_gse) <- pa_probes[rownames(pa_expr_gse), "SYMBOL"]  # 探针名换成基因名

library(limma)
# 构建设计矩阵
design <- model.matrix(~ group_gse)
# 拟合线性模型
fit <- lmFit(pa_expr_gse, design)
fit <- eBayes(fit)


dim(expr_gse76427)  # 应该输出 (探针数, 样本数)，例如 54675 167
head(rownames(expr_gse76427))  # 查看前几个探针 ID
platform_id <- gse76427[[1]]@annotation
print(platform_id)  # 例如 "GPL570"

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("illuminaHumanv4.db")

library(illuminaHumanv4.db)
"illuminaHumanv4.db" %in% installed.packages()
library(illuminaHumanv4.db)
probe2gene <- select(illuminaHumanv4.db, 
                     keys = rownames(expr_gse76427), 
                     columns = "SYMBOL", 
                     keytype = "PROBEID")
dim(probe2gene)        # 应该有很多行，例如 47322 行左右
head(probe2gene)       # 查看前几行，确认有 PROBEID 和 SYMBOL 两列

pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")

pa_probes <- probe2gene[probe2gene$SYMBOL %in% pa_genes, ]
# 如果有多个探针对应同一基因，可以保留所有，或者取中位数。这里先保留所有以便后续处理
# 但为了简单，可以先保留每个基因的第一个探针：
pa_probes <- pa_probes[!duplicated(pa_probes$SYMBOL), ]
rownames(pa_probes) <- pa_probes$PROBEID

pa_expr_gse <- expr_gse76427[rownames(pa_probes), , drop = FALSE]
# 将行名改为基因名
rownames(pa_expr_gse) <- pa_probes[rownames(pa_expr_gse), "SYMBOL"]

# 检查矩阵维度
dim(pa_expr_gse)  # 应该输出 (基因数, 167)，比如 20×167

group_gse <- ifelse(pheno_gse76427$source_name_ch1 == "hepatocellular carcinoma tumor tissue", 
                    "Tumor", "Normal")
table(group_gse)

library(limma)
design <- model.matrix(~ group_gse)
fit <- lmFit(pa_expr_gse, design)
fit <- eBayes(fit)
results_gse <- topTable(fit, coef = 2, number = Inf)
results_gse$gene <- rownames(results_gse)
results_gse$regulation <- ifelse(results_gse$logFC > 0 & results_gse$adj.P.Val < 0.05, "Up",
                                 ifelse(results_gse$logFC < 0 & results_gse$adj.P.Val < 0.05, "Down", "Not Significant"))

significant_gse <- results_gse[results_gse$regulation != "Not Significant", ]
print(significant_gse[, c("gene", "logFC", "adj.P.Val", "regulation")])





#更改
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("hgu133plus2.db")
library(hgu133plus2.db)

probe2gene <- select(hgu133plus2.db, 
                     keys = rownames(expr_gse76427), 
                     columns = "SYMBOL", 
                     keytype = "PROBEID")
# 去除重复探针（保留第一个）
probe2gene <- probe2gene[!duplicated(probe2gene$PROBEID), ]

pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")

pa_probes <- probe2gene[probe2gene$SYMBOL %in% pa_genes, ]
# 保留每个基因的第一个探针（简单处理）
library(TCGAbiolinks)
library(edgeR)
library(limma)
library(GEOquery)
library(hgu133plus2.db)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("hgu133plus2.db")

pa_probes <- pa_probes[!duplicated(pa_probes$SYMBOL), ]
rownames(pa_probes) <- pa_probes$PROBEID

pa_expr_gse <- expr_gse76427[rownames(pa_probes), , drop = FALSE]
rownames(pa_expr_gse) <- pa_probes[rownames(pa_expr_gse), "SYMBOL"]

group_gse <- ifelse(pheno_gse76427$source_name_ch1 == "hepatocellular carcinoma tumor tissue", 
                    "Tumor", "Normal")
design <- model.matrix(~ group_gse)
fit <- lmFit(pa_expr_gse, design)
fit <- eBayes(fit)
results_gse <- topTable(fit, coef = 2, number = Inf)
results_gse$gene <- rownames(results_gse)
results_gse$regulation <- ifelse(results_gse$logFC > 0 & results_gse$adj.P.Val < 0.05, "Up",
                                 ifelse(results_gse$logFC < 0 & results_gse$adj.P.Val < 0.05, "Down", "Not Significant"))

significant_gse <- results_gse[results_gse$regulation != "Not Significant", ]
print(significant_gse[, c("gene", "logFC", "adj.P.Val", "regulation")])

save(pa_expr_gse, group_gse, results_gse, file = "GSE76427_corrected.RData")
write.csv(results_gse, "GSE76427_PA_results_corrected.csv")

save.image(file = "GSE76427_workspace.RData")






# 加载包
library(GEOquery)
library(limma)

# 下载数据
gse54236 <- getGEO("GSE54236", GSEMatrix = TRUE)
expr_gse54236 <- exprs(gse54236[[1]])
pheno_gse54236 <- pData(phenoData(gse54236[[1]]))

# 查看分组信息
colnames(pheno_gse54236)
table(pheno_gse54236$source_name_ch1)  # 或其他列
head(pheno_gse54236$characteristics_ch1)

# 构建分组向量（根据实际找到的分组列）
# 示例（需要你根据实际列名和内容调整）：
# group_gse54236 <- ifelse(grepl("tumor", pheno_gse54236$source_name_ch1, ignore.case = TRUE), "Tumor", "Normal")

unique(pheno_gse54236$source_name_ch1)
group_gse54236 <- ifelse(pheno_gse54236$source_name_ch1 == "Biopsy of tumor tissue", 
                         "Tumor", "Normal")
table(group_gse54236)
head(cbind(pheno_gse54236$source_name_ch1, group_gse54236))


# 查看平台并注释
platform_id <- gse54236[[1]]@annotation
print(platform_id)


# 根据平台 ID 选择注释方法（可用平台表格或 biomaRt）
# 这里推荐使用平台表格（最稳妥）
library(GEOquery)
gpl <- getGEO(platform_id, destdir = ".")
gpl_table <- Table(gpl)
colnames(gpl_table)  # 找到基因符号列（如 "GENE_SYMBOL"）


probe2gene <- gpl_table[, c("ID", "GENE_SYMBOL")]
probe2gene <- probe2gene[probe2gene$GENE_SYMBOL != "", ]
# 去重：每个探针只保留一行（有些平台同一个探针可能有多行）
probe2gene <- probe2gene[!duplicated(probe2gene$ID), ]

# 查看前几行确认
head(probe2gene)

# 提取 PA 基因
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")
pa_probes <- probe2gene[probe2gene$GENE_SYMBOL %in% pa_genes, ]
pa_probes <- pa_probes[!duplicated(pa_probes$GENE_SYMBOL), ]
rownames(pa_probes) <- pa_probes$ID

pa_expr_gse54236 <- expr_gse54236[rownames(pa_probes), , drop = FALSE]
rownames(pa_expr_gse54236) <- pa_probes[rownames(pa_expr_gse54236), "GENE_SYMBOL"]
# 检查维度
dim(pa_expr_gse54236)  # 应该是 (基因数) × (样本数)

# 差异分析
design <- model.matrix(~ group_gse54236)
fit <- lmFit(pa_expr_gse54236, design)
fit <- eBayes(fit)
results_gse54236 <- topTable(fit, coef = 2, number = Inf)
results_gse54236$gene <- rownames(results_gse54236)
results_gse54236$regulation <- ifelse(results_gse54236$logFC > 0 & results_gse54236$adj.P.Val < 0.05, "Up",
                                      ifelse(results_gse54236$logFC < 0 & results_gse54236$adj.P.Val < 0.05, "Down", "Not Significant"))

# 查看显著结果
significant_54236 <- results_gse54236[results_gse54236$regulation != "Not Significant", ]
print(significant_54236[, c("gene", "logFC", "adj.P.Val", "regulation")])

# 保存结果
save(pa_expr_gse54236, group_gse54236, results_gse54236, file = "GSE54236_results.RData")
write.csv(results_gse54236, "GSE54236_PA_results.csv")







# 假设你已经有了 expr_matrix 和 group
# 用 edgeR 或 DESeq2 做差异分析（这里用 edgeR 示例）
library(edgeR)

# 创建 DGEList
y <- DGEList(counts = expr_matrix, group = group)

# 过滤低表达基因
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]

# 标准化
y <- calcNormFactors(y)

# 估计离散度
y <- estimateDisp(y)

# 拟合模型（简单设计，只有肿瘤 vs 正常）
design <- model.matrix(~ group)
fit <- glmQLFit(y, design)

# 差异检验
qlf <- glmQLFTest(fit, coef = 2)

# 提取结果
results_tcga <- topTags(qlf, n = Inf)$table
results_tcga$gene <- rownames(results_tcga)


head(rownames(results_tcga))
# 提取基因注释信息
gene_anno <- as.data.frame(rowData(data))
# 查看有哪些列，找到基因符号列（通常是 "gene_name" 或 "symbol"）
colnames(gene_anno)
head(gene_anno[, c("gene_id", "gene_name")])  # 如果存在 gene_name 列

# 建立 Ensembl ID 到基因符号的映射
ensembl_to_symbol <- setNames(gene_anno$gene_name, gene_anno$gene_id)
# 将映射应用到 results_tcga 的行名
results_tcga$gene_symbol <- ensembl_to_symbol[rownames(results_tcga)]




pa_results_tcga <- results_tcga[results_tcga$gene_symbol %in% pa_genes, ]
# 如果有多行对应同一基因（不同转录本等），可以去重，但一般不会
# 如果需要，可以保留第一个
# pa_results_tcga <- pa_results_tcga[!duplicated(pa_results_tcga$gene_symbol), ]

# 添加上下调标记（注意列名：logFC 和 FDR 已经存在）
pa_results_tcga$regulation <- ifelse(pa_results_tcga$logFC > 0 & pa_results_tcga$FDR < 0.05, "Up",
                                     ifelse(pa_results_tcga$logFC < 0 & pa_results_tcga$FDR < 0.05, "Down", "Not Significant"))

# 查看结果
print(pa_results_tcga[, c("gene_symbol", "logFC", "FDR", "regulation")])



# 保存
save(pa_results_tcga, file = "TCGA_PA_results.RData")
write.csv(pa_results_tcga, "TCGA_PA_results.csv")


colnames(pa_results_tcga)

tcga_clean <- pa_results_tcga[, c("gene", "logFC", "FDR")]
names(tcga_clean) <- c("gene", "logFC_TCGA", "P_TCGA")
tcga_clean$reg_TCGA <- ifelse(tcga_clean$logFC_TCGA > 0 & tcga_clean$P_TCGA < 0.05, "Up",
                              ifelse(tcga_clean$logFC_TCGA < 0 & tcga_clean$P_TCGA < 0.05, "Down", "Not Significant"))


# ========== 1. 准备三个数据集 ==========
# 假设你已经有了以下三个数据框：
# pa_results_tcga   (TCGA PA基因结果)
# results_gse       (GSE76427 PA基因结果)
# results_gse54236  (GSE54236 PA基因结果)

# 检查并统一基因名列名
# 如果TCGA的基因名列是"gene"，GSE的也是"gene"，直接使用
# 如果不是，请修改为实际的列名，例如：
# colnames(pa_results_tcga)[colnames(pa_results_tcga)=="gene_symbol"] <- "gene"

# 清理 TCGA
tcga_clean <- pa_results_tcga[, c("gene", "logFC", "FDR", "regulation")]
colnames(tcga_clean) <- c("gene", "logFC_TCGA", "P_TCGA", "reg_TCGA")

# 清理 GSE76427
gse76427_clean <- results_gse[, c("gene", "logFC", "adj.P.Val", "regulation")]
colnames(gse76427_clean) <- c("gene", "logFC_GSE76427", "P_GSE76427", "reg_GSE76427")

# 清理 GSE54236
gse54236_clean <- results_gse54236[, c("gene", "logFC", "adj.P.Val", "regulation")]
colnames(gse54236_clean) <- c("gene", "logFC_GSE54236", "P_GSE54236", "reg_GSE54236")

# 统一基因名大小写和去除空格（可选，建议执行）
tcga_clean$gene <- toupper(trimws(tcga_clean$gene))
gse76427_clean$gene <- toupper(trimws(gse76427_clean$gene))
gse54236_clean$gene <- toupper(trimws(gse54236_clean$gene))

# ========== 2. 合并三个数据集 ==========
# 先合并 TCGA 和 GSE76427
merged_df <- merge(tcga_clean, gse76427_clean, by = "gene", all = TRUE)
# 再合并 GSE54236
merged_df <- merge(merged_df, gse54236_clean, by = "gene", all = TRUE)

# ========== 3. 筛选 PA 基因（如果没筛选过） ==========
pa_genes <- c("DGKA", "DGKB", "DGKD", "DGKE", "DGKG", "DGKH", "DGKI", "DGKK", "DGKQ", "DGKZ",
              "AGPAT1", "AGPAT2", "AGPAT3", "AGPAT4", "AGPAT5",
              "PLD1", "PLD2", "PLD3", "PLD4", "PLD6",
              "LPIN1", "LPIN2", "LPIN3", "CDS1", "CDS2")
merged_df_pa <- merged_df[merged_df$gene %in% pa_genes, ]

# ========== 4. 添加趋势一致性判断 ==========
consistent <- function(reg1, reg2) {
  if (is.na(reg1) | is.na(reg2)) return("数据缺失")
  if (reg1 == reg2) return("一致")
  if (reg1 == "Not Significant" | reg2 == "Not Significant") return("部分一致")
  return("不一致")
}

merged_df_pa$consist_TCGA_GSE76427 <- mapply(consistent, merged_df_pa$reg_TCGA, merged_df_pa$reg_GSE76427)
merged_df_pa$consist_TCGA_GSE54236 <- mapply(consistent, merged_df_pa$reg_TCGA, merged_df_pa$reg_GSE54236)

# ========== 5. 查看并保存结果 ==========
# 查看前几行
head(merged_df_pa)

# 提取基因注释
gene_anno <- as.data.frame(rowData(data))
# 查看有哪些列，通常 gene_id 和 gene_name 是需要的
colnames(gene_anno)
# 选择必要的列
gene_anno <- gene_anno[, c("gene_id", "gene_name")]
# 去除 gene_name 为空的
gene_anno <- gene_anno[!is.na(gene_anno$gene_name) & gene_anno$gene_name != "", ]

# 去掉 Ensembl ID 的版本号
library(stringr)
pa_results_tcga$ensembl_no_version <- str_replace(rownames(pa_results_tcga), "\\..*$", "")

# 将基因注释与 TCGA 结果合并
pa_results_tcga <- merge(pa_results_tcga, gene_anno, by.x = "ensembl_no_version", by.y = "gene_id", all.x = TRUE)
# 查看是否成功添加了 gene_name 列
head(pa_results_tcga)


colnames(pa_results_tcga)
head(pa_results_tcga)
