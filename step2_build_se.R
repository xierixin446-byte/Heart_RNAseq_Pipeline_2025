# ==============================================================================
# 脚本名称: step2_build_se.R (最终修正版 V3)
# 功能: 整合 QC 矩阵与 RSEM Counts，构建 SummarizedExperiment 对象
# ==============================================================================

rm(list = ls()); gc()
options(stringsAsFactors = F)

# 1. 加载必要的包
suppressMessages(library(tidyverse))
suppressMessages(library(caret))
suppressMessages(library(SummarizedExperiment))

# ================= 路径定义 =================
# QC 矩阵路径
qc_file <- "/data/xierx/rna_seq_02/results/Final_QC_Matrix_Cleaned.csv"
# RSEM Counts 路径
counts_file <- "/data/xierx/rna_seq_02/05_counts/RSEM_all_counts.csv"
# 输出路径
out_file <- "/data/xierx/rna_seq_02/results/se_rna_seq.RData"

print(paste("开始处理，时间:", Sys.time()))

# ================= 2. 处理 QC 数据与 PCA =================
print("正在读取并处理 QC 矩阵...")

qc_data <- read.csv(qc_file, row.names = 1)

# 【修正点1】使用 select_if 而不是 select_where
qc_numeric <- qc_data %>% select_if(is.numeric)

# 过滤方差为0或含NA的列
qc_filter1 <- Filter(function(x){
  (length(unique(x)) > 1) & (sum(is.na(x)) == 0)
}, as.data.frame(qc_numeric))

# 计算相关性并去冗余
qc_mat <- as.matrix(qc_filter1)
coline <- cor(qc_mat, method = "pearson")
# 防止相关性计算出现NA
if(any(is.na(coline))) coline[is.na(coline)] <- 0 

to_remove <- findCorrelation(coline, cutoff = 0.98, names = TRUE)
qc_final <- qc_mat[, !colnames(qc_mat) %in% to_remove]

# 运行 PCA
pca <- prcomp(qc_final, center = TRUE, scale. = TRUE)
pca_data <- as.data.frame(pca$x)
colnames(pca_data) <- paste0("seq", colnames(pca_data))

# ================= 3. 构建元数据 (Metadata) =================
print("正在构建样本元数据...")

# 这里的行名已经是 Con-1 (带横杠)
samples <- rownames(pca_data)
print("Metadata 样本名示例:")
print(head(samples))

# 分组
group <- ifelse(grepl("Con", samples), "Control", "MYH6_KI")
col_data <- data.frame(
  Sample = samples,
  Group = factor(group, levels = c("Control", "MYH6_KI")),
  row.names = samples
)
# 合并 PCA 结果
col_data <- merge(col_data, pca_data, by = "row.names")
rownames(col_data) <- col_data$Row.names
col_data$Row.names <- NULL

# ================= 4. 处理 RSEM Counts =================
print("正在读取 RSEM Counts...")

# 【修正点2】核心修复：check.names = FALSE
# 强制保留 Con-1 中的横杠，不让 R 把它变成 Con.1
counts <- read.csv(counts_file, row.names = 1, check.names = FALSE)

print("Counts 列名示例 (应与 Metadata 一致):")
print(head(colnames(counts)))

# 过滤低表达基因 (行和 > 0 的样本数 >= 4)
keep_genes <- rowSums(counts > 0) >= 4  
counts_filt <- counts[keep_genes, ]

print(paste("过滤后基因数:", nrow(counts_filt)))

# ================= 5. 数据对齐与检查 =================
# 取交集
common_samples <- intersect(rownames(col_data), colnames(counts_filt))

print(paste("成功匹配到的样本数:", length(common_samples)))

# 再次检查
if(length(common_samples) < 8) {
  print("详细报错信息：")
  print("Metadata 样本名:")
  print(rownames(col_data))
  print("Counts 列名:")
  print(colnames(counts_filt))
  stop("错误: Metadata 样本名与 Counts 列名仍然不匹配!")
}

# 对齐数据
col_data <- col_data[common_samples, , drop=FALSE]
counts_final <- counts_filt[, common_samples]

# 取整 (DESeq2 需要整数)
counts_final <- round(as.matrix(counts_final))

# ================= 6. 保存结果 =================
print("正在构建 SummarizedExperiment 对象...")

se_rna_seq <- SummarizedExperiment(
  assays = list(counts = counts_final),
  colData = col_data
)

save(se_rna_seq, file = out_file)
print(paste("全部完成！结果已保存至:", out_file))
