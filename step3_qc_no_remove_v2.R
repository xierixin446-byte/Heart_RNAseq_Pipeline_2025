# ==============================================================================
# 脚本名称: step3_qc_no_remove_v2.R (终极完整版)
# 功能: 
#   1. 加载 se_rna_seq.RData
#   2. 生成 01-05 全套质控图 (含密度图)
#   3. WGCNA 检测离群值 (只标记 Outlier_Flag，不删除)
#   4. 生成最终文件 se_rna_seq_CPM_outlierFlagged.RData
# ==============================================================================

rm(list = ls()); gc()
options(stringsAsFactors = FALSE)

# 1. 加载包
suppressMessages(library(SummarizedExperiment))
suppressMessages(library(edgeR))
suppressMessages(library(WGCNA)) 
suppressMessages(library(pheatmap))
suppressMessages(library(ggplot2))

enableWGCNAThreads()

# ================= 路径定义 =================
# 输入文件 (对应你截图中的文件)
input_file <- "/data/xierx/rna_seq_02/results/se_rna_seq.RData"

# 输出文件 (记录了CPM和离群标记的最终文件)
output_file <- "/data/xierx/rna_seq_02/results/se_rna_seq_CPM_outlierFlagged.RData"

# 图片输出目录
plot_dir <- "/data/xierx/rna_seq_02/results/plots_QC_V2"

# 自动创建目录
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

print(paste("开始处理，时间:", Sys.time()))

# 2. 加载数据
if(!file.exists(input_file)) stop("错误: 找不到输入文件 se_rna_seq.RData")
load(input_file)
# 此时对象名为 se_rna_seq

print(paste("初始维度:", nrow(se_rna_seq), "基因 x", ncol(se_rna_seq), "样本"))

# ================= (1) 原始数据分布 (Boxplot) =================
print(">>> [1/5] 绘制原始数据箱线图...")

pdf(file.path(plot_dir, "01_Raw_Data_Boxplot.pdf"), width = 12, height = 6)
par(mfrow=c(1,2))
boxplot(assay(se_rna_seq), range=0, main="Raw Counts", las=2, col="lightblue")
boxplot(log2(1+assay(se_rna_seq)), range=0, main="log2(Counts + 1)", las=2, col="lightgreen")
dev.off()

# ================= (2) 密度图 (Density Plot - 之前缺失的) =================
print(">>> [2/5] 绘制表达密度图...")

# 临时计算一个 log2CPM 用于画图 (还未过滤)
dge_temp <- DGEList(counts = assay(se_rna_seq))
dge_temp <- calcNormFactors(dge_temp, method = "TMM")
log_counts_temp <- cpm(dge_temp, log = TRUE)

pdf(file.path(plot_dir, "02_Density_LogCPM.pdf"), width = 8, height = 6)
# 设置颜色
groups <- colData(se_rna_seq)$Group
group_colors <- ifelse(groups == "Control", "blue", "red")

plot(density(log_counts_temp[,1]), 
     main="Density of log2CPM (Before Filtering)", 
     xlab="log2CPM", ylim=c(0, 0.25), type="n")

for(i in 1:ncol(se_rna_seq)) {
  lines(density(log_counts_temp[,i]), col = group_colors[i], lwd=2)
}
legend("topright", legend = c("Control", "MYH6_KI"), fill = c("blue", "red"))
dev.off()

# ================= (3) 过滤低表达基因 =================
print(">>> [Processing] 过滤低表达基因...")

dge <- DGEList(counts = assay(se_rna_seq), group = groups)
keep <- filterByExpr(dge)
se_rna_seq <- se_rna_seq[keep, ]

print(paste("过滤后维度:", nrow(se_rna_seq), "基因 x", ncol(se_rna_seq), "样本"))

# ================= (4) WGCNA 离群检测 (标记不删除) =================
print(">>> [3/5] 计算连接度并绘制离群检测图...")

# 基于过滤后的数据计算标准化表达量
dge_filt <- DGEList(counts = assay(se_rna_seq))
dge_filt <- calcNormFactors(dge_filt, method = 'TMM')
log2cpm <- cpm(dge_filt, log = TRUE)

# 计算样本相关性
normadj <- 0.5 + 0.5 * bicor(log2cpm)
# 计算连接度 Z-score
netsummary <- fundamentalNetworkConcepts(normadj)
C <- netsummary$Connectivity
Z.C <- (C - mean(C)) / sqrt(var(C))

# 绘图
pdf(file.path(plot_dir, "03_Outlier_Z_Score.pdf"), width = 10, height = 6)
plot(1:length(Z.C), Z.C, 
     main="Outlier Detection (Z < -2 flagged)",
     xlab="Samples", ylab="Connectivity Z Score", 
     type="n", xaxt="n")
text(1:length(Z.C), Z.C, labels = names(Z.C), col = group_colors)
abline(h = -2, col="red", lty=2)
axis(1, at=1:length(Z.C), labels=names(Z.C), las=2)
dev.off()

# 标记操作 (写入 Metadata)
outlier_status <- ifelse(Z.C < -2, "Yes", "No")
colData(se_rna_seq)$Outlier_Flag <- outlier_status
colData(se_rna_seq)$Connectivity_Z <- Z.C

if(any(outlier_status == "Yes")) {
  print("!!! 发现潜在离群样本 (Z < -2) !!!")
  print(names(Z.C)[outlier_status == "Yes"])
}

# ================= (5) 存储最终数据 =================
print(">>> [Processing] 存储 log2CPM 至对象...")
assays(se_rna_seq)$log2CPM <- log2cpm

# ================= (6) PCA 降维 (修复报错版) =================
print(">>> [4/5] 绘制 PCA 图...")

datExpr <- t(assays(se_rna_seq)$log2CPM)
pca_res <- prcomp(datExpr, scale. = TRUE)

# 构造绘图数据
pc_df <- data.frame(pca_res$x[, 1:5]) 
pc_df$SampleName_For_Plot <- rownames(pc_df) # 改名防止冲突

# 合并元数据 (只合并 pc_df 中没有的列)
meta_info <- as.data.frame(colData(se_rna_seq))
cols_to_merge <- setdiff(colnames(meta_info), colnames(pc_df))
pc_df <- cbind(pc_df, meta_info[rownames(pc_df), cols_to_merge, drop=FALSE])

# 绘图 (形状区分离群值)
p1 <- ggplot(pc_df, aes(x=PC1, y=PC2, color=Group, label=SampleName_For_Plot, shape=Outlier_Flag)) +
  geom_point(size=4) +
  geom_text(vjust=1.5, size=3, show.legend = FALSE) +
  scale_shape_manual(values=c("No"=19, "Yes"=17)) + 
  theme_bw() +
  ggtitle("PCA Plot (Outliers Marked)")

pdf(file.path(plot_dir, "04_Final_PCA_Marked.pdf"), width = 9, height = 7)
print(p1)
dev.off()

# ================= (7) Pairs Plot =================
print(">>> [5/5] 绘制 Pairs Plot...")

vars_to_plot <- c("PC1", "PC2", "seqPC1") 
plot_cols <- intersect(vars_to_plot, colnames(pc_df))

if(length(plot_cols) > 1) {
  pdf(file.path(plot_dir, "05_Pairs_Plot.pdf"))
  pairs(pc_df[, plot_cols], 
        col = ifelse(pc_df$Group=="Control", "blue", "red"),
        pch = ifelse(pc_df$Outlier_Flag=="Yes", 17, 19), 
        main = "Pairs Plot (PCs vs QC)")
  dev.off()
}

# ================= 8. 保存 =================
save(se_rna_seq, file = output_file)
print(paste("全部完成！最终文件已保存至:", output_file))
print(paste("图片目录:", plot_dir))
